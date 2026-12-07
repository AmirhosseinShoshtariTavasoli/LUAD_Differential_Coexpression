"""Frozen holdout: acquire 98 matched GTF files and inventory schema only.
No expression values interpreted, gene mapping, correlations or parameter tuning.
"""
import argparse, csv, datetime, gzip, hashlib, json, os, re, shutil, tempfile, time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlparse
import Step94D1_Audit_Holdout_Metadata as D

PHASE = Path(__file__).resolve().parent.parent
D1_SHA = 'b160826e54b3d8c4a1a5e995c9cd675a24874694e744ba71697730d68f60f9cb'
require = D.require
sha = D.sha
B = D.B

def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def verify(base, meta, local_lock=None):
    p = base/'Step94D1_Holdout_Metadata_Review_Package.zip'
    r,f = B.read_archive(p,D1_SHA,'Step94D1_Report.json')
    require(r['script_sha256']==sha(Path(D.__file__)), 'Step94D1 script changed')
    require(r['algorithm_frozen'] and r['prior_nonuse_attested'] and not r['holdout_expression_accessed'] and not r['holdout_expression_downloaded'] and not r['primary_cohort_used_for_tuning'] and not r['performance_claim_authorized'], 'Metadata gate mismatch')
    require(r['freeze_sha256']==D.B_SHA and r['fresh_archive_sha256']==D.C_SHA and r['metadata_archive_sha256']==D.META_SHA and r['final_metadata_archive_sha256']==D.FINAL_SHA and r['role_lock_report_sha256']==D.LOCK_SHA,'Upstream lineage mismatch')
    pairs, unmatched, url = D.audit(base,meta/'Step84_Metadata_Package.zip',meta/'Step84_Final_Review_Package.zip',local_lock)
    require(pairs==D.rows(f['Step94D1_Frozen_File_Pairs.csv']) and unmatched==D.rows(f['Step94D1_Unmatched_Samples.csv']) and url==r['series_source_url'],'Reviewed pairs or source differ')
    files=[]
    for i,pair in enumerate(pairs,1):
        for cond in ('Tumor','Normal'):
            gsm,name,source=(pair[cond+'_'+k] for k in ('GSM','File','URL'))
            require(re.fullmatch(r'GSM\d+_\d+[TN]\.gtf\.gz',name) and name.startswith(gsm+'_'),'Invalid filename')
            expected=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}'
            require(source==expected,'Unexpected source URL')
            files.append(dict(Pair_Index=i,Condition=cond,GSM=gsm,Filename=name,URL=source))
    require(len(files)==len({x['Filename'] for x in files})==len({x['GSM'] for x in files})==98,'File universe mismatch')
    return files

def download(raw, item):
    target=raw/item['Filename']; receipt=raw/(item['Filename']+'.receipt.json'); part=raw/(item['Filename']+'.part')
    if receipt.exists():
        old=json.loads(receipt.read_text(encoding='utf-8'))
        require(all(old[k]==v for k,v in item.items()) and target.is_file() and target.stat().st_size==old['Bytes'] and sha(target)==old['SHA256'],'Cached download differs: '+target.name)
        return old
    require(not target.exists(),'Untracked file, review before continuing: '+target.name)
    # Only the script's incomplete download is discarded; completed files never overwritten.
    if part.exists(): part.unlink()
    error=None
    for attempt in range(3):
        try:
            req=Request(item['URL'],headers={'User-Agent':'LUAD reproducibility study/1.0','Accept-Encoding':'identity'})
            with urlopen(req,timeout=120) as resp, part.open('xb') as f:
                final=resp.geturl(); u=urlparse(final)
                require(u.scheme=='https' and u.hostname=='ftp.ncbi.nlm.nih.gov' and u.path==urlparse(item['URL']).path,'Unexpected redirect')
                require(resp.status==200,'Unexpected HTTP status')
                length=resp.headers.get('Content-Length'); modified=resp.headers.get('Last-Modified',''); etag=resp.headers.get('ETag','')
                shutil.copyfileobj(resp,f,1024*1024)
            n=part.stat().st_size
            require(n>2 and (length is None or n==int(length)),'Incomplete download')
            with part.open('rb') as f: require(f.read(2)==b'\x1f\x8b','Not gzip')
            h=sha(part)
            rec=dict(item,Bytes=n,SHA256=h,Final_URL=final,HTTP_Last_Modified=modified,HTTP_ETag=etag,Retrieved_UTC=utc())
            # Refuse to silently trust an orphan file after interruption during commit.
            part.rename(target)
            with receipt.open('x',encoding='utf-8') as f: json.dump(rec,f,indent=2);f.write('\n')
            return rec
        except (OSError,ValueError,RuntimeError) as e:
            error=e
            if part.exists():part.unlink()
            if target.exists() or receipt.exists():raise
            if attempt<2:time.sleep(2**attempt)
    raise RuntimeError('Download failed after three attempts: '+item['Filename']) from error

# Strict GTF attribute syntax, including optional unquoted scalar values.
# Only attribute names and identity strings are inspected, never abundance values.
ATTR = re.compile(r'\s*([^\s;=]+)\s+(?:"((?:[^"\\]|\\.)*)"|([^;\s]+))\s*(?:;|$)')
ID_KEYS = {'gene_id','gene_name','gene','gene_symbol','ref_gene_id','ref_gene_name','transcript_id','reference_id','ref_id'}

def parse_attributes(s):
    keys=Counter(); ids={}; pos=0
    if s.strip()=='.': return keys,ids
    while s[pos:].strip():
        m=ATTR.match(s,pos)
        require(m is not None,'Malformed GTF attribute syntax')
        k=m[1];keys[k]+=1
        if k in ID_KEYS:
            v=m[2] if m[2] is not None else m[3]
            # Record duplicate identity attributes as ambiguous, never silently resolve.
            if k not in ids: ids[k]=v
            else: ids[k]=None
        pos=m.end()
    return keys,ids

def schema(path,item):
    types=Counter(); quant=Counter(); attr=Counter(); uniq=defaultdict(set); dupid=Counter(); duplicates=Counter(); source=Counter(); n=0
    with gzip.open(path,'rt',encoding='utf-8',errors='strict') as f:
        for line_num,line in enumerate(f,1):
            if not line.strip() or line.lstrip().startswith('#'):continue
            c=line.rstrip('\r\n').split('\t');require(len(c)==9,f'{path.name}:{line_num}: expected nine GTF columns')
            typ=c[2];types[typ]+=1;source[c[1]]+=1;n+=1
            try: keys,ids=parse_attributes(c[8])
            except ValueError as e:raise ValueError(f'{path.name}:{line_num}: malformed attributes') from e
            for k in keys:attr[typ,k]+=1
            if any(k.lower()=='fpkm' for k in keys):
                quant[typ]+=1
                if sum(v for k,v in keys.items() if k.lower()=='fpkm')!=1:duplicates[typ]+=1
                for k,v in ids.items():
                    if v:
                        if v in uniq[typ,k]:dupid[typ,k]+=1
                        uniq[typ,k].add(v)
    require(n>0,'Empty GTF: '+path.name)
    base=dict(Pair_Index=item['Pair_Index'],Condition=item['Condition'],GSM=item['GSM'],Filename=item['Filename'])
    type_rows=[dict(base,Feature_Type=t,Rows=types[t],Rows_With_FPKM=quant[t],Rows_With_Repeated_FPKM_Attribute=duplicates[t]) for t in sorted(types)]
    attrs=[dict(base,Feature_Type=t,Attribute=k,Rows_With_Attribute=v,Unique_Identity_Values_On_FPKM_Rows=len(uniq[t,k]) if k in ID_KEYS else '',Repeated_Identity_Values_On_FPKM_Rows=dupid[t,k] if k in ID_KEYS else '') for (t,k),v in sorted(attr.items())]
    result=dict(base,Total_Feature_Rows=n,Gene_Rows=types['gene'],Gene_Rows_With_FPKM=quant['gene'],Transcript_Rows=types['transcript'],Transcript_Rows_With_FPKM=quant['transcript'],Other_Rows_With_FPKM=sum(v for t,v in quant.items() if t not in ('gene','transcript')),Feature_Types=';'.join(sorted(types)),Source_Labels=';'.join(sorted(source)))
    return result,type_rows,attrs

def selftest():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.gtf.gz';item=dict(Pair_Index=1,Condition='Tumor',GSM='GSM1',Filename=p.name)
        lines=['# synthetic','chr1\tStringTie\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG1"; gene_name "A"; FPKM "NOT_INTERPRETED";', 'chr1\tStringTie\ttranscript\t1\t10\t.\t+\t.\tgene_id "ENSG1"; transcript_id "TX1"; FPKM "1.5"; TPM "2.5";', 'chr1\tStringTie\texon\t1\t10\t.\t+\t.\tgene_id "ENSG1"; transcript_id "TX1";']
        with gzip.open(p,'wt',encoding='utf-8') as f:f.write('\n'.join(lines)+'\n')
        a,b,c=schema(p,item);require(a['Gene_Rows_With_FPKM']==1 and a['Transcript_Rows_With_FPKM']==1 and a['Total_Feature_Rows']==3,'Schema counts mismatch')
        require(not any('NOT_INTERPRETED' in str(x) or 'ENSG1' in str(x) for x in [a,b,c]),'Values or identities leaked')
        k,i=parse_attributes('gene_id "A; B"; gene_id "C"; FPKM 0.1;');require(k['gene_id']==2 and i['gene_id'] is None,'Duplicate identity handling failed')
        try:parse_attributes('gene_id')
        except ValueError:pass
        else:raise AssertionError('Malformed attribute accepted')
    print('PASS: synthetic GTF schema, feature type separation, duplicate identity and malformed attribute tests; no expression values exported',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-holdout-unused',action='store_true');p.add_argument('--reviewed-metadata-sha');p.add_argument('--self-test',action='store_true');p.add_argument('--audit-upload-directory');a=p.parse_args()
    selftest()
    if a.self_test:return
    if a.audit_upload_directory:
        q=Path(a.audit_upload_directory);print('Verified frozen source files:',len(verify(q,q)));return
    require(a.attest_holdout_unused and a.reviewed_metadata_sha==D1_SHA,'Explicit holdout authorization and reviewed metadata SHA required')
    base=PHASE/'Results/Step94';meta=PHASE.parent/'phase 11/Results';pack=base/'Step94D2_Holdout_Schema_Review_Package.zip';require(not pack.exists(),'Preserve earlier archive')
    files=verify(base,meta,meta/'Step84D')
    raw=PHASE/'Data/GSE140343/Original_GTF_LOCAL_ONLY';raw.mkdir(parents=True,exist_ok=True)
    receipts=[]
    for i,item in enumerate(files,1):
        receipts.append(download(raw,item));print(f'ACQUIRED/VERIFIED {i}/98 {item["Filename"]}',flush=True)
    print('PASS: all 98 compressed sources acquired and hashed; starting schema-only inventory',flush=True)
    sr=[];tr=[];ar=[]
    for i,(item,receipt) in enumerate(zip(files,receipts),1):
        path=raw/item['Filename'];require(sha(path)==receipt['SHA256'],'Source changed before schema scan')
        s,t,k=schema(path,item);sr.append(s);tr.extend(t);ar.extend(k)
        print(f'SCHEMA {i}/98: gene FPKM rows={s["Gene_Rows_With_FPKM"]}; transcript FPKM rows={s["Transcript_Rows_With_FPKM"]}',flush=True)
    gene_files=sum(x['Gene_Rows_With_FPKM']>0 for x in sr);transcript_files=sum(x['Transcript_Rows_With_FPKM']>0 for x in sr)
    out=base/('Step94D2_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    for name,data in [('Step94D2_Source_Manifest.csv',receipts),('Step94D2_Sample_Schema.csv',sr),('Step94D2_Feature_Types.csv',tr),('Step94D2_Attribute_Inventory.csv',ar)]:B.B.write_csv(out/name,data)
    (out/'Step94D2_Design.md').write_text('Acquisition and schema inventory only. All 98 frozen matched files downloaded individually from the exact archived NCBI URLs; two unmatched tumors excluded. Source hashes are local byte-integrity locks, not publisher checksums. Gzip streams fully read and GTF columns/attribute syntax checked. Feature types and FPKM attribute presence inventoried without numeric abundance conversion or expression value export. No feature mapping, correlations, gene selection or algorithm tuning. If gene-level FPKM absent in any matched file, stop for a technical amendment before any differential-correlation calculation. If present, mapping and technical QC still require a separate reviewed lock. No raw GTF files included in review archive.\n',encoding='utf-8')
    B.package(out,pack,'Step94D2_Report.json',dict(status='SCHEMA_REVIEW_REQUIRED' if gene_files==98 else 'TECHNICAL_AMENDMENT_REQUIRED_NO_CORRELATIONS',pairs=49,files_acquired=len(receipts),files_with_gene_fpkm=gene_files,files_with_transcript_fpkm=transcript_files,total_compressed_bytes=sum(x['Bytes'] for x in receipts),metadata_review_sha256=D1_SHA,freeze_sha256=D.B_SHA,fresh_archive_sha256=D.C_SHA,script_sha256=sha(Path(__file__)),local_source_directory=str(raw.relative_to(PHASE)),algorithm_frozen=True,holdout_expression_downloaded=True,holdout_expression_content_accessed=True,numeric_expression_values_parsed=False,expression_values_exported=False,correlations_computed=False,mapping_frozen=False,primary_cohort_used_for_tuning=False,performance_claim_authorized=False))
if __name__=='__main__':main()
