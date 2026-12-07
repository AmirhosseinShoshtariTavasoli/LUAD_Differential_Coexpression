"""Step 84D / 85A: metadata-only role freeze, then opaque primary data staging.
No expression parsing, outcome analysis or holdout download.
"""
from pathlib import Path
import argparse, csv, io, json, zipfile, hashlib, datetime, urllib.request, os, shutil
PHASE = Path(__file__).resolve().parent.parent
FINAL_HASH = "afcfd641bd8742422b21e0e2c0fb56a9c6a9cf8cb736fd701cf41130d686847d"
META_HASH = "6fa5b7663995b8b27e58110bb7c11301fe978593031e78c85ae588a40c4016d3"
PROTOCOL_HASH = "68f7ec77864637598d703a308061baddce01578da655877267acd0ea05d53e42"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40419/suppl/GSE40419_LC-87_RPKM_expression.txt.gz"
FILENAME = "GSE40419_LC-87_RPKM_expression.txt.gz"

def check(x, message):
    if not x: raise RuntimeError(message)
def sha(b): return hashlib.sha256(b).hexdigest()
def fsha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p, o): p.write_text(json.dumps(o,indent=2,sort_keys=True)+'\n',encoding='utf-8')
def utc(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def csvrows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))

def members(p):
    with zipfile.ZipFile(p) as z:
        check(z.testzip() is None,'ZIP CRC failure')
        d={}
        for n in z.namelist():
            if n.endswith(('/','\\')): continue
            key=n.replace('\\','/')
            check(key not in d and '..' not in key.split('/'),'Unsafe/duplicate member')
            d[key]=z.read(n)
        return d
def audit(d, reportkey):
    r=json.loads(d[reportkey])
    root=reportkey.rsplit('/',1)[0]+'/' if '/' in reportkey else ''
    for k,h in r['output_hashes'].items():
        check(sha(d[root+k])==h,'Manifest mismatch '+k)
    ledger=next(k for k in r['output_hashes'] if k.endswith('Request_Ledger.csv'))
    rows=csvrows(d[root+ledger])
    for q in rows:
        check(q['Status']=='RETRIEVED' and sha(d[root+q['File']])==q['SHA256'],'Ledger mismatch')
    return r,root,len(r['output_hashes']),len(rows)
def verify_pairs(rows,n):
    check(len(rows)==n and len({r['Patient_Label'] for r in rows})==n,'Pair count or duplicate donor')
    gsm=[r[k] for r in rows for k in ('Tumor_GSM','Normal_GSM')]
    check(len(set(gsm))==2*n and all(x.startswith('GSM') and x[3:].isdigit() for x in gsm),'Invalid GSM map')
    return set(gsm)
def write_pairs(p,rows):
    fields=['Patient_Label','Tumor_GSM','Normal_GSM','Age','Sex','Smoking','Stage']
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(rows)

def freeze(phase, verify_only=False):
    final=phase/'Results/Step84_Final_Review_Package.zip'
    meta=phase/'Results/Step84_Metadata_Package.zip'
    check(fsha(final)==FINAL_HASH and fsha(meta)==META_HASH,'Source archive hash mismatch')
    protocol=phase.parent/'phase 10/References/Step83_Statistical_Protocol_v1.md'
    check(sha(protocol.read_bytes().replace(b'\r\n',b'\n'))==PROTOCOL_HASH,'Protocol changed')
    d=members(final); a=members(meta)
    rb,kb,nb,lb=audit(d,next(k for k in d if k.endswith('Step84B_Report.json')))
    rc,kc,nc,lc=audit(d,next(k for k in d if k.endswith('Step84C_Report.json')))
    ra,ka,na,la=audit(a,'Step84_Report.json')
    check(rb['archive_sha256']==META_HASH and rb['step84_report_sha256']==sha(a['Step84_Report.json']),'Step84 lineage mismatch')
    check(rc['step84B_report_sha256']==sha(d[kb+'Step84B_Report.json']),'B/C report link mismatch')
    check(rb['protocol_sha256']==rc['protocol_sha256']==ra['protocol_canonical_sha256']==PROTOCOL_HASH,'Protocol lineage mismatch')
    check(rb['summary']['shared_patient_labels']==59 and rb['summary']['GSE75037_pairs_without_exact_label_match']==24,'Overlap result mismatch')
    check(all(not x['summary']['expression_data_downloaded'] for x in (ra,rb,rc)),'Unexpected expression access')
    pairs=csvrows(d[kb+'Step84B_Candidate_Pair_Map_REVIEW_ONLY.csv'])
    hold=[r for r in pairs if r['Series']=='GSE140343']
    primary=csvrows(d[kc+'Step84C_Pair_Map_REVIEW_ONLY.csv'])
    check(verify_pairs(hold,49).isdisjoint(verify_pairs(primary,77)),'Cross-cohort sample overlap')
    print(f'PASS: {na+nb+nc} manifest hashes, {la+lb+lc} ledger hashes, linked reports, 77 + 49 pairs')
    if verify_only: return None
    out=phase/'Results/Step84D'
    amendment=out/'Step84D_Cohort_Role_Amendment.md'
    text="""# Step 84D — Metadata-based cohort role amendment
Original Step83 remains unchanged (canonical SHA256: %s).
Exclude GSE75037 from confirmatory roles because of 59 shared labels with GSE32863 and related donor provenance; 24 remaining pairs fall below the 40-pair threshold.
Freeze GSE40419 (77 matched pairs, 10 unmatched tumors excluded) as primary candidate for the original 200-edge confirmation. Its Korean surgical cohort was selected after negative screening for specified EGFR/KRAS alterations and EML4-ALK fusion; generalizability is limited (Seo et al., 2012, PMID 22975805).
Freeze GSE140343 (49 pairs, 2 unmatched tumors excluded) as separate algorithm holdout; no acquisition or access until method lock. Its associated proteomic measurements share donors and do not constitute an independent cohort (Xu et al., 2020, PMID 32649877).
Distinct study provenance and GSM IDs support eligibility at metadata level; universal donor independence and prior non-use cannot be proven from these archives. The investigator must confirm neither new cohort was used in prior outcome analyses; otherwise downgrade the affected role to exploratory.
The minimum of 40 complete independent pairs remains mandatory after technical QC. No outcome-based replacement or exclusions. All original estimands, frozen directions, Holm family, simulations and other Step83 requirements remain unchanged. No expression content is opened before the prespecified null-calibration gate passes. Primary results must be firewalled from algorithm development; holdout results remain inaccessible until algorithm and benchmark lock. This amendment is not prospective preregistration of the original project.
"""%PROTOCOL_HASH
    out.mkdir(parents=True,exist_ok=True)
    if (out/'Step84D_Report.json').exists():
        old=json.loads((out/'Step84D_Report.json').read_text(encoding='utf-8'))
        check(old['source_archive_sha256']==FINAL_HASH and old['protocol_sha256']==PROTOCOL_HASH,'Existing lock mismatch')
        for k,h in old['output_hashes'].items(): check(fsha(out/k)==h,'Frozen output changed: '+k)
        check(amendment.read_text(encoding='utf-8')==text,'Existing amendment differs')
        return out
    check(not any(out.iterdir()),'Incomplete previous freeze; review before rerun')
    amendment.write_text(text,encoding='utf-8',newline='\n')
    write_pairs(out/'Step84D_GSE40419_Frozen_Pairs.csv',primary)
    write_pairs(out/'Step84D_GSE140343_Frozen_Pairs.csv',hold)
    r={'status':'PASS_METADATA_ROLE_FREEZE_CONDITIONAL','frozen_utc':utc(),'source_archive_sha256':FINAL_HASH,'metadata_archive_sha256':META_HASH,'protocol_sha256':PROTOCOL_HASH,
       'primary':'GSE40419','primary_pairs':77,'holdout':'GSE140343','holdout_pairs':49,'excluded':'GSE75037',
       'manifest_hashes_verified':na+nb+nc,'ledger_hashes_verified':la+lb+lc,'prior_non_use_investigator_attested':True,
       'expression_content_accessed':False,'script_sha256':fsha(Path(__file__)),
       'output_hashes':{p.name:fsha(p) for p in out.iterdir() if p.is_file()}}
    dump(out/'Step84D_Report.json',r)
    return out

def stage(phase,lock):
    out=phase/'Results/Step85A'; raw=phase/'Data/GSE40419/Sealed'
    raw.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    target=raw/FILENAME; report=out/'Step85A_Report.json'
    if report.exists():
        r=json.loads(report.read_text(encoding='utf-8'))
        check(r['step84D_report_sha256']==fsha(lock/'Step84D_Report.json') and target.is_file() and fsha(target)==r['sha256'],'Existing staged file mismatch')
        return r
    check(not target.exists(),'Untracked existing file; do not overwrite')
    tmp=raw/(FILENAME+'.part')
    check(not tmp.exists(),'Previous partial download exists; review/remove before rerunning')
    req=urllib.request.Request(URL,headers={'User-Agent':'LUAD reproducibility study/1.0'})
    try:
        with urllib.request.urlopen(req,timeout=120) as resp, tmp.open('xb') as f:
            length=resp.headers.get('Content-Length')
            final_url=resp.geturl()
            check(final_url.startswith('https://ftp.ncbi.nlm.nih.gov/'),'Unexpected redirect')
            shutil.copyfileobj(resp,f,1024*1024)
        size=tmp.stat().st_size
        check(size>100000 and (length is None or size==int(length)),'Download size mismatch')
        # Check compressed format only; never decompress or inspect expression.
        with tmp.open('rb') as f: check(f.read(2)==b'\x1f\x8b','Not a gzip file')
        h=fsha(tmp);tmp.rename(target)
    except Exception:
        if tmp.exists(): tmp.unlink()
        raise
    r={'status':'PASS_OPAQUE_ACQUISITION_ONLY','source_url':URL,'resolved_url':final_url,'retrieved_utc':utc(),'bytes':size,'sha256':h,'file':str(target.relative_to(phase)),
       'step84D_report_sha256':fsha(lock/'Step84D_Report.json'),'expression_content_accessed':False,'holdout_downloaded':False,
       'gzip_payload_validated':False,'technical_QC_pending':True,'next':'Simulation-based calibration before expression parsing'}
    dump(report,r);return r

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--confirm-unused-cohorts',action='store_true',help='Attest neither cohort has been used in prior outcome analysis')
    ap.add_argument('--verify-only',action='store_true')
    ap.add_argument('--freeze-only',action='store_true')
    a=ap.parse_args()
    check(a.verify_only or a.confirm_unused_cohorts,'Prior-use attestation required before role freeze')
    print('STEP 84D / 85A - ROLE FREEZE AND OPAQUE DATA STAGING')
    lock=freeze(PHASE,a.verify_only)
    if a.verify_only: return
    print('PASS: cohort roles frozen at metadata level:',lock)
    if not a.freeze_only:
        print(json.dumps(stage(PHASE,lock),indent=2))
    print('NEXT: simulation calibration gate before expression parsing; no holdout access')
if __name__=='__main__': main()
