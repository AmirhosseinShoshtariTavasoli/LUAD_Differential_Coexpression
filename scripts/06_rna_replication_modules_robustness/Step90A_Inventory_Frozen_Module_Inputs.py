"""Step90A: inventory old reference module inputs, without new expression access.
Run from phase 12; collects metadata and projected original module identifiers only.
"""
import argparse, csv, datetime, hashlib, io, json, re, zipfile
from pathlib import Path
PHASE=Path(__file__).resolve().parent.parent
SHA89="9808022a7a67310eb4f77c7dcd286c1330206b64c1499b9a8bd36da600e08cf9"
SHA46="72d8a045fb4ba52437d6ce580dacbb6ee0999e1f6f8332145e3ee50df63b1522"
def require(ok,msg):
    if not ok: raise ValueError(msg)
def digest(b): return hashlib.sha256(b).hexdigest()
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()
def norm(s): return re.sub(r'[^a-z0-9]','',s.lower())
def table(data):
    buf=io.StringIO(newline='')
    w=csv.writer(buf);w.writerows(data)
    return buf.getvalue().encode('utf-8')
def verify89(p):
    require(sha(p)==SHA89,'Step89 archive differs from reviewed archive')
    with zipfile.ZipFile(p) as z:
        r=json.loads(z.read('Step89_Report.json'))
        require(len(z.namelist())==len(set(z.namelist())) and set(z.namelist())==set(r['output_hashes'])|{'Step89_Report.json'},'Step89 inventory mismatch')
        require(all(digest(z.read(k))==v for k,v in r['output_hashes'].items()),'Step89 output hash mismatch')
    require(r['common_edges']==198 and r['confirmed_edges']==20 and not any(r[k] for k in ('holdout_accessed','phase13_tuning_authorized','module_analysis_performed')),'Step89 lineage or firewall mismatch')
    return r
def inspect(z):
    inventory=[['Member','Uncompressed_Bytes','CRC32']]
    headers=[['Member','Columns_JSON','Projected_Identifier_File','Rows_Projected','Source_SHA256']]
    outputs={}
    for info in z.infolist():
        n=info.filename
        if info.is_dir(): continue
        inventory.append([n,info.file_size,f'{info.CRC:08x}'])
        if Path(n).suffix.lower() not in ('.csv','.tsv','.txt'): continue
        if not re.search(r'(step[ _-]?(32|33|36|37|38|40|41|43|44)|module|membership|assignment|gene.order|partition)',n,re.I): continue
        # Header only; never export numeric expression/correlation columns.
        sep='\t' if Path(n).suffix.lower() in ('.tsv','.txt') else ','
        with z.open(info) as raw:
            first=raw.readline(262144).decode('utf-8-sig',errors='replace')
        if not first.strip(): continue
        fields=next(csv.reader([first],delimiter=sep))
        nk=[norm(x) for x in fields]
        genes=[i for i,k in enumerate(nk) if k in ('gene','genesymbol','symbol','geneid','genename','node','nodeid','hgncsymbol','originalsymbol','discoverysymbol','discoverygene','discoverygenesymbol')]
        modules=[i for i,k in enumerate(nk) if k in ('module','moduleid','modulename','modulelabel','discoverymodule','discoverymoduleid','community','communityid','communitylabel','cluster','clusterid','color','modulecolor','focusmodule','focusmoduleid')]
        meta=[i for i,k in enumerate(nk) if k in ('condition','discoverycondition','tissue','dataset','discoverydataset','cohort','method','modulemethod','algorithm','variant','network','graph','graphid','power','seed','resolution','setting','role')]
        projected=''; count=0; source_hash=''
        if genes and modules and info.file_size<=10*1024*1024:
            b=z.read(info)
            source_hash=digest(b)
            rr=csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''),delimiter=sep)
            h=next(rr); require(h==fields,'Header mismatch: '+n)
            idx=sorted(set(genes+modules+meta))
            selected=[[h[i] for i in idx]]
            for row in rr:
                if not row: continue
                require(len(row)==len(h),'Malformed candidate table: '+n)
                selected.append([row[i] for i in idx])
            projected='Candidates/Identifiers_'+str(len(outputs)+1).zfill(3)+'.csv'
            outputs[projected]=table(selected);count=len(selected)-1
        headers.append([n,json.dumps(fields,ensure_ascii=False),projected,count,source_hash])
    outputs['Phase4_Archive_Inventory.csv']=table(inventory)
    outputs['Candidate_Table_Headers.csv']=table(headers)
    return outputs,len(inventory)-1,len(headers)-1
def selftest():
    b=io.BytesIO()
    with zipfile.ZipFile(b,'w') as z:
        z.writestr('Step43/module_genes.csv','Gene,Module_ID,Condition,Expression\nA,M1,Normal,999\nB,M1,Normal,123\n')
        z.writestr('Step33/expression.csv','Gene,S1,S2\nA,1,2\n')
    with zipfile.ZipFile(b) as z: o,n,h=inspect(z)
    require(n==2 and h==2 and o['Candidates/Identifiers_001.csv']==b'Gene,Module_ID,Condition\r\nA,M1,Normal\r\nB,M1,Normal\r\n','Projection test failed')
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--phase4-archive',type=Path,default=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip')
    a.add_argument('--step89-archive',type=Path,default=PHASE/'Results/Step89/Step89_Cross_Cohort_Review_Package.zip')
    a.add_argument('--self-test',action='store_true')
    args=a.parse_args();selftest();print('PASS: synthetic identifier-only projection')
    if args.self_test: return
    verify89(args.step89_archive);print('PASS: Step89 archive and four output hashes')
    h=sha(args.phase4_archive);require(h==SHA46,'Phase4 archive hash differs from Step46; preserve file and report mismatch')
    print('PASS: original Phase4 archive hash')
    with zipfile.ZipFile(args.phase4_archive) as z:
        require(len(z.namelist())==len(set(z.namelist())),'Duplicate archive member names')
        outputs,n,headers=inspect(z)
    # List possible earlier reference expression/pairing files, without reading them.
    local=[['Project_Relative_Path','Bytes']]
    for phase in ('phase 1','phase 2','phase 4'):
        root=PHASE.parent/phase
        if not root.is_dir(): continue
        for f in sorted(root.rglob('*')):
            if f.is_file() and re.search(r'(expression|pair|sample.order|gene.order|gene.universe|module|membership|assignment|partition)',f.name,re.I) and f.suffix.lower() in ('.csv','.tsv','.txt','.npz','.npy','.parquet','.rds','.xlsx','.gz'):
                local.append([f.relative_to(PHASE.parent).as_posix(),f.stat().st_size])
    outputs['Local_Reference_File_Inventory.csv']=table(local)
    report=dict(status='COMPLETE_REFERENCE_INVENTORY_REVIEW_REQUIRED',phase4_archive_sha256=h,step89_archive_sha256=sha(args.step89_archive),archive_members=n,candidate_headers=headers,identifier_projections=sum(k.startswith('Candidates/') for k in outputs),local_reference_candidates=len(local)-1,expected_original_focus_modules=34,expected_original_universe=1000,module_membership_frozen=False,new_expression_accessed=False,holdout_accessed=False,module_statistics_computed=False,output_hashes={k:digest(v) for k,v in outputs.items()})
    outputs['Step90A_Report.json']=(json.dumps(report,indent=2)+'\n').encode()
    out=PHASE/'Results/Step90';out.mkdir(parents=True,exist_ok=True)
    pack=out/'Step90A_Module_Input_Review_Package.zip'
    require(not pack.exists(),'Existing review package; preserve first run')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for k,v in outputs.items():z.writestr(k,v)
    print(json.dumps(report,indent=2));print('UPLOAD:',pack)
    print('NEXT: adjudicate original memberships, reference universe and coverage; no new module outcomes')
if __name__=='__main__':main()
