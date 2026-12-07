"""Frozen-source technical QC only. No correlations, edge re-ranking or outcome evaluation."""
import argparse,csv,datetime,gzip,io,json,re,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import Step94D3B_Freeze_Uniform_Source_And_Mapping as B
from Step94D3B_Freeze_Uniform_Source_And_Mapping import archive,audit_inputs,rows,check,sha,PHASE,LOCKS,writecsv
NAME='Step94D3B_Uniform_Mapping_Review_Package.zip'
DIGEST='0998b06f9b96d5a90fe4439a1d9433d31c093dc972f5312e8b173e627d674f8a'
HG='Step85C3_Mapping_Review_Package.zip'
HG_SHA='f275a46ae26681fdadf833f7d3d3338d79db9106bb9a21705a3f73bf50415510'
SNAP='e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526'
HIST={'CIMAP3':'PIFO','CIMIP1':'C20orf85','COXFA4L3':'C15orf48','IL33R':'IL1RL1','LTAP1':'C1orf43','SACK1D':'FAM83D','SPMIP6':'C9orf24','SPMIP8':'TEPP'}
MISSING={'GSTT1','HLA-DRB4'}

def review(base,meta,mapbase,hg_path=None):
    pairs,genes,identity,probe,hgnc=audit_inputs(base,meta,mapbase)
    d,r=archive(base/NAME,DIGEST,'Step94D3B_Report.json')
    check(r['algorithm_frozen'] and not r['numeric_expression_values_parsed'] and not r['correlations_computed'] and not r['mapping_frozen'],'Mapping gate mismatch')
    check(r['script_sha256']==sha(Path(B.__file__).read_bytes()),'Step94D3B script hash mismatch')
    check(r['hgnc_snapshot_sha256']==hgnc==SNAP,'HGNC snapshot lineage mismatch')
    raw=(hg_path if hg_path is not None else meta/'Step85C3'/HG).read_bytes();check(sha(raw)==HG_SHA,'HGNC archive mismatch')
    with zipfile.ZipFile(io.BytesIO(raw)) as z: hb=z.read('Raw/hgnc_complete_set.txt')
    check(sha(hb)==SNAP,'HGNC snapshot hash mismatch')
    hrows=rows(hb,'\t'); hmap={x['hgnc_id']:x for x in hrows};check(len(hmap)==len(hrows),'Duplicate HGNC IDs')
    mp=rows(d['Step94D3B_Gene_Mapping_REVIEW_ONLY.csv']);check([x['Gene'] for x in mp]==genes,'Gene order mismatch')
    check(Counter(x['Status'] for x in mp)=={'SUPPORTED_ID':990,'SYMBOL_REVIEW_REQUIRED':8,'UNAVAILABLE_ID':2},'Mapping counts mismatch')
    check({x['Gene']:x['NCBI_Symbol'] for x in mp if x['Status']=='SYMBOL_REVIEW_REQUIRED'}==HIST,'Historical symbols mismatch')
    check({x['Gene'] for x in mp if x['Status']=='UNAVAILABLE_ID'}==MISSING,'Unavailable gene mismatch')
    resolved=[]
    for x in mp:
        g=x['Gene']; h=hmap[x['HGNC_ID']]; ident=identity[g]
        check(h['status']=='Approved' and h['symbol']==g and h['entrez_id']==x['Entrez_ID']==ident['Entrez_ID'] and h['hgnc_id']==ident['HGNC_ID'],'Stable identity mismatch '+g)
        status=x['Status']; sym=x['NCBI_Symbol']
        if status=='SYMBOL_REVIEW_REQUIRED':
            check(sym in h['prev_symbol'].split('|') and x['Count_Row_Present']==x['Annotation_Row_Present']=='1','Historical identity mismatch '+g)
            status='SUPPORTED_HISTORICAL_SYMBOL'
        elif status=='SUPPORTED_ID': check(sym==g and x['Count_Row_Present']==x['Annotation_Row_Present']=='1','Exact mapping mismatch '+g)
        else: check(x['Count_Row_Present']==x['Annotation_Row_Present']=='0','Unavailable mapping mismatch '+g)
        resolved.append(dict(x,Review_Decision=status,HGNC_Previous_Symbols=h['prev_symbol']))
    sample=rows(d['Step94D3B_Sample_Order.csv']);check(len(sample)==98 and len({x['Column_Index'] for x in sample})==98,'Sample columns mismatch')
    for x,y in zip(sample,pairs):check(all(x[k]==str(y[k]) for k in ('Pair_Index','Condition','GSM','SRX')),'Sample order mismatch')
    manifest=rows(d['Step94D3B_Source_Manifest.csv']);check(len(manifest)==2 and {x['URL'] for x in manifest}=={B.COUNTS,B.ANNOT},'Source manifest mismatch')
    fr,report=archive(base/'Step94B_Algorithm_Freeze_Review_Package.zip',LOCKS['Step94B_Algorithm_Freeze_Review_Package.zip'],'Step94B_Report.json')
    edges=rows(fr['Step94B_Frozen_Edges.csv']);check(len(edges)==59940,'Frozen edge count mismatch')
    return d,r,resolved,sample,manifest,edges,pairs,genes,identity

def parse_counts(path,sample,supported,expected_ids,expected_cols):
    # Parse every count row; use all gene rows in each matched sample's library total.
    cols=np.array([int(x['Column_Index'])-1 for x in sample]); totals=np.zeros(len(sample),dtype=np.float64)
    data={}; seen=set()
    with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
        header=f.readline().rstrip('\r\n').split('\t');check(header[0]=='GeneID' and len(header)==expected_cols+1 and len(set(header))==len(header),'Invalid header')
        check(all(0<=c<expected_cols and header[c+1]==x['GSM'] for c,x in zip(cols,sample)),'Sample column identity mismatch')
        for line in f:
            fields=line.rstrip('\r\n').split('\t');check(len(fields)==len(header),'Ragged count row');key=fields[0]
            check(re.fullmatch(r'[1-9]\d*',key) and key not in seen,'Invalid/duplicate count ID');seen.add(key)
            check(all(re.fullmatch(r'[0-9]+',v) for v in fields[1:]),'Invalid count value: '+key)
            ints=[int(v) for v in fields[1:]];check(max(ints)<2**53,'Count exceeds exact float range')
            vals=np.asarray(ints,dtype=np.float64)[cols];totals+=vals
            if key in supported:data[key]=vals
    check(seen==expected_ids and set(data)==supported,'Count gene identities mismatch')
    check(np.all(np.isfinite(totals)) and np.all(totals>0) and np.all(totals<2**53),'Invalid library total')
    return {k:np.log2(1+1e6*v/totals) for k,v in data.items()},totals

def qc(data,resolved,sample,edges):
    nidx=[i for i,x in enumerate(sample) if x['Condition']=='Normal'];tidx=[i for i,x in enumerate(sample) if x['Condition']=='Tumor']
    check(len(nidx)==len(tidx) and [sample[i]['Pair_Index'] for i in nidx]==[sample[i]['Pair_Index'] for i in tidx],'Pair alignment mismatch')
    records=[];eligible=[];normal=[];tumor=[]
    for x in resolved:
        g=x['Gene'];key=x['Entrez_ID'];status='UNAVAILABLE_ID';nvar=tvar=None
        if key in data:
            n=data[key][nidx];t=data[key][tidx]
            if not (np.all(np.isfinite(n)) and np.all(np.isfinite(t))): status='NONFINITE'
            else:
                nvar=int(np.any(n!=n[0]));tvar=int(np.any(t!=t[0]));status='ELIGIBLE' if nvar and tvar else 'CONSTANT_CONDITION'
            if status=='ELIGIBLE':eligible.append(g);normal.append(n);tumor.append(t)
        records.append(dict(Gene=g,Entrez_ID=key,Mapping_Decision=x['Review_Decision'],Normal_Nonconstant=nvar,Tumor_Nonconstant=tvar,QC_Status=status))
    avail=set(eligible); groups=defaultdict(list)
    for e in edges: groups[(e['Method'],e['Direction'])].append(e)
    coverage=[]
    for (m,s),ee in sorted(groups.items()):
        check(len(ee)==4995 and len({(e['Gene_A'],e['Gene_B']) for e in ee})==4995,'Frozen group edge count mismatch')
        k=sum(e['Gene_A'] in avail and e['Gene_B'] in avail for e in ee)
        coverage.append(dict(Method=m,Direction=s,Frozen_Edges=len(ee),Technically_Eligible_Edges=k,Unavailable_Edges=len(ee)-k,Coverage=k/len(ee),Gate_Pass=int(k*5>=len(ee)*4)))
    return records,eligible,np.asarray(normal,dtype=float).reshape(len(eligible),len(nidx)),np.asarray(tumor,dtype=float).reshape(len(eligible),len(tidx)),coverage

def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.gz';s=[dict(GSM='GSM1',Column_Index='1'),dict(GSM='GSM2',Column_Index='2')]
        with gzip.open(p,'wt') as f:f.write('GeneID\tGSM1\tGSM2\n1\t1\t2\n2\t3\t6\n')
        d,t=parse_counts(p,s,{'1'},{'1','2'},2);check(np.array_equal(t,[4,8]) and np.allclose(d['1'],np.log2(250001)),'CPM all-row denominator test')
        for invalid in ['1\t-1\t2','1\t1.5\t2','1\tNaN\t2','1\t0\t0\n1\t0\t0']:
            with gzip.open(p,'wt') as f:f.write('GeneID\tGSM1\tGSM2\n'+invalid+'\n')
            try:parse_counts(p,s,{'1'},{'1'},2);raise AssertionError('Invalid data accepted')
            except ValueError:pass
    s=[dict(Condition=c,Pair_Index=str(i)) for i in (1,2) for c in ('Tumor','Normal')]
    r=[dict(Gene=g,Entrez_ID=str(i),Review_Decision='SUPPORTED_ID') for i,g in enumerate('ABC',1)]
    rec,genes,n,t,cov=qc({'1':np.array([1.,2.,3.,4.]),'2':np.array([1.,2.,1.,4.])},r,s,[])
    check(genes==['A'] and np.array_equal(n,[[2,4]]) and np.array_equal(t,[[1,3]]) and rec[1]['QC_Status']=='CONSTANT_CONDITION' and rec[2]['QC_Status']=='UNAVAILABLE_ID','QC and pair order test')
    print('PASS: all-row CPM denominator, invalid-count rejection, constant-condition and paired-order tests',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--attest-no-holdout-correlations',action='store_true');ap.add_argument('--reviewed-mapping-sha',required=True);a=ap.parse_args();check(a.attest_no_holdout_correlations and a.reviewed_mapping_sha==DIGEST,'Review/attestation required')
    selftest();base=PHASE/'Results'/'Step94';d,r,resolved,sample,manifest,edges,pairs,genes,identity=review(base,PHASE.parent/'phase 11'/'Results',PHASE.parent/'phase 12'/'Results'/'Step90')
    print('PASS: frozen lineage, mapping hashes, HGNC identity and all eight historical symbols',flush=True)
    sources={}
    for x in manifest:
        p=(PHASE/Path(x['Local_Path'])).resolve();check(p.is_relative_to(PHASE.resolve()) and p.stat().st_size==int(x['Bytes']) and sha(p.read_bytes())==x['SHA256'],'Local source mismatch '+str(p));sources[x['URL']]=p
    header,ids=B.count_ids(sources[B.COUNTS],pairs);ann=B.annotation(sources[B.ANNOT]);check(len(ids)==len(ann)==39376 and ids==set(ann),'Source gene universe mismatch')
    check([{k:str(v) for k,v in x.items()} for x in B.project(genes,identity,ids,ann)]==rows(d['Step94D3B_Gene_Mapping_REVIEW_ONLY.csv']),'Source mapping reconstruction mismatch')
    check(all(header[int(x['Column_Index'])]==x['GSM'] for x in sample),'Source header mismatch')
    stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out=base/('Step94D3C_Run_'+stamp);zp=base/'Step94D3C_Holdout_QC_Review_Package.zip';check(not zp.exists(),'Review archive exists');out.mkdir(parents=True)
    writecsv(out/'Step94D3C_Frozen_Mapping.csv',resolved);writecsv(out/'Step94D3C_Paired_Sample_Order.csv',sample)
    design='Mapping frozen before numeric parsing: 990 direct and 8 HGNC historical symbols, 2 unavailable. Same 49 pairs, all 39,376 count rows in matched library totals, log2(CPM+1), no filtering before totals. Exclude only unavailable, nonfinite or constant-condition genes. No correlation, new edge selection or clustering. All original edge denominators retained; technical coverage gate 80% for genes and each method/sign. CPM does not correct compositional bias or technical batch. Holdout expression matrix local only.'
    (out/'Step94D3C_Design.md').write_text(design,encoding='utf-8');mapping_hash=sha((out/'Step94D3C_Frozen_Mapping.csv').read_bytes());print('MAPPING FROZEN:',mapping_hash,flush=True)
    data,totals=parse_counts(sources[B.COUNTS],sample,{x['Entrez_ID'] for x in resolved if x['Review_Decision']!='UNAVAILABLE_ID'},ids,100)
    records,eligible,n,t,cov=qc(data,resolved,sample,edges);check(len(cov)==12,'Method/sign count mismatch')
    writecsv(out/'Step94D3C_Gene_QC.csv',records);writecsv(out/'Step94D3C_Edge_Coverage.csv',cov);writecsv(out/'Step94D3C_Eligible_Genes.csv',[{'Gene':g} for g in eligible]) if eligible else (out/'Step94D3C_Eligible_Genes.csv').write_text('Gene\n',encoding='utf-8')
    local=out/'GSE140343_Normalized_Expression_LOCAL_ONLY.npz';np.savez_compressed(local,genes=np.array(eligible,dtype=str),normal=n,tumor=t,pair_indices=np.arange(1,50));gate=len(eligible)>=800 and all(x['Gate_Pass'] for x in cov)
    report=dict(status='PASS_HOLDOUT_TECHNICAL_QC_REVIEW_REQUIRED' if gate else 'FAIL_HOLDOUT_COVERAGE_GATE_NO_EVALUATION',pairs=49,frozen_genes=1000,mapped_genes=998,eligible_genes=len(eligible),qc_status_counts=dict(Counter(x['QC_Status'] for x in records)),coverage_gate_pass=bool(gate),edge_coverage=cov,mapping_archive_sha256=DIGEST,frozen_mapping_sha256=mapping_hash,freeze_sha256=r['freeze_sha256'],local_matrix_path=str(local.relative_to(PHASE)),local_matrix_sha256=sha(local.read_bytes()),source_hashes={x['URL']:x['SHA256'] for x in manifest},script_sha256=sha(Path(__file__).read_bytes()),numeric_expression_values_parsed=True,algorithm_frozen=True,mapping_frozen=True,correlations_computed=False,expression_values_exported=False,performance_claim_authorized=False,output_hashes={p.name:sha(p.read_bytes()) for p in sorted(out.iterdir()) if p.suffix!='.npz'})
    (out/'Step94D3C_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    with zipfile.ZipFile(zp,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix!='.npz':z.write(p,p.name)
    print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('STOP: technical QC review before any holdout correlation evaluation')
if __name__=='__main__':main()
