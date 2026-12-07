"""Frozen two-statistic competitive module preservation test; not full NetRep.
Run from phase 12; NumPy only. No holdout I/O. --audit-only verifies the QC package.
"""
from pathlib import Path, PureWindowsPath
from collections import Counter, defaultdict
import argparse, csv, datetime, hashlib, io, json, zipfile, platform
import numpy as np

PHASE = Path(__file__).resolve().parent.parent
ARCHIVE = '5a389e79d7d24037f76ed70f7e6f41d2fb5bbe6bd12039ffefe47d908ece7a83'
REPORT = 'd9ca4a2f75fbc293f2cd79cfcb03a889465ae667378369268861369a074dba07'
REF = '72d8a045fb4ba52437d6ce580dacbb6ee0999e1f6f8332145e3ee50df63b1522'
MATRIX = 'f1c9a5a823279a9eb411b6d584ef4d2e3dd50c8f89e692b4229bfbf137ca9389'
KEY = ('Method','Condition','Discovery_Module')
B, SEED, ALPHA, BATCH = 20000, 9002026, .05, 32

def check(ok,msg):
    if not ok: raise RuntimeError(msg)

def sha(x):
    if isinstance(x,bytes): return hashlib.sha256(x).hexdigest()
    h=hashlib.sha256()
    with open(x,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()

def rows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))

def audit(p):
    check(sha(p)==ARCHIVE,'QC archive SHA-256 mismatch')
    with zipfile.ZipFile(p) as z:
        names=z.namelist(); check(len(names)==len(set(names))==13,'Unexpected archive members')
        d={n:z.read(n) for n in names}
    check(sha(d['Step90C1B_Report.json'])==REPORT,'QC report changed')
    r=json.loads(d['Step90C1B_Report.json']); pre=json.loads(d['Pre_QC_Amendment_Freeze.json'])
    check(len(r['output_hashes'])==12 and set(r['output_hashes'])==set(d)-{'Step90C1B_Report.json'} and all(sha(d[n])==h for n,h in r['output_hashes'].items()),'QC manifest mismatch')
    check(len(pre['files'])==9 and all(sha(d[n])==h for n,h in pre['files'].items()) and not pre['module_analysis_authorized'],'Pre-QC freeze mismatch')
    check(r['status']=='PASS_AMENDED_MODULE_QC_REVIEW_REQUIRED' and r['reference_matrix_alignment_verified'] and r['prior_failure_reproduced'] and r['local_matrix_exported'] and r['local_matrix_sha256']==MATRIX and r['phase4_archive_sha256']==REF and r['old_edge_matrix_genes_identical']==152 and not r['variance_failed_genes'],'Unexpected QC state')
    check(all(not r[k] for k in ('module_analysis_authorized','module_statistics_computed','holdout_accessed','phase13_tuning_authorized','expression_values_in_review_archive')),'Unexpected access flags')
    genes=[x['Gene_Symbol'] for x in rows(d['Frozen_Shared_Gene_Universe.csv'])]; pairs=rows(d['Paired_Sample_Order.csv']); q=rows(d['Gene_Technical_QC.csv']); features=rows(d['Frozen_Supported_Features.csv']); mem=rows(d['Frozen_Module_Memberships.csv']); cov=rows(d['Frozen_Module_Coverage.csv']); gset=set(genes)
    check(len(genes)==len(gset)==994 and not gset.intersection({'MAGEA6','DLC1','FCGR1BP','HLA-DRB4','MUC5AC','UGT2B15'}),'Gene universe mismatch')
    check(len(pairs)==77 and [int(x['Pair_Index']) for x in pairs]==list(range(1,78)) and len({x['Patient_Label'] for x in pairs})==77 and len({x[k] for x in pairs for k in ('Normal_GSM','Tumor_GSM')})==154,'Pair identity mismatch')
    count=Counter(x['Frozen_Gene'] for x in features)
    check(len(features)==1698 and set(count)==gset and len(q)==994 and [x['Gene'] for x in q]==genes and all(x['Variance_Gate']=='PASS' and int(x['Supported_Features'])==count[x['Gene']] for x in q),'Feature or QC mismatch')
    modules=defaultdict(list)
    for x in mem: modules[tuple(x[k] for k in KEY)].append(x['Gene_Symbol'])
    check(len(mem)==3304 and len(modules)==len(cov)==34 and all(len(v)==len(set(v)) and set(v)<=gset for v in modules.values()),'Module membership mismatch')
    check(Counter((k[0],k[1]) for k in modules)=={('WGCNA_Beta10','Normal'):10,('WGCNA_Beta10','Tumor'):8,('Weighted_Leiden_2pct','Normal'):8,('Weighted_Leiden_2pct','Tumor'):8},'Unexpected module family')
    for x in cov:
        k=tuple(x[j] for j in KEY); n=len(modules[k]); frac=n/int(x['Original_Size'])
        check(n==int(x['Technical_Eligible_Genes']) and abs(frac-float(x['Technical_Eligible_Fraction']))<1e-12 and frac>=.95,'Coverage mismatch')
    return r,d,genes,pairs,dict(modules),cov

def validate_corr(R,n):
    check(R.shape==(n,n) and np.isfinite(R).all() and np.max(np.abs(R))<=1+1e-8 and np.allclose(R,R.T,atol=1e-8,rtol=0) and np.allclose(np.diag(R),1,atol=1e-8,rtol=0),'Invalid correlation matrix')

def load_reference(p,schema,genes):
    check(sha(p)==REF,'Phase4 archive hash mismatch')
    with zipfile.ZipFile(p) as z:
        s=schema['gene_order']; raw=z.read(s['member']); check(sha(raw)==s['sha256'],'Reference order hash mismatch'); rr=rows(raw)
        idx={int(x['Matrix_Index_Zero_Based']):x['Gene_Symbol'] for x in rr}; check(len(rr)==len(idx)==1000 and set(idx)==set(range(1000)) and len(set(idx.values()))==1000,'Invalid reference order')
        order=[idx[i] for i in range(1000)]; lookup={g:i for i,g in enumerate(order)}; take=[lookup[g] for g in genes]; out={}
        for c in ('Normal','Tumor'):
            s=schema[c]; raw=z.read(s['member']); check(sha(raw)==s['sha256'],'Reference NPZ hash mismatch')
            with np.load(io.BytesIO(raw),allow_pickle=False) as m:
                check(m['genes'].tolist()==order,'Reference gene ordering mismatch'); R=m['pearson']; validate_corr(R,1000); out[c]=R[np.ix_(take,take)]
    return out

def load_validation(p,genes,pairs):
    check(sha(p)==MATRIX,'Local validation matrix hash mismatch')
    with np.load(p,allow_pickle=False) as m:
        check(m['genes'].tolist()==genes,'Validation gene order mismatch')
        for k,col in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]: check(m[k].tolist()==[x[col] for x in pairs],'Pair order mismatch: '+k)
        out={}
        for c in ('Normal','Tumor'):
            x=m[c.lower()]; check(x.shape==(994,77) and np.isfinite(x).all() and (np.ptp(x,axis=1)>0).all(),'Invalid expression matrix')
            R=np.corrcoef(x); validate_corr(R,994); out[c]=R
    return out

def stats(ref,v):
    # v: batch x unordered pair values; keep reference vector fixed.
    v=np.atleast_2d(v); density=np.mean(v*np.sign(ref),axis=1)
    u=ref-ref.mean(); un=np.linalg.norm(u); vc=v-v.mean(axis=1,keepdims=True); vn=np.sqrt(np.einsum('ij,ij->i',vc,vc)); den=un*vn
    p=np.full(len(v),np.nan); np.divide(np.einsum('ij,j->i',vc,u),den,out=p,where=den>0)
    return np.column_stack((density,p))

def test_module(R,V,ids,rng,nperm=B,batch=BATCH):
    n=len(ids); a,b=np.triu_indices(n,1); ids=np.asarray(ids,dtype=int); ref=R[ids[a],ids[b]]; observed=stats(ref,V[ids[a],ids[b]])[0]; exceed=np.zeros(2,dtype=int); invalid=np.zeros(2,dtype=int); sums=np.zeros(2); sq=np.zeros(2); lo=np.full(2,np.inf); hi=np.full(2,-np.inf)
    # Ordered samples, without replacement within each draw. Reuse draw for both statistics.
    for start in range(0,nperm,batch):
        m=min(batch,nperm-start); pick=np.stack([rng.choice(len(V),size=n,replace=False) for _ in range(m)])
        val=stats(ref,V[pick[:,a],pick[:,b]]); valid=np.isfinite(val); invalid+=(~valid).sum(axis=0); exceed+=(valid & (val>=observed)).sum(axis=0); sums+=np.where(valid,val,0).sum(axis=0); sq+=np.where(valid,val**2,0).sum(axis=0); lo=np.minimum(lo,np.where(valid,val,np.inf).min(axis=0)); hi=np.maximum(hi,np.where(valid,val,-np.inf).max(axis=0))
    result=[]
    for j in range(2):
        ok=bool(np.isfinite(observed[j]) and invalid[j]==0 and hi[j]>lo[j]); cnt=nperm-int(invalid[j]); mu=float(sums[j]/cnt) if cnt else None; sd=float(np.sqrt(max(0,(sq[j]-sums[j]**2/cnt)/(cnt-1)))) if cnt>1 else None
        result.append(dict(Statistic=('Signed_Density','Pattern_Concordance')[j],Observed=float(observed[j]) if np.isfinite(observed[j]) else None,Null_Mean=mu,Null_SD=sd,Permutations=nperm,Exceedances=int(exceed[j]),Invalid_Null=int(invalid[j]),Testable=ok,Monte_Carlo_P=(1+int(exceed[j]))/(nperm+1) if ok else None,P_For_Holm=(1+int(exceed[j]))/(nperm+1) if ok else 1.0))
    return result

def holm(p):
    p=np.array(p,float); order=np.argsort(p,kind='stable'); adj=np.empty(len(p)); adj[order]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[order])); return adj

def smoke():
    rng=np.random.default_rng(42); R=np.corrcoef(rng.normal(size=(8,30))); ids=[0,2,4,7]; i,j=np.triu_indices(4,1); x=R[np.array(ids)[i],np.array(ids)[j]]; o=stats(x,x)[0]; check(np.allclose(o,[np.mean(abs(x)),1]),'Statistic identity failed')
    a=test_module(R,R,ids,np.random.default_rng(11),37,5); b=test_module(R,R,ids,np.random.default_rng(11),37,5); check(a==b and all(z['Testable'] and z['P_For_Holm']>0 for z in a),'Determinism failed')
    g=np.random.default_rng(11); vals=[]
    for _ in range(37):
        pick=g.choice(8,4,replace=False); v=R[pick[i],pick[j]]; vals.append([np.mean(np.sign(x)*v),np.corrcoef(x,v)[0,1]])
    # Independently reproduce null values; tolerance for floating-point ties in concordance.
    check(np.allclose([z['Null_Mean'] for z in a],np.mean(vals,axis=0)) and a[0]['Exceedances']==sum(v[0]>=o[0] for v in vals),'Direct permutation check failed')
    check(np.allclose(holm([.03,.001,.02,1]),[.06,.004,.06,1]),'Holm failed')
    const=test_module(np.eye(8),np.eye(8),ids,np.random.default_rng(11),5,2);check(not const[1]['Testable'] and const[1]['P_For_Holm']==1,'Undefined statistic gate failed')

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--accept-preservation-design',action='store_true'); ap.add_argument('--audit-only',action='store_true'); ap.add_argument('--archive',type=Path); args=ap.parse_args(); root=PHASE/'Results/Step90'; archive=args.archive or root/'Step90C1B_Amended_Module_QC_Review_Package.zip'
    r,d,genes,pairs,modules,cov=audit(archive); smoke(); print('PASS: 12 QC hashes, 9 pre-QC hashes, 994 genes, 34 modules, 3304 memberships; direct statistic, permutation, Holm and undefined-statistic smoke tests',flush=True)
    if args.audit_only: return
    check(args.accept_preservation_design and args.archive is None,'Explicit acceptance required; custom archive audit-only')
    old=root/'Step90C1_Module_QC_Review_Package.zip'; mapping=root/'Step90B_Module_Mapping_Review_Package.zip'; check(sha(old)==r['prior_archive_sha256'] and sha(mapping)=='bbbbe179ba47f172d1746a85026d125f9842f403c659cd28307603cff92f3fe4','Upstream archive mismatch')
    refpath=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip'; local=PHASE.joinpath(*PureWindowsPath(r['local_matrix_path']).parts)
    # Freeze authorization and computation conventions before computing validation correlations.
    out=root/('Step90C2_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    check(sha(refpath)==REF and sha(local)==MATRIX,'Local input hash mismatch')
    freeze=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),qc_archive_sha256=ARCHIVE,qc_report_sha256=REPORT,reference_archive_sha256=REF,local_matrix_sha256=MATRIX,design_sha256=sha(d['Module_Design.md']),script_sha256=sha(Path(__file__)),seed=SEED,permutations_per_module=B,alpha=ALPHA,holm_family=68,ordered_modules=[list(k) for k in sorted(modules)],module_gene_order='Frozen membership CSV order',rng='NumPy default_rng PCG64',undefined_null_policy='Any undefined null statistic or constant null distribution makes that statistic untestable, p=1 for Holm',comparison='Upper tail >= observed, plus one; no independent-edge p-values',module_analysis_authorized=True,holdout_access_authorized=False,phase13_tuning_authorized=False,python=platform.python_version(),numpy=np.__version__)
    (out/'Step90C2_Analysis_Lock.json').write_text(json.dumps(freeze,indent=2)+'\n',encoding='utf-8'); (out/'Module_Design.md').write_bytes(d['Module_Design.md']);
    R=load_reference(refpath,json.loads(d['Reference_Matrix_Schema.json']),genes); V=load_validation(local,genes,pairs); print('PASS: actual reference and validation matrix hashes, gene and patient order, correlation matrix validation',flush=True)
    index={g:i for i,g in enumerate(genes)}; rng=np.random.default_rng(SEED); results=[]
    for k in sorted(modules):
        ids=[index[g] for g in modules[k]]; z=test_module(R[k[1]],V[k[1]],ids,rng)
        for x in z: results.append(dict(zip(KEY,k))|{'Genes':len(ids),'Within_Module_Pairs':len(ids)*(len(ids)-1)//2}|x)
        print('PERMUTATION',*k,'genes',len(ids),'raw p',[x['Monte_Carlo_P'] for x in z],flush=True)
    check(len(results)==68,'Hypothesis family changed')
    for x,p in zip(results,holm([x['P_For_Holm'] for x in results])): x['Holm_Adjusted_P']=float(p);x['Reject']=bool(x['Testable'] and p<=ALPHA)
    summaries=[]
    for k in sorted(modules):
        a,b=[x for x in results if tuple(x[j] for j in KEY)==k]; check(a['Statistic']=='Signed_Density' and b['Statistic']=='Pattern_Concordance','Statistic order changed')
        summaries.append(dict(zip(KEY,k))|dict(Genes=a['Genes'],Signed_Density=a['Observed'],Density_Holm_P=a['Holm_Adjusted_P'],Density_Reject=a['Reject'],Pattern_Concordance=b['Observed'],Pattern_Holm_P=b['Holm_Adjusted_P'],Pattern_Reject=b['Reject'],Both_Reject=a['Reject'] and b['Reject'],Both_Testable=a['Testable'] and b['Testable']))
    def writecsv(name,data):
        with (out/name).open('w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    writecsv('Step90C2_All_Tests.csv',results);writecsv('Step90C2_Module_Summary.csv',summaries)
    report=dict(status='COMPLETE_COMPETITIVE_PRESERVATION_REVIEW_REQUIRED',genes=994,pairs=77,modules=34,hypotheses=68,permutations_per_module=B,seed=SEED,testable=sum(x['Testable'] for x in results),density_reject=sum(x['Density_Reject'] for x in summaries),pattern_reject=sum(x['Pattern_Reject'] for x in summaries),both_reject=sum(x['Both_Reject'] for x in summaries),either_reject=sum(x['Density_Reject'] or x['Pattern_Reject'] for x in summaries),qc_archive_sha256=ARCHIVE,local_matrix_sha256=MATRIX,reference_archive_sha256=REF,script_sha256=freeze['script_sha256'],holdout_accessed=False,differential_module_analysis_performed=False,phase13_tuning_authorized=False,note='Competitive gene-label null conditional on label exchangeability; not full NetRep, not equality or causal inference. Holm across 68 tests, separate from edge families. No new module selection.',output_hashes={p.name:sha(p) for p in out.iterdir()})
    (out/'Step90C2_Report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8'); package=root/'Step90C2_Preservation_Review_Package.zip'
    # Preserve a previous canonical package rather than overwrite it silently.
    if package.exists(): package=root/(out.name+'_Preservation_Review_Package.zip')
    with zipfile.ZipFile(package,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2));print('UPLOAD:',package);print('NEXT: Step90D design review; no holdout access or Phase13 tuning')

if __name__=='__main__':main()
