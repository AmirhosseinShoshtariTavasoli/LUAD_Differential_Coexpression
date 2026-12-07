"""Resolve the single documented module variance failure; no new correlations or holdout I/O."""
from pathlib import Path, PureWindowsPath
from collections import Counter
import argparse, datetime, json, zipfile, io
import numpy as np
import Step90C1_Freeze_Module_Mapping_And_QC_v2 as prev
b=prev.b; qc=prev.qc; check=prev.check; rows=prev.rows; sha=prev.sha
PHASE=prev.PHASE
FAILED_ARCHIVE='b21ee0ac0e934f4ecabdf924e4abbdc7f99cda0d133d794cecf56e7a9b089e1a'
PREV_SCRIPT='c595eba0f2b82e103574285cc56b6b2c0921073840a21ac27a92ed0f54ae67db'
GENE='MAGEA6'
KEY=('Method','Condition','Discovery_Module')

def audit_failure(path):
    r,d=b.load(path,FAILED_ARCHIVE,'Step90C1_Report.json',10)
    check(r['status']=='REVIEW_MODULE_VARIANCE_FAILURE' and r['variance_failed_genes']==[GENE] and r['variance_pass_genes']==994 and r['genes']==995 and r['features']==1700 and r['pairs']==77 and r['modules']==34 and r['old_edge_matrix_genes_identical']==152,'Unexpected prior QC result')
    check(r['mapping_archive_sha256']==prev.B_SHA and r['phase4_archive_sha256']==b.SHA46 and r['source_sha256']==b.SOURCE and r['old_edge_matrix_sha256']==prev.MATRIX_SHA and r['script_sha256']==PREV_SCRIPT,'Prior lineage mismatch')
    check(all(not r[k] for k in ('local_matrix_exported','expression_values_in_review_archive','module_analysis_authorized','module_statistics_computed','holdout_accessed','phase13_tuning_authorized')),'Unexpected prior access flags')
    pre=json.loads(d['Pre_QC_Freeze.json']); check(all(b.sha(d[k])==v for k,v in pre['files'].items()) and len(pre['files'])==8 and not pre['module_analysis_authorized'],'Pre-QC freeze mismatch')
    q=rows(d['Gene_Technical_QC.csv']); genes=[x['Gene_Symbol'] for x in rows(d['Frozen_Shared_Gene_Universe.csv'])]; features=rows(d['Frozen_Supported_Features.csv']); mem=rows(d['Frozen_Module_Memberships.csv']); cov=rows(d['Frozen_Module_Coverage.csv'])
    count=Counter(x['Frozen_Gene'] for x in features)
    check(len(genes)==len(set(genes))==995 and [x['Gene'] for x in q]==genes and all(x['Variance_Gate'] in ('PASS','FAIL') and int(x['Supported_Features'])==count[x['Gene']] for x in q) and [x['Gene'] for x in q if x['Variance_Gate']=='FAIL']==[GENE],'QC table mismatch')
    check(len(features)==1700 and count[GENE]==2 and len(mem)==3305 and len(cov)==34,'Feature/membership count mismatch')
    removed=[x for x in mem if x['Gene_Symbol']==GENE]; check(len(removed)==1 and tuple(removed[0][k] for k in KEY)==('WGCNA_Beta10','Normal','brown'),'Unexpected affected module')
    kept=[x for x in mem if x['Gene_Symbol']!=GENE]; cnt=Counter(tuple(x[k] for k in KEY) for x in kept)
    newcov=[]
    for x in cov:
        k=tuple(x[j] for j in KEY); n=cnt[k]; orig=int(x['Original_Size']); old=int(x['Supported_Genes']); check(n==old-int(k==('WGCNA_Beta10','Normal','brown')),'Unexpected membership loss')
        newcov.append(dict(x,Technical_Eligible_Genes=n,Technical_Eligible_Fraction=n/orig,Technical_Excluded_Genes=GENE if n!=old else ''))
    check(len(cnt)==34 and len(kept)==3304 and min(x['Technical_Eligible_Fraction'] for x in newcov)==.95,'Coverage gate failed')
    return r,d,genes,features,kept,newcov,q

def reference_check(path,schema,universe):
    check(sha(path)==b.SHA46,'Phase4 source archive hash mismatch')
    with zipfile.ZipFile(path) as z:
        s=schema['gene_order']; raw=z.read(s['member']); check(b.sha(raw)==s['sha256'],'Reference gene-order hash mismatch'); rr=rows(raw)
        idx={int(x['Matrix_Index_Zero_Based']):x['Gene_Symbol'] for x in rr}; check(len(rr)==len(idx)==1000 and set(idx)==set(range(1000)) and len(set(idx.values()))==1000,'Reference gene indices invalid')
        order=[idx[i] for i in range(1000)]; check(set(universe)<=set(order),'Shared genes absent from reference')
        for cond in ('Normal','Tumor'):
            s=schema[cond]; raw=z.read(s['member']); check(b.sha(raw)==s['sha256'],'Reference NPZ hash mismatch')
            with np.load(io.BytesIO(raw),allow_pickle=False) as m:
                check(m['genes'].tolist()==order,'Reference gene order mismatch '+cond)
                R=m['pearson']; check(R.shape==(1000,1000) and np.isfinite(R).all() and np.max(np.abs(R))<=1+1e-8 and np.allclose(R,R.T,atol=1e-8,rtol=0) and np.allclose(np.diag(R),1,atol=1e-8,rtol=0),'Invalid reference Pearson matrix '+cond)
    return order

def failure_detail(row,n):
    out={}
    for cond,part in [('Normal',row[:n]),('Tumor',row[n:])]:
        def valid(x): return bool(np.isfinite(np.var(x)) and np.var(x)>0 and np.ptp(x)>0)
        out[cond]={'Full_Variance_Pass':valid(part),'Failed_Leave_One_Pair_Count':sum(not valid(np.delete(part,i)) for i in range(n))}
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--accept-qc-exclusion',action='store_true');ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);a=ap.parse_args()
    root=PHASE/'Results/Step90'; r11=PHASE.parent/'phase 11/Results'; p11=r11.parent
    def p(path):return a.archive_dir/path.name if a.archive_dir else path
    failedpath=p(root/'Step90C1_Module_QC_Review_Package.zip')
    r,d,genes,features,kept,cov,q=audit_failure(failedpath)
    check(sha(Path(prev.__file__))==PREV_SCRIPT and sha(Path(qc.__file__))==prev.QC_SCRIPT_SHA,'Previous scripts changed')
    good,bad,original_genes,f,original_cov,lr,pairs,ld=prev.audit(p(root/'Step90B_Module_Mapping_Review_Package.zip'),p(root/'Step90A_Module_Input_Review_Package.zip'),p(r11/'Step85C2/Step85C2_Feature_Review_Package.zip'),p(r11/'Step85C3/Step85C3_Mapping_Review_Package.zip'),p(r11/'Step86/Step86_Input_Lock_Review_Package.zip'))
    check(genes==original_genes and features==good and rows(d['Excluded_Unsupported_Features.csv'])==bad and rows(d['Frozen_Module_Memberships.csv'])==[dict(zip(KEY+('Gene_Symbol',),x)) for x in f if x[3] in set(genes)] and d['Paired_Sample_Order.csv']==ld['Paired_Sample_Order.csv'],'Frozen mapping changed')
    retained=[g for g in genes if g!=GENE]; ff=[x for x in features if x['Frozen_Gene']!=GENE]; drop=[x for x in features if x['Frozen_Gene']==GENE]; check(len(retained)==994 and len(ff)==1698,'Unexpected revised coverage')
    qc.smoke(); check(failure_detail(np.array([0,0,0,1,1,2,3,4.]),4)['Normal']=={'Full_Variance_Pass':True,'Failed_Leave_One_Pair_Count':1},'Failure detail smoke test failed')
    print('PASS: 10 prior QC hashes, mapping lineage, single-gene exclusion, 994 genes, 3304 memberships, all 34 modules; synthetic technical tests',flush=True)
    if a.audit_only: return
    check(a.archive_dir is None and a.accept_qc_exclusion,'Explicit QC exclusion acceptance required; custom archive directory audit-only')
    schema=json.loads(d['Reference_Matrix_Schema.json']); phase4=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip'
    check(prev.reference_schema(phase4)==schema,'Reference schema changed'); reference_check(phase4,schema,retained)
    source=p11/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz';check(sha(source)==b.SOURCE,'Primary source hash mismatch')
    meta=r11/'Step84_Final_Review_Package.zip';check(sha(meta)==prev.META_SHA,'Metadata archive mismatch')
    with zipfile.ZipFile(meta) as z:
        names=[x for x in z.namelist() if x.endswith('Step84C_Sample_Map.csv')];check(len(names)==1,'Sample map unavailable');samples=rows(z.read(names[0]))
    pp=r11/'Step84D/Step84D_GSE40419_Frozen_Pairs.csv';check(sha(pp)==prev.PAIR_SHA,'Pair file changed');original=rows(pp.read_bytes());check(len(samples)==164 and len(original)==77 and all(all(x[k]==y[k] for k in ('Patient_Label','Normal_GSM','Tumor_GSM')) for x,y in zip(original,pairs)),'Sample or pair identity changed')
    oldpath=p11.joinpath(*PureWindowsPath(lr['local_matrix_path']).parts);check(sha(oldpath)==prev.MATRIX_SHA,'Original edge matrix changed')
    out=root/('Step90C1B_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    def write(n,data): (out/n).write_bytes(data)
    def tab(n,rr):write(n,b.csv_bytes(rr,list(rr[0])))
    tab('Frozen_Module_Memberships.csv',kept);tab('Frozen_Shared_Gene_Universe.csv',[{'Gene_Symbol':g} for g in retained]);tab('Frozen_Supported_Features.csv',ff);tab('Excluded_Variance_Features.csv',drop);tab('Frozen_Module_Coverage.csv',cov)
    for n in ('Paired_Sample_Order.csv','Reference_Matrix_Schema.json','Excluded_Unsupported_Features.csv'):write(n,d[n])
    design=d['Module_Design.md'].decode(); amendment='\n## Technical QC amendment\nMAGEA6 and its two supported rows are excluded solely because of the recorded variance gate failure. The common universe is now 994 genes; 3,304 memberships and 34 modules remain. Both reference and validation matrices must be restricted to the same universe. Original 68 hypotheses, permutation count, statistics, seed and Holm procedure remain unchanged. No module reselection, no holdout access, and no Phase13 tuning from GSE40419. The gene-label null is competitive and conditional on exchangeability; this is not full NetRep. No preservation outcomes authorized until final review.\n';write('Module_Design.md',(design+amendment).encode())
    write('Pre_QC_Amendment_Freeze.json',b.js({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'prior_archive_sha256':FAILED_ARCHIVE,'files':{x.name:sha(x) for x in out.iterdir()},'module_analysis_authorized':False}))
    got,matrix,counts=qc.extract(source,features,samples,original,36742);check(got==genes and matrix.shape==(995,154) and sum(counts.values())==1700,'Unexpected full matrix coverage');ok=qc.variance_gate(matrix,77);check([g for g,v in zip(genes,ok) if not v]==[GENE],'Prior failure not reproduced or additional variance failures')
    detail=failure_detail(matrix[genes.index(GENE)],77);write('MAGEA6_Variance_Diagnostic.json',b.js(detail))
    matrix=matrix[ok];check(matrix.shape==(994,154) and qc.variance_gate(matrix,77).all(),'Final variance gate failed')
    with np.load(oldpath,allow_pickle=False) as old:
        for k,field in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]:check(old[k].tolist()==[x[field] for x in pairs],'Original pair order changed')
        ix=[retained.index(g) for g in old['genes'].tolist()];check(len(ix)==152 and np.array_equal(matrix[ix,:77],old['normal']) and np.array_equal(matrix[ix,77:],old['tumor']),'Overlapping edge matrix changed')
    tab('Gene_Technical_QC.csv',[dict(Gene=g,Supported_Features=counts[g],Variance_Gate='PASS') for g in retained]);local=out/'GSE40419_Module_Expression_LOCAL_ONLY.npz'
    np.savez_compressed(local,genes=np.array(retained),patient_labels=np.array([x['Patient_Label'] for x in pairs]),normal_gsm=np.array([x['Normal_GSM'] for x in pairs]),tumor_gsm=np.array([x['Tumor_GSM'] for x in pairs]),normal=matrix[:,:77],tumor=matrix[:,77:])
    with np.load(local,allow_pickle=False) as m:check(m['genes'].tolist()==retained and np.array_equal(m['normal'],matrix[:,:77]) and np.array_equal(m['tumor'],matrix[:,77:]),'Local matrix roundtrip mismatch')
    hashes={x.name:sha(x) for x in out.iterdir() if x!=local};report=dict(status='PASS_AMENDED_MODULE_QC_REVIEW_REQUIRED',genes=994,features=1698,modules=34,retained_memberships=3304,pairs=77,matrix_shape=list(matrix.shape),variance_pass_genes=994,variance_failed_genes=[],excluded_variance_gene=GENE,excluded_variance_features=2,min_module_coverage=min(x['Technical_Eligible_Fraction'] for x in cov),prior_failure_reproduced=True,variance_diagnostic=detail,reference_matrix_alignment_verified=True,old_edge_matrix_genes_identical=152,prior_archive_sha256=FAILED_ARCHIVE,phase4_archive_sha256=b.SHA46,source_sha256=b.SOURCE,old_edge_matrix_sha256=prev.MATRIX_SHA,local_matrix_sha256=sha(local),local_matrix_path=str(local.relative_to(PHASE)),local_matrix_exported=True,expression_values_in_review_archive=False,module_analysis_authorized=False,module_statistics_computed=False,holdout_accessed=False,phase13_tuning_authorized=False,script_sha256=sha(Path(__file__)),output_hashes=hashes)
    write('Step90C1B_Report.json',b.js(report));pack=root/'Step90C1B_Amended_Module_QC_Review_Package.zip'
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for n in sorted(list(hashes)+['Step90C1B_Report.json']):z.write(out/n,n)
    print(json.dumps(report,indent=2));print('Output:',out);print('UPLOAD:',pack);print('NEXT: final input review and Step90C2 permutation testing')
if __name__=='__main__':main()
