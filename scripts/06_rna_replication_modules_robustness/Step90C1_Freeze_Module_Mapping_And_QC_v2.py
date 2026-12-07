"""Freeze module identifiers and technical QC only; no new correlations or holdout I/O."""
from pathlib import Path, PureWindowsPath
from collections import Counter, defaultdict
import argparse, csv, io, json, hashlib, zipfile, datetime, sys
import numpy as np
import Step90B_Reconcile_Module_Gene_Universe as b
PHASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(PHASE.parent/'phase 11/Scripts'))
import Step85C5_Final_Technical_QC as qc
B_SHA='bbbbe179ba47f172d1746a85026d125f9842f403c659cd28307603cff92f3fe4'
LOCK_SHA='fd0728def2171a38f8f0def7a1d2ad0aa8ecc647b5b0f041f78ed2e16a2e31ae'
META_SHA='afcfd641bd8742422b21e0e2c0fb56a9c6a9cf8cb736fd701cf41130d686847d'
PAIR_SHA='416ba993a19efa21f64b7ef68dc66f06a492e8f48759f6c9f4e44087450bfb12'
MATRIX_SHA='5add28d165eeb0d57e280a7f5d78d40db323ea943d06316da4a2047504b9d8e5'
QC_SCRIPT_SHA='b68e86041afc6786d58becc9aa3f319a02b7b1d460cac1201f69b0bdb3b7514d'
check=b.check; rows=b.read_rows; digest=b.sha

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for c in iter(lambda:f.read(1024*1024),b''): h.update(c)
    return h.hexdigest()

def audit(p, a, inv, mp, lock):
    check(sha(p)==B_SHA,'Step90B archive hash mismatch')
    with zipfile.ZipFile(p) as z:
        r=json.loads(z.read('Step90B_Report.json')); m=r['output_hashes']; names=z.namelist()
        check(len(m)==95 and len(names)==len(set(names)) and set(names)==set(m)|{'Step90B_Report.json'},'Mapping manifest mismatch')
        # Stream large raw XML entries to bound memory use.
        for k,v in m.items():
            h=hashlib.sha256()
            with z.open(k) as f:
                for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
            check(h.hexdigest()==v,'Manifest mismatch: '+k)
        ledger=json.loads(z.read('New_Reference_Ledger.json')); ids=[]
        check(len(ledger)==87 and len({x['file'] for x in ledger})==87,'New ledger size mismatch')
        for x in ledger:
            check(x['sha256']==m[x['file']] and x['bytes']==z.getinfo(x['file']).file_size and set(x['requested_ids'])==set(x['returned_ids']),'Ledger mismatch')
            ids.extend(x['returned_ids'])
        check(len(ids)==len(set(ids))==870,'New gene ID inventory mismatch')
        d={k:z.read(k) for k in m if not k.startswith('Raw_New/')}
    check(r['status']=='COMPLETE_MODULE_MAPPING_REVIEW_REQUIRED' and all(not r[k] for k in ('module_mapping_frozen','module_analysis_authorized','expression_accessed','holdout_accessed','phase13_tuning_authorized')),'Unexpected mapping state')
    check(r['step90a_archive_sha256']==b.SHA90A and r['inventory_archive_sha256']==b.SHAINV and r['prior_mapping_archive_sha256']==b.SHAMAP and r['source_sha256']==b.SOURCE,'Mapping lineage mismatch')
    ar,ad=b.load(a,b.SHA90A,'Step90A_Report.json',26); genes,mods,f,headers=b.memberships(ad)
    check(rows(d['Original_Focus_Memberships.csv'])==[dict(zip(('Method','Condition','Discovery_Module','Gene_Symbol'),x)) for x in f] and rows(d['Original_Gene_Universe.csv'])==[{'Gene_Symbol':g} for g in genes],'Original membership or universe changed')
    check(json.loads(d['Original_Module_Source_Projections.json'])==headers,'Original module source projections changed')
    ir,iv=b.load(inv,b.SHAINV,'Step85C2_Report.json',3); mr,mv=b.load(mp,b.SHAMAP,'Step85C3_Report.json',21)
    check(digest(mv['Raw/hgnc_complete_set.txt'])==r['hgnc_snapshot_sha256'] and mr['source_sha256']==ir['source_sha256']==b.SOURCE,'Annotation snapshot mismatch')
    inventory=rows(iv['Step85C2_Feature_Inventory.csv']); lookup={x['Row']:x for x in inventory}; check(len(lookup)==36742,'Inventory changed')
    cand=rows(d['Module_Feature_Map_REVIEW_ONLY.csv']); good=[x for x in cand if x['Status']=='REVIEW_SUPPORTED']; bad=[x for x in cand if x['Status']!='REVIEW_SUPPORTED']
    check(len(cand)==1750 and len(good)==1700 and len(bad)==50 and all(x['Status']=='REVIEW_FLAGGED' for x in bad),'Feature status counts changed')
    check(len({x['Row'] for x in good})==1700 and all(x['Frozen_Gene'] in genes and x['Flags']=='' and x['Global_Accession_Count']=='1' and (x['NCBI_Accession_Match']=='1' or x['HGNC_Accession_Match']=='1') for x in good),'Ambiguous supported row')
    for x in cand: check(all(x[k]==lookup[x['Row']][k] for k in qc.FIELDS),'Feature identity mismatch')
    counts=Counter(x['Frozen_Gene'] for x in good); allcounts=Counter(x['Frozen_Gene'] for x in cand); summary=rows(d['Module_Gene_Mapping_REVIEW_ONLY.csv'])
    check([x['Frozen_Gene'] for x in summary]==genes and all(int(x['Supported_Rows'])==counts[x['Frozen_Gene']] and int(x['Candidate_Rows'])==allcounts[x['Frozen_Gene']] for x in summary),'Gene mapping summary mismatch')
    missing=sorted(set(genes)-set(counts));check(missing==['DLC1','FCGR1BP','HLA-DRB4','MUC5AC','UGT2B15'],'Unexpected missing genes')
    prior={(x['Frozen_Gene'],x['Row']) for x in rows(mv['Candidate_Feature_Map_REVIEW_ONLY.csv']) if x['Status']=='REVIEW_SUPPORTED'}
    current={(x['Frozen_Gene'],x['Row']) for x in good}; prior_genes={x['Frozen_Gene'] for x in rows(mv['Candidate_Feature_Map_REVIEW_ONLY.csv'])}
    check(prior=={x for x in current if x[0] in prior_genes} and not rows(d['Prior_Edge_Mapping_Differences_REVIEW_ONLY.csv']),'Previously frozen edge mappings changed')
    cov,covered=b.coverage(mods,summary,set(genes)&{x['gene'] for x in inventory});oldcov=rows(d['Module_Coverage_REVIEW_ONLY.csv'])
    check(rows(b.csv_bytes(cov,list(cov[0])))==oldcov and len(covered)==995 and min(x['Supported_Fraction'] for x in cov)==.95,'Coverage table mismatch')
    lr,ld=b.load(lock,LOCK_SHA,'Step86_Report.json',7)
    check(lr['local_matrix_sha256']==MATRIX_SHA and lr['pairs']==77 and lr['genes']==152 and not lr['holdout_accessed'] and not lr['module_analysis_authorized'],'Edge lock mismatch')
    pairs=rows(ld['Paired_Sample_Order.csv']);check(len(pairs)==77 and len({x['Patient_Label'] for x in pairs})==77,'Pair inventory mismatch')
    return good,bad,sorted(covered),f,cov,lr,pairs,ld

def reference_schema(p):
    check(sha(p)==b.SHA46,'Original Phase4 archive changed')
    out={}
    with zipfile.ZipFile(p) as z:
        for condition in ('Normal','Tumor'):
            name=f'Results/Step33B/Step33B_GSE19804_{condition}_Raw.npz'
            raw=z.read(name); schema={}
            # Inspect only NumPy headers; never load pickle objects.
            with zipfile.ZipFile(io.BytesIO(raw)) as nz:
                for k in nz.namelist():
                    check(k.endswith('.npy'),'Unexpected NPZ member')
                    with nz.open(k) as stream:
                        version=np.lib.format.read_magic(stream)
                        # Use public NumPy APIs; never deserialize array payloads.
                        if version == (1, 0):
                            shape,fortran,dtype=np.lib.format.read_array_header_1_0(stream)
                        elif version == (2, 0):
                            shape,fortran,dtype=np.lib.format.read_array_header_2_0(stream)
                        else:
                            raise ValueError(f'Unsupported NPY header version {version} in {name}:{k}; schema review required')
                    schema[k]={'shape':list(shape),'dtype':str(dtype),'fortran':bool(fortran)}
            out[condition]={'member':name,'sha256':digest(raw),'arrays':schema}
            check(any(x['shape']==[1000,1000] for x in schema.values()),'No 1000x1000 reference array found')
        name='Results/Step33B/Step33B_Gene_Order.csv'; raw=z.read(name); rr=rows(raw)
        check(len(rr)==1000,'Reference gene order row count mismatch')
        out['gene_order']={'member':name,'sha256':digest(raw),'columns':list(rr[0]),'rows':len(rr)}
    return out

DESIGN='''# Step90C1 — Frozen module mapping and proposed preservation design

All 34 original focus modules remain separate, keyed by construction method, discovery condition, and module label. Use only supported feature rows, median(log2(RPKM+1)), and the 77 locked pairs. Five annotation-unresolved genes are omitted from the shared 995-gene universe; 50 unsupported feature rows are excluded. Freeze the resulting memberships; no data-driven replacement or module reselection. Every retained gene must pass full and delete-one-pair variance QC in both conditions. No automatic exclusion if QC fails.

Preservation (Step90C2): same-condition GSE19804 versus GSE40419 Pearson correlation structure, restricted to the shared universe. Use a documented two-statistic NetRep-inspired permutation analysis, NOT the full seven-statistic NetRep implementation: (1) signed density = mean of sign(reference r_ij) * validation r_ij across unordered within-module pairs; (2) pattern concordance = Pearson correlation between the reference and validation vectors of within-module correlations. For each frozen module, use 20,000 ordered draws of distinct validation genes uniformly without replacement from the shared universe, keeping the reference vector and module size fixed. Upper-tail Monte Carlo p=(1+#null >= observed)/(20001). This is a competitive gene-label null conditional on the observed validation network; validity requires the specified label-exchangeability null, not patient-level correlation equality. Shared genes and biological differences in gene properties limit interpretation. Constant/undefined statistics are untestable and included as p=1 for multiplicity, not reported as negative evidence. Holm across all 68 module-statistic hypotheses at 0.05; report both statistics separately; call joint evidence only when both pass. No independent-edge tests. Use fixed seed 9002026, record versions. No claim of full topology or exact equality, no full NetRep claim. Reference schema and alignment require final review before preservation computation.

Differential connectivity (Step90D): signed mean Pearson r(tumor) minus mean Pearson r(adjacent normal) within each frozen mapped module; paired patient resampling, separate from preservation. A separate inferential calibration/design review is required; no raw tumor/normal swaps under a weak correlation-equality null. Module results are complementary, not part of the primary edge-testing family. No GSE140343 access and no use of GSE40419 results to tune Phase13. This document does not authorize module outcome analysis.
'''

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);ap.add_argument('--accept-module-design',action='store_true'); a=ap.parse_args()
    root=PHASE/'Results/Step90'; p11=PHASE.parent/'phase 11'; r11=p11/'Results'
    def p(path):return a.archive_dir/path.name if a.archive_dir else path
    good,bad,genes,f,cov,lr,pairs,ld=audit(p(root/'Step90B_Module_Mapping_Review_Package.zip'),p(root/'Step90A_Module_Input_Review_Package.zip'),p(r11/'Step85C2/Step85C2_Feature_Review_Package.zip'),p(r11/'Step85C3/Step85C3_Mapping_Review_Package.zip'),p(r11/'Step86/Step86_Input_Lock_Review_Package.zip'))
    check(sha(Path(qc.__file__))==QC_SCRIPT_SHA,'QC implementation changed');qc.smoke()
    print('PASS: 95 manifest hashes, 87 reference ledger entries, original memberships, 1700 supported and 50 excluded rows, 995 genes, no edge mapping changes',flush=True)
    if a.audit_only:return
    check(a.archive_dir is None and a.accept_module_design,'Explicit design acceptance required; custom paths for audit only')
    ref=reference_schema(PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip')
    source=p11/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz';check(sha(source)==b.SOURCE,'Primary source hash mismatch')
    meta=r11/'Step84_Final_Review_Package.zip';check(sha(meta)==META_SHA,'Original metadata archive changed')
    with zipfile.ZipFile(meta) as z:
        names=[x for x in z.namelist() if x.endswith('Step84C_Sample_Map.csv')];check(len(names)==1,'Sample map unavailable');samples=rows(z.read(names[0]))
    pp=r11/'Step84D/Step84D_GSE40419_Frozen_Pairs.csv';check(sha(pp)==PAIR_SHA,'Frozen pairs changed');original=rows(pp.read_bytes())
    check(len(samples)==164 and len(original)==77 and all(all(x[k]==y[k] for k in ('Patient_Label','Normal_GSM','Tumor_GSM')) for x,y in zip(original,pairs)),'Sample or pair identity changed')
    out=root/('Step90C1_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    def write(name,data): (out/name).write_bytes(data)
    def tab(name,rr,fields=None):write(name,b.csv_bytes(rr,fields or list(rr[0])))
    keep=set(genes); membership=[dict(zip(('Method','Condition','Discovery_Module','Gene_Symbol'),x)) for x in f if x[3] in keep]
    tab('Frozen_Module_Memberships.csv',membership);tab('Frozen_Supported_Features.csv',good);tab('Excluded_Unsupported_Features.csv',bad);tab('Frozen_Shared_Gene_Universe.csv',[{'Gene_Symbol':g} for g in genes]);tab('Frozen_Module_Coverage.csv',cov);write('Paired_Sample_Order.csv',ld['Paired_Sample_Order.csv']);write('Reference_Matrix_Schema.json',b.js(ref));write('Module_Design.md',DESIGN.encode())
    # Mapping and design files are written before reading the larger expression matrix.
    frozen_hashes={x.name:sha(x) for x in out.iterdir()}
    write('Pre_QC_Freeze.json',b.js({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'files':frozen_hashes,'mapping_archive_sha256':B_SHA,'module_analysis_authorized':False}))
    got,matrix,counts=qc.extract(source,good,samples,original,36742);check(got==genes and matrix.shape==(995,154) and sum(counts.values())==1700,'Unexpected matrix coverage')
    ok=qc.variance_gate(matrix,77); failed=[g for g,v in zip(genes,ok) if not v]
    path=p11.joinpath(*PureWindowsPath(lr['local_matrix_path']).parts);check(sha(path)==MATRIX_SHA,'Original local edge matrix changed')
    with np.load(path,allow_pickle=False) as old:
        for k,field in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]:check(old[k].tolist()==[x[field] for x in pairs],'Old matrix pair ordering changed')
        ix=[genes.index(g) for g in old['genes'].tolist()];check(len(ix)==152 and np.array_equal(matrix[ix,:77],old['normal']) and np.array_equal(matrix[ix,77:],old['tumor']),'Old and new overlapping gene expression differ')
    tab('Gene_Technical_QC.csv',[dict(Gene=g,Supported_Features=counts[g],Variance_Gate='PASS' if v else 'FAIL') for g,v in zip(genes,ok)])
    local=out/'GSE40419_Module_Expression_LOCAL_ONLY.npz'
    if not failed:
        np.savez_compressed(local,genes=np.array(genes),patient_labels=np.array([x['Patient_Label'] for x in pairs]),normal_gsm=np.array([x['Normal_GSM'] for x in pairs]),tumor_gsm=np.array([x['Tumor_GSM'] for x in pairs]),normal=matrix[:,:77],tumor=matrix[:,77:])
        with np.load(local,allow_pickle=False) as m:check(np.array_equal(m['normal'],matrix[:,:77]) and np.array_equal(m['tumor'],matrix[:,77:]),'Matrix roundtrip mismatch')
    hashes={x.name:sha(x) for x in out.iterdir() if x!=local}
    report=dict(status='PASS_MODULE_TECHNICAL_QC_REVIEW_REQUIRED' if not failed else 'REVIEW_MODULE_VARIANCE_FAILURE',modules=34,original_memberships=3320,retained_memberships=len(membership),genes=995,features=1700,excluded_features=50,pairs=77,matrix_shape=list(matrix.shape),variance_pass_genes=int(ok.sum()),variance_failed_genes=failed,old_edge_matrix_genes_identical=152,min_module_coverage=min(x['Supported_Fraction'] for x in cov),mapping_archive_sha256=B_SHA,phase4_archive_sha256=b.SHA46,source_sha256=b.SOURCE,old_edge_matrix_sha256=MATRIX_SHA,local_matrix_sha256=sha(local) if not failed else None,local_matrix_exported=not failed,expression_values_in_review_archive=False,module_analysis_authorized=False,module_statistics_computed=False,holdout_accessed=False,phase13_tuning_authorized=False,script_sha256=sha(Path(__file__)),output_hashes=hashes)
    write('Step90C1_Report.json',b.js(report)); pack=root/'Step90C1_Module_QC_Review_Package.zip'
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for n in sorted(list(hashes)+['Step90C1_Report.json']):z.write(out/n,n)
    print(json.dumps(report,indent=2));print('Output:',out);print('UPLOAD:',pack);print('NEXT: review reference schema and QC before module tests; no holdout access')
if __name__=='__main__':main()
