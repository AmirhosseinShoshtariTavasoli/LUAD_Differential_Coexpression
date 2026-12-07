"""Step86: outcome-blind gene/edge and sample harmonization; input lock only.
No cross-platform pooling, correlation calculation, holdout access or module tests.
"""
from pathlib import Path
from collections import Counter
import argparse, csv, datetime, json, tempfile, zipfile
import numpy as np
import Step85C5_Final_Technical_QC as qc

PHASE=Path(__file__).resolve().parent.parent
QC_ZIP='c7fa42194321874f9e6835c9f8a96e619860a90b046f51bea87d284818381beb'
QC_REPORT='ce92de23d664040f254e39ec00722ee83630c380946cb1d70449e4ecea9faac0'
EDGE_CUTOFF=4.8055403543250925
check=qc.check; sha=qc.sha; rows=qc.rows; digest=qc.digest

def audit(root,ep,flat=False):
    def package(sub,name):return root/name if flat else root/sub/name
    p=package('Step85C5','Step85C5_Technical_QC_Review_Package.zip')
    r,d=qc.previous.unpack(p,'Step85C5',QC_ZIP)
    check(digest(d['Step85C5_Report.json'])==QC_REPORT,'QC report changed')
    rr,rd,features,eligible=qc.audit(package('Step85C4','Step85C4_Reduced_Graph_Review_Package.zip'),package('Step85C3','Step85C3_Mapping_Review_Package.zip'),package('Step85C2','Step85C2_Feature_Review_Package.zip'),ep)
    check(r['status']=='PASS_FINAL_TECHNICAL_QC_REVIEW_REQUIRED' and r['technical_QC_complete'] and r['local_matrix_exported'] and r['variance_failed_genes']==[], 'Prior QC gate failed')
    for key in ('expression_values_in_review_archive','correlations_computed','differential_outcomes_computed','differential_outcome_access_authorized','holdout_accessed'):
        check(r[key] is False,'Unexpected prior state: '+key)
    check(r['reduced_archive_sha256']==qc.ARCHIVE and r['reduced_report_sha256']==qc.REPORT and r['freeze_report_sha256']==rr['freeze_report_sha256'] and r['source_sha256']==rr['sealed_compressed_sha256'],'QC lineage mismatch')
    check(r['script_sha256']==sha(Path(qc.__file__)),'QC source code mismatch')
    check(r['matrix_shape']==[152,154] and r['genes']==r['variance_pass_genes']==152 and r['pairs']==77 and r['edges']==198 and r['secondary_family']==200 and r['supported_features']==250 and r['global_cutoff']==qc.CUTOFF and r['aggregation']=='median(log2(RPKM+1))','QC dimensions/scale mismatch')
    for k in ('Frozen_Cutoff.json','Reduced_Frozen_Edges.csv','Technical_Coverage_Amendment.md'):check(d[k]==rd[k],'Coverage freeze file changed: '+k)
    counts=Counter(f['Frozen_Gene'] for f in features); genes=sorted(counts)
    gqc=rows(d['Gene_Technical_QC.csv']);check([x['Gene'] for x in gqc]==genes and all(x['Variance_Gate']=='PASS' and int(x['Supported_Features'])==counts[x['Gene']] for x in gqc),'Gene technical QC mismatch')
    pairs=rows(d['Paired_Sample_Order.csv']);check(len(pairs)==77 and [int(x['Pair_Index']) for x in pairs]==list(range(1,78)) and len({x['Patient_Label'] for x in pairs})==77 and len({x[k] for x in pairs for k in ('Normal_GSM','Tumor_GSM')})==154,'Pair order/identity mismatch')
    orig=rows(ep.read_bytes());check(len(orig)==200 and [int(x['Discovery_Rank']) for x in orig]==list(range(1,201)),'Original edge family changed')
    lookup={g:i for i,g in enumerate(genes)}; E={int(x['Discovery_Rank']):x for x in eligible};out=[]
    for x in orig:
        rank=int(x['Discovery_Rank']); a,b=x['Gene_A'],x['Gene_B']; delta=float(x['Discovery_Delta_R']);check(np.isfinite(delta) and delta!=0,'Invalid discovery direction')
        use=a in lookup and b in lookup;check(use==(rank in E),'Eligibility mismatch')
        if use:check(all(E[rank][k]==x[k] for k in ('Gene_A','Gene_B','Discovery_Delta_R')),'Frozen edge changed')
        out.append(dict(Discovery_Rank=rank,Gene_A=a,Gene_B=b,Discovery_Delta_R=x['Discovery_Delta_R'],Discovery_Sign=1 if delta>0 else -1,Primary_Eligible=int(use),Secondary_Eligible=int(use),Gene_A_Index0=lookup.get(a,''),Gene_B_Index0=lookup.get(b,''),Reason='' if use else 'MUC5AC_NO_SUPPORTED_FEATURE'))
    check([x['Discovery_Rank'] for x in out if not x['Primary_Eligible']]==[21,26],'Unexpected exclusions')
    # The edge cutoff is checked against the exact earlier independent recalibration archive.
    b3= root/'Step85B3_Calibration_Package.zip'
    with zipfile.ZipFile(b3) as z:
        check(sha(b3)=='5e81d74fcb0ac1e5b14186e3edc221cd7ebcfe9e2cd52d9f7a20c253b9e0115d','Secondary calibration archive changed')
        br=json.loads(z.read('Step85B3_Report.json'))
        design=json.loads(z.read('Step85B3_Frozen_Design.json'))
        cut=[x['Cutoff'] for x in design['cutoffs'] if x['N']==77 and x['Alpha']==.00025]
        check(cut==[EDGE_CUTOFF] and br['family_gate_counts']=={'PASS':9,'FAIL':0,'INDETERMINATE':0},'Secondary calibration mismatch')
    return r,d,genes,pairs,out

def check_matrix(p,genes,pairs,expected_hash):
    check(sha(p)==expected_hash,'Local matrix hash mismatch')
    with np.load(p,allow_pickle=False) as m:
        check(set(m.files)=={'genes','patient_labels','normal_gsm','tumor_gsm','normal','tumor'},'Unexpected matrix inventory')
        check(m['genes'].tolist()==genes,'Gene order mismatch')
        for k,field in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]:check(m[k].tolist()==[x[field] for x in pairs],'Pair order mismatch: '+k)
        n=len(pairs);g=len(genes);check(m['normal'].shape==m['tumor'].shape==(g,n),'Matrix dimension mismatch')
        for k in ('normal','tumor'):check(m[k].dtype==np.float64 and np.isfinite(m[k]).all() and (m[k]>=0).all(),'Invalid expression scale or data')
        check(qc.variance_gate(np.concatenate([m['normal'],m['tumor']],axis=1),n).all(),'Variance gate changed')

def smoke():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.npz'; pairs=[dict(Patient_Label=str(i),Normal_GSM='N'+str(i),Tumor_GSM='T'+str(i)) for i in range(4)]
        kw=dict(genes=['A','B'],patient_labels=[x['Patient_Label'] for x in pairs],normal_gsm=[x['Normal_GSM'] for x in pairs],tumor_gsm=[x['Tumor_GSM'] for x in pairs],normal=np.array([[0.,1.,2.,3.],[1.,2.,4.,5.]]),tumor=np.array([[0.,2.,3.,5.],[0.,1.,3.,4.]]))
        np.savez_compressed(p,**kw);check_matrix(p,['A','B'],pairs,sha(p))
        try:check_matrix(p,['A','B'],pairs[::-1],sha(p))
        except RuntimeError:pass
        else:raise RuntimeError('Pair reversal accepted')
        try:check_matrix(p,['A','B'],pairs,'0'*64)
        except RuntimeError:pass
        else:raise RuntimeError('Hash mismatch accepted')
    print('PASS: synthetic matrix validation, reversed-pair and bad-hash rejection')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--run',type=Path);ap.add_argument('--archive-dir',type=Path);ap.add_argument('--edges',type=Path);ap.add_argument('--self-test',action='store_true');ap.add_argument('--attest-outcome-firewall',action='store_true');a=ap.parse_args()
    root=a.archive_dir or PHASE/'Results';ep=a.edges or PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv'
    r,d,genes,pairs,edges=audit(root,ep,flat=a.archive_dir is not None)
    print('PASS: 5 QC output hashes, reduced graph calibration lineage, 200 original edge identities, 198 eligible directions and secondary threshold')
    smoke()
    if a.self_test:return
    check(a.archive_dir is None and a.edges is None,'Custom archive/edge paths allowed only for self-test')
    check(a.attest_outcome_firewall,'Attest no new differential outcomes computed, holdout remains unused, and primary outcomes will not tune Phase13 methods')
    check(a.run is not None,'Specify exact Step85C5 run directory')
    run=a.run.resolve();check(run.parent==(root/'Step85C5').resolve(),'Run path outside Step85C5')
    for k,v in d.items():check(sha(run/k)==digest(v),'Local reviewed file changed: '+k)
    links=qc.previous.cal.old.verify();rr=json.loads((root/'Step85B5/Step85B5_Report.json').read_text(encoding='utf-8-sig'))
    fp=root/'Step85B5/Step85B5_Report.json';check(sha(fp)==r['freeze_report_sha256'] and all(rr[k]==v for k,v in links.items()),'Local freeze lineage changed')
    check(sha(fp.parent/'Step85B5_Frozen_Statistical_Amendment.md')==rr['amendment_sha256'] and not rr['differential_outcome_access_authorized'],'Method amendment changed')
    pp=root/'Step84D/Step84D_GSE40419_Frozen_Pairs.csv';check(sha(pp)==r['pair_file_sha256'],'Frozen pairs file changed')
    original_pairs=rows(pp.read_bytes());check(len(original_pairs)==77 and all(all(x[k]==y[k] for k in ('Patient_Label','Normal_GSM','Tumor_GSM')) for x,y in zip(original_pairs,pairs)),'Frozen patient pairing changed')
    matrix=run/'GSE40419_Gene_Expression_LOCAL_ONLY.npz';check_matrix(matrix,genes,pairs,r['local_matrix_sha256'])
    print('PASS: local matrix hash, gene order, pair order, finite values and full/leave-one-pair variance')
    # Pearson correlations are calculated separately within each cohort and condition; no shared scaling or batch correction across platforms.
    out=root/'Step86'/'Frozen_Inputs';out.mkdir(parents=True,exist_ok=False)
    qc.write(out/'Frozen_Edge_Family.csv',edges)
    qc.write(out/'Frozen_Gene_Order.csv',[dict(Index0=i,Gene=g) for i,g in enumerate(genes)])
    for k in ('Paired_Sample_Order.csv','Frozen_Cutoff.json','Reduced_Frozen_Edges.csv','Technical_Coverage_Amendment.md'):(out/k).write_bytes(d[k])
    notes='''# Step 86 — Primary confirmatory input lock\n\nGSE19804 discovery microarray and GSE40419 RNA-seq measurements remain on their respective prespecified scales; no pooling, cross-cohort quantile normalization, or cross-platform batch adjustment. Harmonization is by verified gene identity and identical edge definition, not expression magnitude. Within each condition, Pearson correlations will be computed separately using all 77 frozen pairs and the median(log2(RPKM+1)) expression proxy. This does not imply identical platform-specific measurement properties; technical differences and transcript coverage remain limitations.\n\nPrimary: equal-weight mean of discovery-signed raw Pearson tumor-minus-adjacent-normal differences for 198 eligible edges; paired delete-one jackknife SE; reject only at fixed T >= 2.0256474173366197. Secondary: frozen 200-edge family, 198 eligible; two MUC5AC edges untestable, fixed n=77 one-sided Fisher jackknife threshold 4.8055403543250925. No Holm/FDR pseudo-p-values. Simulation calibration is bounded; low individual-edge power remains. No further gene or patient removal without a documented pre-outcome amendment.\n\nAuthorization is restricted to this primary and secondary edge framework in Phase 12. The 34 original modules require separate input/membership and inference specification before module outcomes; this lock does not authorize module testing. GSE140343 remains sealed; Phase13 development must use old cohorts and simulations only. New primary cohort results cannot guide algorithm tuning, and the algorithm and benchmark must be locked before holdout access. No causal, clinical or therapeutic claims.\n'''
    (out/'Step86_Input_Lock.md').write_text(notes,encoding='utf-8',newline='\n')
    report=dict(status='PASS_PRIMARY_INPUTS_LOCKED',frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),primary_cohort='GSE40419',pairs=77,genes=152,primary_edges=198,secondary_family=200,secondary_eligible=198,untestable_ranks=[21,26],global_cutoff=qc.CUTOFF,secondary_cutoff=EDGE_CUTOFF,aggregation=r['aggregation'],qc_archive_sha256=QC_ZIP,qc_report_sha256=QC_REPORT,local_matrix_path=str(matrix.relative_to(PHASE)),local_matrix_sha256=sha(matrix),discovery_edge_sha256=sha(ep),**links,freeze_report_sha256=sha(fp),script_sha256=sha(Path(__file__)),outcome_firewall_attested=True,primary_secondary_edge_analysis_authorized=True,module_analysis_authorized=False,holdout_access_authorized=False,correlations_computed=False,differential_outcomes_computed=False,holdout_accessed=False,output_hashes={p.name:sha(p) for p in out.iterdir()})
    qc.dump(out/'Step86_Report.json',report)
    pack=out.parent/'Step86_Input_Lock_Review_Package.zip'
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for name in sorted(list(report['output_hashes'])+['Step86_Report.json']):z.write(out/name,name)
    print(json.dumps(report,indent=2));print('UPLOAD:',pack);print('NEXT: Phase12 edge inference; module and holdout locks remain pending')

if __name__=='__main__':main()
