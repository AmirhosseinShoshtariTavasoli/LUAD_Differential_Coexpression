"""Step90E: archive-only audit and consolidation. Keep Step90D and Step90C2 scripts.
No expression or holdout I/O; no new tests. --audit-only --archive-dir PATH supports offline review.
"""
from pathlib import Path
from collections import Counter
import argparse, csv, io, json, zipfile, math, datetime
import Step90D_Analyze_Paired_Module_Connectivity as prev

PHASE = Path(__file__).resolve().parent.parent
NAME = 'Step90D_Connectivity_Review_Package.zip'
ARCHIVE = 'aa7d65ae34454f1c89d85dcdecf9dc9d91c5d16712d6b03c439b01bc0e185c8e'
REPORT = '8836fbd71c78f4cb83a014cce61d2f959d364c54664cb5869122c48c4c10536a'
SCRIPT = '5bae0c371c3ca494438e08d1ca73b2c5700af9974d7f7417d2c790e1e0ed186b'
check,sha,rows,same,KEY = prev.check,prev.sha,prev.rows,prev.same,prev.KEY

def audit(root):
    q,d,genes,pairs,mods,ordered,tests=prev.audit(root)
    check(sha(Path(prev.__file__))==SCRIPT,'Step90D script changed')
    path=root/NAME;check(sha(path)==ARCHIVE,'Step90D archive hash mismatch')
    with zipfile.ZipFile(path) as z:
        names=z.namelist();check(len(names)==len(set(names))==4,'Step90D archive inventory mismatch')
        data={n:z.read(n) for n in names}
    check(sha(data['Step90D_Report.json'])==REPORT,'Step90D report hash mismatch')
    r=json.loads(data['Step90D_Report.json']); lock=json.loads(data['Step90D_Analysis_Lock.json'])
    check(len(r['output_hashes'])==3 and set(r['output_hashes'])==set(data)-{'Step90D_Report.json'} and all(sha(data[n])==h for n,h in r['output_hashes'].items()),'Step90D manifest mismatch')
    check(r['status']=='COMPLETE_DESCRIPTIVE_MODULE_CONNECTIVITY_REVIEW_REQUIRED','Unexpected Step90D state')
    for k,v in dict(local_matrix_sha256=prev.prev.MATRIX,reference_archive_sha256=prev.prev.REF,preservation_archive_sha256=prev.PRES_ARCHIVE,qc_archive_sha256=prev.prev.ARCHIVE,script_sha256=SCRIPT).items():
        check(r[k]==lock[k]==v,'Source lineage mismatch '+k)
    check((r['genes'],r['pairs'],r['modules'],r['memberships'],r['bootstrap_replicates'],r['bootstrap_seed'])==(994,77,34,3304,20000,9012026),'Report configuration mismatch')
    check(lock['modules']==[list(k) for k in ordered] and lock['design_sha256']==sha(data['Step90D_Descriptive_Design.md']) and lock['bootstrap_replicates']==20000 and lock['seed']==9012026 and lock['min_valid_fraction']==.95 and lock['mode']=='DESCRIPTIVE_ONLY','Design lock mismatch')
    check(not lock['holdout_access_authorized'] and not lock['phase13_tuning_authorized'],'Unexpected authorizations')
    for k in ('p_values_computed','significance_decisions_made','inferential_module_change_calibration_performed','prior_preservation_decisions_changed','prior_edge_decisions_changed','holdout_accessed','phase13_tuning_authorized','expression_values_in_review_archive'):
        check(r[k] is False,'Unexpected flag '+k)
    cov={tuple(x[j] for j in KEY):x for x in rows(d['Frozen_Module_Coverage.csv'])}
    rr=rows(data['Step90D_Module_Connectivity.csv']); check(len(rr)==34,'Unexpected connectivity row count')
    seen=set(); result=[]
    for x in rr:
        k=tuple(x[j] for j in KEY); check(k in mods and k not in seen,'Unexpected module identity');seen.add(k)
        n=len(mods[k]);check(int(x['Genes'])==n and int(x['Within_Module_Pairs'])==n*(n-1)//2,'Module size mismatch')
        rn,rt,rd,vn,vt,vd,se,lo,hi=[float(x[j]) for j in ('Discovery_Normal_Mean_R','Discovery_Tumor_Mean_R','Discovery_Delta','Validation_Normal_Mean_R','Validation_Tumor_Mean_R','Validation_Delta','Paired_Jackknife_SE','Descriptive_Percentile_2_5','Descriptive_Percentile_97_5')]
        check(all(math.isfinite(v) for v in (rn,rt,rd,vn,vt,vd,se,lo,hi)) and all(abs(v)<=1+1e-12 for v in (rn,rt,vn,vt)) and -2<=lo<=hi<=2 and se>=0,'Invalid effect/interval')
        check(same(rd,rt-rn) and same(vd,vt-vn),'Differential mean mismatch')
        valid,invalid=int(x['Bootstrap_Valid']),int(x['Bootstrap_Invalid']); check(19000<=valid<=20000 and invalid>=0 and valid+invalid==20000 and same(x['Bootstrap_Valid_Fraction'],valid/20000),'Bootstrap accounting mismatch')
        side='POSITIVE' if lo>0 else ('NEGATIVE' if hi<0 else 'INCLUDES_ZERO')
        check(x['Descriptive_Interval_Position']==side and x['Same_Nonzero_Discovery_Direction']==str(rd*vd>0),'Interval/direction classification mismatch')
        a,b=tests[k+('Signed_Density',)],tests[k+('Pattern_Concordance',)]
        result.append(x|dict(Original_Module_Size=cov[k]['Original_Size'],Coverage=cov[k]['Technical_Eligible_Fraction'],Signed_Density=a['Observed'],Density_Holm_P=a['Holm_Adjusted_P'],Density_Reject=a['Reject'],Pattern_Concordance=b['Observed'],Pattern_Holm_P=b['Holm_Adjusted_P'],Pattern_Reject=b['Reject'],Both_Preservation_Reject=str(a['Reject']==b['Reject']=='True')))
    check(seen==set(mods),'Missing module')
    counts=Counter(x['Descriptive_Interval_Position'] for x in result)
    pos=sum(float(x['Validation_Delta'])>0 for x in result);neg=sum(float(x['Validation_Delta'])<0 for x in result);agree=sum(x['Same_Nonzero_Discovery_Direction']=='True' for x in result)
    check((pos,neg,34-pos-neg,agree)==(r['positive_delta'],r['negative_delta'],r['zero_delta'],r['same_nonzero_discovery_direction'])==(16,18,0,24),'Connectivity summary mismatch')
    check(dict(counts)==r['descriptive_interval_counts']=={'NEGATIVE':7,'INCLUDES_ZERO':15,'POSITIVE':12} and same(min(float(x['Bootstrap_Valid_Fraction']) for x in result),r['min_bootstrap_valid_fraction']),'Bootstrap summary mismatch')
    group=[]
    for method,condition in sorted({k[:2] for k in ordered}):
        g=[x for x in result if (x['Method'],x['Condition'])==(method,condition)]
        group.append(dict(Method=method,Condition=condition,Modules=len(g),Both_Preservation_Reject=sum(x['Both_Preservation_Reject']=='True' for x in g),Same_Discovery_Direction=sum(x['Same_Nonzero_Discovery_Direction']=='True' for x in g),Positive_Intervals=sum(x['Descriptive_Interval_Position']=='POSITIVE' for x in g),Negative_Intervals=sum(x['Descriptive_Interval_Position']=='NEGATIVE' for x in g),Includes_Zero=sum(x['Descriptive_Interval_Position']=='INCLUDES_ZERO' for x in g)))
    report=dict(status='PASS_FINAL_MODULE_ARCHIVE_AUDIT',genes=994,pairs=77,modules=34,memberships=3304,qc_output_hashes_verified=12,pre_qc_hashes_verified=9,preservation_output_hashes_verified=4,connectivity_output_hashes_verified=3,preservation_hypotheses_verified=68,density_reject=30,pattern_reject=32,both_reject=29,either_reject=33,positive_delta=pos,negative_delta=neg,same_discovery_direction=agree,descriptive_interval_counts=dict(counts),module_draws_invalid=sum(int(x['Bootstrap_Invalid']) for x in result),modules_with_invalid_draws=sum(int(x['Bootstrap_Invalid'])>0 for x in result),min_bootstrap_valid_fraction=r['min_bootstrap_valid_fraction'],connectivity_archive_sha256=ARCHIVE,preservation_archive_sha256=prev.PRES_ARCHIVE,qc_archive_sha256=prev.prev.ARCHIVE,local_matrix_sha256=prev.prev.MATRIX,script_sha256=sha(Path(__file__)),new_expression_accessed=False,holdout_accessed=False,phase13_tuning_authorized=False,note='Archive-level verification; does not rerun raw matrices, permutations or bootstrap. Preservation is a competitive gene-label test conditional on exchangeability, not full NetRep. Connectivity changes are descriptive only. No joint error-control claim across hypothesis families.')
    return result,group,report

def table(rr):
    f=io.StringIO(newline='');w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr);return f.getvalue().encode('utf-8')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);a=ap.parse_args(); root=a.archive_dir or PHASE/'Results/Step90'
    result,group,report=audit(root)
    print('PASS: 19 output hashes, 9 pre-QC hashes, all 68 preservation decisions and 34 connectivity records')
    if not a.audit_only:
        check(a.archive_dir is None,'Custom archive directory requires --audit-only')
        pack=root/'Step90E_Final_Module_Review_Package.zip';check(not pack.exists(),'Existing archive: do not overwrite')
        out=root/('Step90E_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
        payload={'Step90E_Integrated_Module_Results.csv':table(result),'Step90E_Group_Summary.csv':table(group)}
        report['output_hashes']={n:sha(b) for n,b in payload.items()};payload['Step90E_Report.json']=json.dumps(report,indent=2,allow_nan=False).encode()
        for n,b in payload.items():(out/n).write_bytes(b)
        with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
            for n,b in payload.items():z.writestr(n,b)
        print('UPLOAD:',pack)
    print(json.dumps(report,indent=2));print('NEXT: Step91 confounding and sensitivity; keep holdout sealed')
if __name__=='__main__':main()
