"""Step91E: archive-only final robustness audit. No expression or holdout I/O.
Requires Step91D, C, B, A and Step87 scripts. No new inferential decisions.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse, json, zipfile
import numpy as np
import Step91D_Alternative_Correlation_And_Aggregation as D
A,C,B,E=D.A,D.C,D.B,D.E
PHASE=Path(__file__).resolve().parent.parent
D_SHA='fac2dc02bb00cb6f3f977965d2be551f873cb4ae7637f922ec24d246d93bbeba'
N_D='Step91D_Alternative_Review_Package.zip'
KEY=('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign')
MODELS=('MEDIAN_PEARSON','MEDIAN_SPEARMAN','MEAN_PEARSON','MEAN_SPEARMAN')
def check(ok,msg): A.check(ok,msg)
def eq(a,b): return np.allclose(a,b,rtol=0,atol=1e-11,equal_nan=True)
def audit(root=None):
    lock,genes,pairs,eligible,er,obs,cr,samples,features=D.audit(root)
    p=root or PHASE/'Results/Step91'
    data=A.unpack(p/N_D,D_SHA);r,_=A.audit_manifest(data,'Step91D_Report.json')
    check(set(data)==set(r['output_hashes'])|{'Step91D_Report.json'} and len(r['output_hashes'])==3,'Unexpected D archive members')
    check(r['status']=='COMPLETE_DESCRIPTIVE_ALTERNATIVE_SENSITIVITY_REVIEW_REQUIRED' and r['median_matrix_identical'] and r['primary_results_reproduced'] and not any(r[k] for k in ('decisions_changed','p_values_computed','holdout_accessed','phase13_tuning_authorized','expression_values_in_review_archive')),'Unexpected D state')
    check(r['step91c_archive_sha256']==D.C_SHA and r['mapping_archive_sha256']==D.MAP_SHA and r['step87_archive_sha256']==B.E_SHA and r['local_matrix_sha256']==lock['local_matrix_sha256'] and r['source_sha256']==lock['sealed_compressed_sha256'],'D lineage mismatch')
    check((r['pairs'],r['genes'],r['features'],r['edges'],r['secondary_family'])==(77,152,250,198,200),'D dimensions mismatch')
    rows=A.rows(data['Step91D_All_Edge_Sensitivities.csv']);check(len(rows)==792 and tuple(m['Model'] for m in r['models'])==MODELS and A.csv_bytes(r['models'])==data['Step91D_Model_Summary.csv'],'D inventory mismatch')
    base=np.array([float(o['Aligned_Delta_R']) for o in obs]);confirmed=np.array([o['Secondary_Status']=='CONFIRMED' for o in obs]);check(confirmed.sum()==20,'Confirmed count mismatch')
    effects=[]
    for i,m in enumerate(r['models']):
        block=rows[i*198:(i+1)*198];al=[]
        for q,o in zip(block,obs):
            check(q['Model']==m['Model'] and all(q[k]==o[k] for k in KEY) and q['Original_Secondary_Status']==o['Secondary_Status'] and q['Status']=='DESCRIPTIVE','D edge identity/status mismatch')
            rn,rt,d,v=map(float,(q['Normal_R'],q['Tumor_R'],q['Delta_R'],q['Aligned_Delta_R']))
            check(np.isfinite([rn,rt,d,v]).all() and max(abs(rn),abs(rt))<=1+1e-12 and eq(d,rt-rn) and eq(v,d*int(q['Discovery_Sign'])),'D arithmetic mismatch')
            if i==0:check(eq([rn,rt,v],[float(o[k]) for k in ('Normal_R','Tumor_R','Aligned_Delta_R')]),'D baseline mismatch')
            al.append(v)
        al=np.array(al);effects.append(al)
        counts=[int((al>0).sum()),int((al<0).sum()),int((al==0).sum()),int((np.sign(al)!=np.sign(base)).sum()),int((al[confirmed]>0).sum())]
        check(counts==[m[k] for k in ('Positive','Negative','Zero','Direction_Changes_From_Baseline','Confirmed20_Positive')] and (m['Pairs'],m['Fixed_Edges'],m['Testable'],m['Undefined'])==(77,198,198,0),'D count mismatch')
        check(eq([al.mean(),al.mean()-base.mean(),(al>0).mean(),np.corrcoef(al,base)[0,1]],[m[k] for k in ('Aligned_Mean','Mean_Difference_From_Baseline','Agreement_Fraction_All_198','Aligned_Effect_Correlation_With_Baseline')]),'D summary mismatch')
    allpos=(np.array(effects)>0).all(axis=0)
    check((int(allpos.sum()),int(allpos[confirmed].sum()))==(r['positive_in_all_four'],r['confirmed_positive_in_all_four']),'D intersection mismatch')
    bd=A.unpack(p/'Step91B_Adjusted_Sensitivity_Review_Package.zip',C.B_SHA);br,_=A.audit_manifest(bd,'Step91B_Report.json');brows=A.rows(bd['Step91B_All_Edge_Sensitivities.csv'])
    cd=A.unpack(p/'Step91C_Influence_Review_Package.zip',D.C_SHA);crows=A.rows(cd['Step91C_Edge_Influence.csv'])
    out=[];summary=[]
    for j,o in enumerate(obs):
        x={k:o[k] for k in KEY};x['Original_Secondary_Status']=o['Secondary_Status'];x['Primary_Aligned_Delta_R']=float(base[j])
        for i,m in enumerate(br['models']):
            q=brows[i*198+j];check(all(q[k]==o[k] for k in KEY),'B consolidation identity mismatch');x[m['Model']]=float(q['Aligned_Delta_R']) if q['Aligned_Delta_R'] else ''
        c=crows[j];check(all(c[k]==o[k] for k in KEY),'C consolidation identity mismatch');x['LOO_Positive_Count']=int(c['LOO_Positive_Count']);x['LOO_Min']=float(c['LOO_Min']);x['LOO_Max']=float(c['LOO_Max']);x['Winsor_Aligned_Delta_R']=float(c['Winsor_Aligned_Delta_R'])
        for i,name in enumerate(MODELS):x[name]=float(effects[i][j])
        # Main robustness intersection: all non-stage models, all deletions, winsorization, all four estimators.
        fields=[m['Model'] for m in br['models'] if not m['Model'].startswith('STAGE')]+list(MODELS)+['Winsor_Aligned_Delta_R']
        x['Positive_All_Nonstage_Sensitivities']=bool(all(x[f]!='' and x[f]>0 for f in fields) and x['LOO_Positive_Count']==77)
        x['Positive_All_Including_Stage_Subsets']=bool(x['Positive_All_Nonstage_Sensitivities'] and all(x[m['Model']]!='' and x[m['Model']]>0 for m in br['models'] if m['Model'].startswith('STAGE')))
        out.append(x)
    for m in br['models']+r['models']:
        summary.append(dict(Analysis=m['Model'],Pairs=m['Pairs'],Testable=m['Testable'],Undefined=m['Undefined'],Aligned_Mean=m['Aligned_Mean'],Positive=m['Positive'],Confirmed20_Positive=m['Confirmed20_Positive']))
    summary.append(dict(Analysis='WINSOR_05_95',Pairs=77,Testable=cr['winsor_testable'],Undefined=cr['winsor_undefined'],Aligned_Mean=cr['winsor_aligned_mean'],Positive=cr['winsor_positive'],Confirmed20_Positive=cr['winsor_confirmed20_positive']))
    counts={k:sum(x[k] for x in out) for k in ('Positive_All_Nonstage_Sensitivities','Positive_All_Including_Stage_Subsets')}
    ccounts={k:sum(x[k] and x['Original_Secondary_Status']=='CONFIRMED' for x in out) for k in counts}
    report=dict(status='PASS_FINAL_DESCRIPTIVE_ROBUSTNESS_AUDIT',pairs=77,edges=198,secondary_family=200,confirmed_edges=20,sensitivity_output_hashes_verified=12,covariate_models=8,alternative_models=4,leave_one_pair_runs=77,alternative_edge_records_verified=792,positive_in_all_four=int(allpos.sum()),confirmed_positive_in_all_four=int(allpos[confirmed].sum()),intersection_counts=counts,confirmed_intersection_counts=ccounts,loo_mean_range=[cr['loo_mean_min'],cr['loo_mean_max']],winsor_mean=cr['winsor_aligned_mean'],primary_aligned_mean=er['global_aligned_mean'],primary_decision=er['global_decision'],step91a_archive_sha256=B.A_SHA,step91b_archive_sha256=C.B_SHA,step91c_archive_sha256=D.C_SHA,step91d_archive_sha256=D_SHA,step87_archive_sha256=B.E_SHA,local_matrix_sha256=lock['local_matrix_sha256'],script_sha256=E.sha(Path(__file__)),new_expression_accessed=False,decisions_changed=False,holdout_accessed=False,phase13_tuning_authorized=False,note='Archive-only consolidation, not independent recomputation from raw expression. Directional intersections are descriptive; undefined edges fail the intersection, not evidence of opposite direction. No inference from sensitivity models. Residual purity, cellular composition, technical batch and selection bias remain. Holdout stays sealed; no primary-cohort outcomes used to tune Phase13.')
    return out,summary,report

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);args=ap.parse_args();check(args.archive_dir is None or args.audit_only,'Custom archive directory requires audit-only')
    out,summary,r=audit(args.archive_dir);print('PASS: 12 sensitivity output hashes, all 792 alternative edge records, baseline and robustness intersections')
    if not args.audit_only:
        root=PHASE/'Results/Step91';pack=root/'Step91E_Final_Robustness_Review_Package.zip';check(not pack.exists(),'Existing archive; preserve first run');run=root/('Step91E_Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir(parents=True,exist_ok=False)
        payload={'Step91E_Integrated_Edge_Robustness.csv':A.csv_bytes(out),'Step91E_Sensitivity_Summary.csv':A.csv_bytes(summary)};r['output_hashes']={k:A.sha(v) for k,v in payload.items()};payload['Step91E_Report.json']=json.dumps(r,indent=2,allow_nan=False).encode()
        for k,v in payload.items():(run/k).write_bytes(v)
        with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
            for k,v in payload.items():z.writestr(k,v)
        print('UPLOAD:',pack)
    print(json.dumps(r,indent=2,allow_nan=False));print('NEXT: Phase13 method development with old cohorts/simulations only; holdout stays sealed')
if __name__=='__main__':main()
