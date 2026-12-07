"""Step91C: descriptive leave-one-matched-pair and fixed 5/95% winsorization sensitivity.
No new hypothesis decisions, patient exclusions, or holdout access.
Requires Step91B, Step91A and Step87 scripts in the same Scripts folder.
"""
from pathlib import Path, PureWindowsPath
from datetime import datetime, timezone
import argparse, json, zipfile
import numpy as np
import Step91B_Covariate_Adjusted_Sensitivity as B
A,E=B.A,B.E
PHASE=Path(__file__).resolve().parent.parent
B_SHA='78a0ebf1b1144b39ea89fe6d34aaa5df2889e92a87d5c95d112256e56bd06df0'

def audit(root=None):
    ar,rr,lock,genes,pairs,eligible,er,old=B.audit(root)
    d=A.unpack((root or PHASE/'Results/Step91')/'Step91B_Adjusted_Sensitivity_Review_Package.zip',B_SHA)
    r,_=A.audit_manifest(d,'Step91B_Report.json')
    A.check(set(d)==set(r['output_hashes'])|{'Step91B_Report.json'},'Unexpected B archive contents')
    A.check(r['status']=='COMPLETE_DESCRIPTIVE_COVARIATE_SENSITIVITY_REVIEW_REQUIRED' and r['primary_results_reproduced'] and not any(r[k] for k in ('decisions_changed','p_values_computed','holdout_accessed','phase13_tuning_authorized')),'Unexpected B state')
    A.check(r['covariate_archive_sha256']==B.A_SHA and r['step87_archive_sha256']==B.E_SHA and r['local_matrix_sha256']==lock['local_matrix_sha256'] and r['local_covariate_sha256']==ar['local_covariate_sha256'],'B lineage mismatch')
    obs=[o for o in old if o['Secondary_Status']!='UNTESTABLE_MAPPING'];A.check(len(obs)==198,'Unexpected eligible count')
    summaries=A.rows(d['Step91B_Model_Summary.csv']);detail=A.rows(d['Step91B_All_Edge_Sensitivities.csv']);A.check(len(summaries)==8 and len(detail)==8*198 and A.csv_bytes(r['models'])==d['Step91B_Model_Summary.csv'],'Model inventory mismatch')
    for i,m in enumerate(r['models']):
        block=detail[198*i:198*(i+1)];al=[]
        for q,o in zip(block,obs):
            A.check(q['Model']==m['Model'] and int(q['Pairs'])==m['Pairs'] and all(q[k]==o[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign')) and q['Original_Secondary_Status']==o['Secondary_Status'],'B edge identity mismatch')
            if q['Status']=='DESCRIPTIVE':
                rn,rt,v=map(float,(q['Normal_R'],q['Tumor_R'],q['Aligned_Delta_R']));A.check(np.isfinite([rn,rt,v]).all() and abs(rn)<=1+1e-12 and abs(rt)<=1+1e-12 and np.isclose(v,(rt-rn)*int(q['Discovery_Sign']),rtol=0,atol=1e-12) and np.isclose(float(q['Delta_R']),rt-rn,rtol=0,atol=1e-12),'B arithmetic mismatch');al.append(v)
                if i==0:A.check(np.isclose(v,float(o['Aligned_Delta_R']),rtol=0,atol=1e-11),'Baseline mismatch')
            else:
                A.check(q['Status']=='UNDEFINED_VARIANCE' and q['Aligned_Delta_R']=='','Invalid undefined record');al.append(np.nan)
        al=np.array(al);ok=np.isfinite(al)
        A.check(int(ok.sum())==m['Testable'] and int((~ok).sum())==m['Undefined'] and int((al>0).sum())==m['Positive'] and int((al<0).sum())==m['Negative'] and int((al==0).sum())==m['Zero'] and sum(o['Secondary_Status']=='CONFIRMED' and v>0 for o,v in zip(obs,al))==m['Confirmed20_Positive'],'B counts mismatch')
        A.check((ok.all() and m['Aligned_Mean'] is not None and np.isclose(al.mean(),m['Aligned_Mean'],rtol=0,atol=1e-12)) or (not ok.all() and m['Aligned_Mean'] is None),'B mean mismatch')
    print('PASS: Step91B 3 output hashes, upstream lineage, 8 models and 1584 edge records; baseline reproduced from archive')
    return lock,genes,pairs,eligible,er,obs

def calculate(x,y,a,b,s):
    rn,ln=E.corr_loo(x,a,b);rt,lt=E.corr_loo(y,a,b)
    base=(rt-rn)*s;loo=(lt-ln)*s
    def wins(v):
        lo,hi=np.quantile(v,[.05,.95],axis=0);return np.clip(v,lo,hi)
    wn,wt=B.corr(wins(x),a,b),B.corr(wins(y),a,b);w=(wt-wn)*s
    return rn,rt,base,loo,wn,wt,w

def smoke():
    rng=np.random.default_rng(9103);x=rng.normal(size=(77,8));y=rng.normal(size=(77,8));a=np.array([0,2,4]);b=np.array([1,3,7]);s=np.array([1,-1,1]);rn,rt,base,loo,wn,wt,w=calculate(x,y,a,b,s)
    for i in range(77):
        direct=(np.corrcoef(np.delete(y,i,0),rowvar=False)[a,b]-np.corrcoef(np.delete(x,i,0),rowvar=False)[a,b])*s
        A.check(np.allclose(loo[i],direct,rtol=0,atol=1e-12),'Direct deletion mismatch')
    def directwins(v):
        l,h=np.quantile(v,[.05,.95],axis=0);return np.corrcoef(np.clip(v,l,h),rowvar=False)[a,b]
    A.check(np.allclose(w,(directwins(y)-directwins(x))*s),'Winsorized correlation mismatch')
    swap=calculate(y,x,a,b,s);A.check(np.allclose(swap[3],-loo) and np.allclose(swap[6],-w),'Sign invariance failed')
    v=np.zeros((77,2));v[0,0]=1;v[:,1]=np.arange(77);A.check(np.isnan(B.corr(v*0,np.array([0]),np.array([1]))[0]),'Undefined variance not handled')
    print('PASS: all direct pair deletions, winsorized correlation, sign and undefined variance tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive-dir',type=Path);args=ap.parse_args();A.check(args.archive_dir is None or args.self_test,'Custom directory only for self-test')
    lock,genes,pairs,eligible,er,obs=audit(args.archive_dir);smoke()
    if args.self_test:return
    out=PHASE/'Results/Step91';pack=out/'Step91C_Influence_Review_Package.zip';A.check(not pack.exists(),'Existing archive; preserve first run')
    mp=(PHASE.parent/'phase 11').joinpath(*PureWindowsPath(lock['local_matrix_path']).parts);x,y=E.load_matrix(mp,lock,genes,pairs)
    a,b=np.array([(int(e['Gene_A_Index0']),int(e['Gene_B_Index0'])) for e in eligible]).T;s=np.array([int(e['Discovery_Sign']) for e in eligible]);confirmed=np.array([o['Secondary_Status']=='CONFIRMED' for o in obs]);A.check(confirmed.sum()==20,'Confirmed family changed')
    rn,rt,base,loo,wn,wt,w=calculate(x,y,a,b,s)
    A.check(np.allclose(rn,[float(o['Normal_R']) for o in obs],rtol=0,atol=1e-11) and np.allclose(rt,[float(o['Tumor_R']) for o in obs],rtol=0,atol=1e-11) and np.isclose(base.mean(),er['global_aligned_mean'],rtol=0,atol=1e-12),'Primary effects mismatch')
    lm=loo.mean(axis=1);lp=(loo>0).sum(axis=1);lc=(loo[:,confirmed]>0).sum(axis=1);change=lm-base.mean();ok=np.isfinite(w)
    deletion=[dict(Omitted_Pair_Index=i+1,Remaining_Pairs=76,Aligned_Mean=float(lm[i]),Change_From_Full=float(change[i]),Positive_Edges=int(lp[i]),Confirmed20_Positive=int(lc[i])) for i in range(77)]
    edges=[]
    for j,e in enumerate(eligible):
        edges.append(dict(Discovery_Rank=e['Discovery_Rank'],Gene_A=e['Gene_A'],Gene_B=e['Gene_B'],Discovery_Sign=e['Discovery_Sign'],Original_Secondary_Status=obs[j]['Secondary_Status'],Full_Aligned_Delta_R=float(base[j]),LOO_Min=float(loo[:,j].min()),LOO_Max=float(loo[:,j].max()),LOO_Positive_Count=int((loo[:,j]>0).sum()),LOO_Direction_Changes=int((np.sign(loo[:,j])!=np.sign(base[j])).sum()),Winsor_Normal_R=float(wn[j]) if np.isfinite(wn[j]) else '',Winsor_Tumor_R=float(wt[j]) if np.isfinite(wt[j]) else '',Winsor_Aligned_Delta_R=float(w[j]) if ok[j] else '',Winsor_Status='DESCRIPTIVE' if ok[j] else 'UNDEFINED_VARIANCE'))
    note='Post-primary descriptive sensitivity: all 77 paired deletions and fixed 5th/95th percentile clipping by gene and condition on all 77 pairs. No patient permanently excluded. Winsorization changes the estimand; full-family mean withheld if any edge undefined. No calibrated cutoffs or p-values for sensitivities. No new edge decisions, holdout access or Phase13 tuning. Pair indices refer to frozen order; no clinical or expression records exported.'
    report=dict(status='COMPLETE_DESCRIPTIVE_INFLUENCE_REVIEW_REQUIRED',pairs=77,edges=198,secondary_family=200,full_aligned_mean=float(base.mean()),leave_one_pair_runs=77,loo_mean_min=float(lm.min()),loo_mean_max=float(lm.max()),loo_max_absolute_mean_change=float(np.abs(change).max()),loo_positive_edges_min=int(lp.min()),loo_positive_edges_max=int(lp.max()),loo_confirmed20_positive_min=int(lc.min()),edges_positive_in_every_loo=int((loo>0).all(axis=0).sum()),winsor_quantiles=[.05,.95],winsor_testable=int(ok.sum()),winsor_undefined=int((~ok).sum()),winsor_aligned_mean=float(w.mean()) if ok.all() else None,winsor_positive=int((w>0).sum()),winsor_confirmed20_positive=int((w[confirmed]>0).sum()),decisions_changed=False,p_values_computed=False,holdout_accessed=False,phase13_tuning_authorized=False,step91b_archive_sha256=B_SHA,step87_archive_sha256=B.E_SHA,local_matrix_sha256=lock['local_matrix_sha256'],script_sha256=E.sha(Path(__file__)),note=note)
    run=out/('Step91C_Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir(parents=True,exist_ok=False)
    payload={'Step91C_Leave_One_Pair.csv':A.csv_bytes(deletion),'Step91C_Edge_Influence.csv':A.csv_bytes(edges),'Step91C_Design.md':('# Step91C descriptive design\n'+note+'\n').encode()};report['output_hashes']={k:A.sha(v) for k,v in payload.items()};payload['Step91C_Report.json']=json.dumps(report,indent=2,allow_nan=False).encode()
    for k,v in payload.items():(run/k).write_bytes(v)
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for k,v in payload.items():z.writestr(k,v)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Step91D alternative correlation and aggregation; no holdout access')
if __name__=='__main__':main()
