"""Step91B: post-primary descriptive sensitivity; no inferential cutoffs or holdout I/O.
Requires the original Step91A and Step87 scripts. Run from phase 12/Scripts.
"""
from pathlib import Path, PureWindowsPath
from datetime import datetime, timezone
import argparse, csv, json, zipfile
import numpy as np
import Step91A_Audit_Clinical_Covariates as A
import Step87_Test_Paired_Differential_Correlation as E
PHASE=Path(__file__).resolve().parent.parent
A_SHA='cbc5a11d1515eca7a8ecb07f6380082f3d9e261c18414cbbff22176dae70783e'
E_SHA='071e45b8c2ffd6ba7edd771456d155730e41059f1cc918c00af523ca1ab88bfa'

def audit(root=None):
    p=PHASE.parent/'phase 11';q=PHASE/'Results'
    loc={'module':q/'Step90','metadata':p/'Results','lock':p/'Results/Step86'}
    paths={k:(root or loc[k])/n for k,(n,h) in A.NAMES.items()}
    rr,cc,cat,rep=A.audit(paths)
    ap=(root or q/'Step91')/'Step91A_Covariate_Review_Package.zip'
    d=A.unpack(ap,A_SHA);r,_=A.audit_manifest(d,'Step91A_Report.json')
    A.check(set(d)==set(r['output_hashes'])|{'Step91A_Report.json'},'Unexpected Step91A members')
    A.check(all(r[k]==v for k,v in rep.items()) and A.sha(A.csv_bytes(rr))==r['local_covariate_sha256'],'Covariate reconstruction mismatch')
    A.check(A.csv_bytes(cc)==d['Covariate_Completeness.csv'] and A.csv_bytes(cat)==d['Covariate_Category_Counts.csv'] and A.DESIGN.encode()==d['Proposed_Sensitivity_Design.md'],'Covariate outputs/design changed')
    original=(root or PHASE.parent/'phase 4/Results/Step44')/'Step44_Top200_Discovery_Differential_Edges.csv'
    lock,ld,genes,pairs,family,eligible=E.audit(paths['lock'],original)
    ep=(root or q/'Step87')/'Step87_Edge_Inference_Review_Package.zip'
    ed=A.unpack(ep,E_SHA);er,_=A.audit_manifest(ed,'Step87_Report.json');old=A.rows(ed['Step87_Frozen_Edge_Results.csv'])
    A.check(set(ed)==set(er['output_hashes'])|{'Step87_Report.json'} and er['input_lock_archive_sha256']==E.LOCK_SHA and er['local_matrix_sha256']==lock['local_matrix_sha256'] and not er['holdout_accessed'] and len(old)==200,'Step87 lineage mismatch')
    for e,o in zip(family,old):
        A.check(all(e[k]==o[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R','Discovery_Sign')),'Edge result identity mismatch')
    A.check(all(all(c[k]==p[k] for k in ('Patient_Label','Normal_GSM','Tumor_GSM')) and int(c['Pair_Index'])==int(p['Pair_Index']) for c,p in zip(rr,pairs)),'Covariate pair order mismatch')
    print('PASS: covariate reconstruction, 3 Step91A output hashes, upstream archives, 200 original edge identities and Step87 lineage')
    return r,rr,lock,genes,pairs,eligible,er,old

def residual(x,D):
    A.check(np.linalg.matrix_rank(D)==D.shape[1] and D.shape[0]>D.shape[1]+2,'Rank-deficient design or insufficient observations')
    return x-D@np.linalg.lstsq(D,x,rcond=None)[0]

def corr(x,a,b):
    z=x-x.mean(axis=0);ss=np.sum(z*z,axis=0);orig=np.sum(x*x,axis=0)
    valid=np.isfinite(ss)&(ss>np.finfo(float).eps*orig*32)&(ss>0)
    ok=valid[a]&valid[b];r=np.full(len(a),np.nan)
    r[ok]=np.sum(z[:,a[ok]]*z[:,b[ok]],axis=0)/np.sqrt(ss[a[ok]]*ss[b[ok]])
    return r

def design(rr,idx,smoking=False):
    age=np.array([rr[i]['Age'] for i in idx],float);A.check(age.std()>0,'Constant age')
    cols=[np.ones(len(idx)),(age-age.mean())/age.std(),np.array([rr[i]['Sex']=='male' for i in idx],float)]
    if smoking:
        A.check(all(rr[i]['Smoking_Binary'] in ('NEVER','REPORTED_SMOKER') for i in idx),'Missing smoking in design')
        cols.append(np.array([rr[i]['Smoking_Binary']=='REPORTED_SMOKER' for i in idx],float))
    return np.column_stack(cols)

def model(x,y,rr,idx,adjust,a,b,s):
    X=x[idx];Y=y[idx];rank=0;condition=None
    if adjust:
        D=design(rr,idx,adjust=='age_sex_smoking');rank=D.shape[1];condition=float(np.linalg.cond(D));X=residual(X,D);Y=residual(Y,D)
        # Reject numerical residuals of constant / perfectly explained variables.
        for raw,res in ((x[idx],X),(y[idx],Y)):
            total=np.sum((raw-raw.mean(axis=0))**2,axis=0);energy=np.sum(res*res,axis=0)
            res[:,energy<=np.finfo(float).eps*32*total]=0
    rn,rt=corr(X,a,b),corr(Y,a,b);delta=rt-rn;aligned=delta*s
    return rn,rt,aligned,rank,condition

def smoke():
    rng=np.random.default_rng(9102);n=77;rr=[dict(Age=40+i%30,Sex=['male','female'][i%2],Smoking_Binary=['NEVER','REPORTED_SMOKER'][i%3==0]) for i in range(n)]
    idx=np.arange(n);D=design(rr,idx,True);x=rng.normal(size=(n,5))+D@rng.normal(size=(4,5));y=rng.normal(size=(n,5));a=np.array([0,1,2]);b=np.array([1,2,3]);s=np.array([1,-1,1]);rn,rt,al,rank,cond=model(x,y,rr,idx,'age_sex_smoking',a,b,s)
    R=residual(x,D);A.check(np.allclose(D.T@R,0,atol=1e-10) and np.allclose(rn,np.corrcoef(R,rowvar=False)[a,b]) and np.allclose(al,(rt-rn)*s),'Residual correlation mismatch')
    swapped=model(y,x,rr,idx,'age_sex_smoking',a,b,s);A.check(np.allclose(swapped[2],-al),'Paired sign mismatch')
    x[:,0]=D@np.arange(4);A.check(np.isnan(model(x,y,rr,idx,'age_sex_smoking',a,b,s)[2][0]),'Undefined residual variance not detected')
    try:residual(y,np.ones((n,2)))
    except RuntimeError:pass
    else:raise RuntimeError('Rank failure not caught')
    print('PASS: direct residual correlation, design orthogonality, paired sign, rank and residual variance smoke tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive-dir',type=Path);args=ap.parse_args();A.check(args.archive_dir is None or args.self_test,'Custom archive directory only for self-test')
    r,rr,lock,genes,pairs,eligible,er,old=audit(args.archive_dir);smoke()
    if args.self_test:return
    out=PHASE/'Results/Step91';pack=out/'Step91B_Adjusted_Sensitivity_Review_Package.zip';A.check(not pack.exists(),'Existing archive; preserve first run')
    cp=PHASE.joinpath(*PureWindowsPath(r['local_covariate_path']).parts);A.check(cp.read_bytes()==A.csv_bytes(rr),'Local covariates changed')
    mp=(PHASE.parent/'phase 11').joinpath(*PureWindowsPath(lock['local_matrix_path']).parts);x,y=E.load_matrix(mp,lock,genes,pairs)
    a,b=np.array([(int(e['Gene_A_Index0']),int(e['Gene_B_Index0'])) for e in eligible]).T;s=np.array([int(e['Discovery_Sign']) for e in eligible]);obs=[o for o in old if o['Secondary_Status']!='UNTESTABLE_MAPPING'];A.check(len(obs)==198,'Unexpected testable family')
    full=np.arange(77);cc=np.array([i for i,c in enumerate(rr) if c['Smoking_Binary']!='MISSING']);stage=np.array([i for i,c in enumerate(rr) if c['Tumor_Stage']!='NA']);st1=np.array([i for i in stage if rr[i]['Tumor_Stage'].startswith('1')]);st234=np.array([i for i in stage if not rr[i]['Tumor_Stage'].startswith('1')]);A.check((len(cc),len(stage),len(st1),len(st234))==(74,75,50,25),'Unexpected subset sizes')
    configs=[('M0_UNADJUSTED',full,None,'M0_UNADJUSTED'),('M1_AGE_SEX',full,'age_sex','M0_UNADJUSTED'),('M2A_COMPLETE_CASE_UNADJUSTED',cc,None,'M0_UNADJUSTED'),('M2B_COMPLETE_CASE_AGE_SEX',cc,'age_sex','M2A_COMPLETE_CASE_UNADJUSTED'),('M2C_COMPLETE_CASE_AGE_SEX_SMOKING',cc,'age_sex_smoking','M2A_COMPLETE_CASE_UNADJUSTED'),('STAGE_KNOWN_UNADJUSTED',stage,None,'M0_UNADJUSTED'),('STAGE_I_UNADJUSTED',st1,None,'STAGE_KNOWN_UNADJUSTED'),('STAGE_II_IV_UNADJUSTED',st234,None,'STAGE_KNOWN_UNADJUSTED')]
    summaries=[];details=[];effects={};baseline=None
    for name,idx,adj,ref in configs:
        rn,rt,al,rank,cond=model(x,y,rr,idx,adj,a,b,s);ok=np.isfinite(al);effects[name]=al
        if baseline is None:
            A.check(ok.all() and np.allclose(rn,[float(o['Normal_R']) for o in obs],rtol=0,atol=1e-11) and np.allclose(rt,[float(o['Tumor_R']) for o in obs],rtol=0,atol=1e-11),'Primary correlations not reproduced');baseline=al.copy();A.check(np.isclose(al.mean(),er['global_aligned_mean'],rtol=0,atol=1e-12),'Primary mean not reproduced')
        reference=effects[ref];both=ok&np.isfinite(reference)
        mean=float(al.mean()) if ok.all() else None
        def pc(v,w):return float(np.corrcoef(v,w)[0,1]) if len(v)>1 and np.std(v)>0 and np.std(w)>0 else None
        summaries.append(dict(Model=name,Pairs=len(idx),Design_Rank=rank,Design_Condition_Number=cond,Fixed_Edges=198,Testable=int(ok.sum()),Undefined=int((~ok).sum()),Aligned_Mean=mean,Positive=int((al>0).sum()),Negative=int((al<0).sum()),Zero=int((al==0).sum()),Agreement_Fraction_All_198=float((al>0).sum()/198),Mean_Difference_From_M0=(mean-float(baseline.mean()) if mean is not None else None),Reference_Model=ref,Mean_Difference_From_Reference=(float((al-reference).mean()) if both.all() else None),Aligned_Effect_Correlation_With_M0=pc(al[ok],baseline[ok]),Direction_Changes_From_M0=int(np.sum(ok&(np.sign(al)!=np.sign(baseline)))),Confirmed20_Positive=int(sum(o['Secondary_Status']=='CONFIRMED' and v>0 for o,v in zip(obs,al)))))
        for e,o,u,v,w in zip(eligible,obs,rn,rt,al):
            details.append(dict(Model=name,Pairs=len(idx),Discovery_Rank=e['Discovery_Rank'],Gene_A=e['Gene_A'],Gene_B=e['Gene_B'],Discovery_Sign=e['Discovery_Sign'],Original_Secondary_Status=o['Secondary_Status'],Normal_R=float(u) if np.isfinite(u) else '',Tumor_R=float(v) if np.isfinite(v) else '',Delta_R=float(v-u) if np.isfinite(w) else '',Aligned_Delta_R=float(w) if np.isfinite(w) else '',Status='DESCRIPTIVE' if np.isfinite(w) else 'UNDEFINED_VARIANCE'))
    note='Descriptive post-primary residual correlations and stage strata. No p-values, no calibrated decision cutoffs applied to sensitivity models. No imputation, no new edge selection; full-family mean withheld if any edge undefined. Stage stratification is not causal adjustment; stage II-IV combines heterogeneous disease stages. Unmeasured purity, cell composition and batch remain limitations. No holdout access or Phase13 tuning.'
    run=out/('Step91B_Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir(parents=True,exist_ok=False)
    payload={'Step91B_Model_Summary.csv':A.csv_bytes(summaries),'Step91B_All_Edge_Sensitivities.csv':A.csv_bytes(details),'Step91B_Design.md':('# Step91B descriptive design\n'+note+'\n').encode()}
    report=dict(status='COMPLETE_DESCRIPTIVE_COVARIATE_SENSITIVITY_REVIEW_REQUIRED',models=summaries,primary_edges=198,secondary_family=200,primary_results_reproduced=True,decisions_changed=False,p_values_computed=False,holdout_accessed=False,phase13_tuning_authorized=False,covariate_archive_sha256=A_SHA,step87_archive_sha256=E_SHA,local_matrix_sha256=lock['local_matrix_sha256'],local_covariate_sha256=r['local_covariate_sha256'],script_sha256=E.sha(Path(__file__)),note=note,output_hashes={k:A.sha(v) for k,v in payload.items()})
    payload['Step91B_Report.json']=json.dumps(report,indent=2,allow_nan=False).encode()
    for k,v in payload.items():(run/k).write_bytes(v)
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for k,v in payload.items():z.writestr(k,v)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Step91C influence sensitivity; preserve holdout and method firewall')
if __name__=='__main__':main()
