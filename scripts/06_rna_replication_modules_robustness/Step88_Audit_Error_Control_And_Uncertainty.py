"""Step88: reproduce frozen inference and report descriptive paired bootstrap uncertainty.
No changes to Step87 decisions, no p-values, no holdout or module analysis.
"""
from pathlib import Path, PureWindowsPath
import argparse, datetime, json, zipfile
from collections import Counter
import numpy as np
import Step87_Test_Paired_Differential_Correlation as s

PHASE=Path(__file__).resolve().parent.parent
RESULT_SHA='071e45b8c2ffd6ba7edd771456d155730e41059f1cc918c00af523ca1ab88bfa'
REPORT_SHA='aa4322415e7e8f49dd30873437487bfd2e35086efc4f4bc3905b75d15e8753c1'
B3_SHA='5e81d74fcb0ac1e5b14186e3edc221cd7ebcfe9e2cd52d9f7a20c253b9e0115d'
C4_SHA='1e36a80bcb71fc94e199c117bfd06ef6afb30f26a0ac3658e294285da3fbac4a'
B=20000
SEED=8802026
req=s.require

def same(a,b):return np.allclose(a,b,rtol=1e-10,atol=1e-12)

def archive(p,expected,report):
    req(s.sha(p)==expected,'Archive hash mismatch: '+str(p))
    with zipfile.ZipFile(p) as z:
        req(z.testzip() is None and len(z.namelist())==len(set(z.namelist())),'ZIP integrity failure')
        d={k:z.read(k) for k in z.namelist()}
    r=json.loads(d[report]);req(set(d)==set(r['output_hashes'])|{report},'Manifest inventory mismatch')
    req(all(s.digest(d[k])==v for k,v in r['output_hashes'].items()),'Output hash mismatch')
    return r,d

def audit(p87,lock,original,b3,c4):
    lr,ld,genes,pairs,family,eligible=s.audit(lock,original)
    r,d=archive(p87,RESULT_SHA,'Step87_Report.json')
    req(s.digest(d['Step87_Report.json'])==REPORT_SHA,'Step87 report mismatch')
    req(r['script_sha256']==s.sha(Path(s.__file__)),'Step87 script changed')
    req(r['input_lock_archive_sha256']==s.sha(lock) and r['input_lock_report_sha256']==s.REPORT_SHA and r['local_matrix_sha256']==lr['local_matrix_sha256'],'Step87 lineage mismatch')
    req(r['status']=='COMPLETE_FROZEN_EDGE_INFERENCE_REVIEW_REQUIRED' and r['global_cutoff']==s.GLOBAL and r['secondary_cutoff']==s.SECONDARY,'Frozen state changed')
    req(not any(r[k] for k in ('holdout_accessed','module_analysis_performed','p_values_computed','phase13_tuning_with_primary_results_authorized')),'Unexpected analysis state')
    result=s.rows(d['Step87_Frozen_Edge_Results.csv']);req(len(result)==200,'Wrong result family')
    nums=('Normal_R','Tumor_R','Delta_R','Aligned_Delta_R','Fisher_Difference','Fisher_Jackknife_SE','Directional_T')
    good=[]
    for q,e in zip(result,family):
        req(all(q[k]==e[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R','Discovery_Sign')) and int(q['N_Pairs'])==77,'Frozen edge mismatch')
        if e['Primary_Eligible']=='0':
            req(q['Secondary_Status']=='UNTESTABLE_MAPPING' and all(q[k]=='' for k in nums),'Mapping exclusion changed');continue
        n,t,delta,aligned,f,se,T=map(float,(q[k] for k in nums));sign=int(q['Discovery_Sign'])
        req(np.isfinite([n,t,delta,aligned,f,se,T]).all() and abs(n)<1 and abs(t)<1 and se>0,'Invalid statistic')
        req(same([delta,aligned,f,T],[t-n,sign*(t-n),np.arctanh(t)-np.arctanh(n),sign*f/se]),'Edge arithmetic mismatch')
        req(q['Secondary_Status']==('CONFIRMED' if T>=s.SECONDARY else 'NOT_CONFIRMED'),'Decision mismatch');good.append(q)
    counts=Counter(q['Secondary_Status'] for q in result)
    req(counts=={'CONFIRMED':20,'NOT_CONFIRMED':178,'UNTESTABLE_MAPPING':2},'Unexpected decision counts')
    al=np.array([float(q['Aligned_Delta_R']) for q in good]);req(same(al.mean(),r['global_aligned_mean']) and same(r['global_T'],r['global_aligned_mean']/r['global_paired_jackknife_SE']),'Global arithmetic mismatch')
    req(r['global_decision']==('REJECT_H0' if r['global_T']>=s.GLOBAL else 'DO_NOT_REJECT_H0') and (sum(al>0),sum(al==0),sum(al<0))==(179,0,19),'Global decision or direction counts mismatch')
    br,bd=archive(b3,B3_SHA,'Step85B3_Report.json');cr,cd=archive(c4,C4_SHA,'Step85C4_Report.json')
    design=json.loads(bd['Step85B3_Frozen_Design.json']);req([q['Cutoff'] for q in design['cutoffs'] if q['N']==77 and q['Alpha']==.00025]==[s.SECONDARY],'Secondary cutoff mismatch')
    marginal=[q for q in s.rows(bd['Step85B3_Null_Recalibration.csv']) if int(q['N'])==77 and float(q['Alpha'])==.00025]
    famrows=[q for q in s.rows(bd['Step85B3_Family_Error.csv']) if int(q['N'])==77]
    glob=s.rows(cd['Independent_Null.csv']);req(cr['cutoff']==s.GLOBAL and cd['Reduced_Frozen_Edges.csv']==ld['Reduced_Frozen_Edges.csv'],'Global cutoff or graph mismatch')
    req(len(marginal)==32 and all(q['Nominal_Gate']=='PASS' and float(q['MC_Upper'])<=.00025 for q in marginal),'Marginal calibration mismatch')
    req(len(famrows)==3 and all(q['Gate']=='PASS' and float(q['MC_Upper'])<=.05 for q in famrows),'Family calibration mismatch')
    req(len(glob)==14 and all(q['Gate']=='PASS' and float(q['MC_Upper'])<=.05 for q in glob),'Global calibration mismatch')
    for rr,k,rate in [(marginal,'Rejections','Rate'),(famrows,'Families_With_False_Rejection','FWER'),(glob,'Rejections','Rate')]:
        req(all(same(int(q[k])/int(q['Replicates']),float(q[rate])) for q in rr),'Calibration rate mismatch')
    cal=dict(global_null_cells=len(glob),global_max_rate=max(float(q['Rate']) for q in glob),global_max_MC_upper=max(float(q['MC_Upper']) for q in glob),secondary_n77_marginal_cells=len(marginal),secondary_max_rate=max(float(q['Rate']) for q in marginal),secondary_max_MC_upper=max(float(q['MC_Upper']) for q in marginal),secondary_n77_family_cells=len(famrows),secondary_max_simulated_FWER=max(float(q['FWER']) for q in famrows),secondary_max_FWER_MC_upper=max(float(q['MC_Upper']) for q in famrows),secondary_mean_simulated_power=br['mean_N77_power_at_fixed_cutoff'])
    print('PASS: Step87, Step86, B3 and C4 archives; 200 decisions and calibration records verified')
    return r,lr,genes,pairs,family,eligible,result,good,cal

def weighted_corr(x,w,a,b):
    # Each row of w contains counts from resampling complete patient pairs.
    x=x-x.mean(axis=0);m=w@x;v=w@(x*x)-m*m
    c=w@(x[:,a]*x[:,b])-m[:,a]*m[:,b]
    denom=v[:,a]*v[:,b]
    with np.errstate(divide='ignore',invalid='ignore'):
        r=c/np.sqrt(denom)
    valid=(v[:,a]>0)&(v[:,b]>0)&np.isfinite(r)&(np.abs(r)<=1+1e-10)
    return np.where(valid,np.clip(r,-1,1),np.nan)

def bootstrap(x,y,a,b,sign,reps,seed):
    rng=np.random.default_rng(seed);n=len(x);out=[]
    for start in range(0,reps,256):
        w=rng.multinomial(n,np.full(n,1/n),size=min(256,reps-start))/n
        out.append((weighted_corr(y,w,a,b)-weighted_corr(x,w,a,b))*sign)
    return np.concatenate(out,axis=0)

def interval(v):
    good=v[np.isfinite(v)];req(len(good)>0,'No finite bootstrap draws')
    # Explicitly flag substantial invalid draws; do not silently claim reliable intervals.
    if len(good)<.99*len(v):return len(good),'',''
    lo,hi=np.quantile(good,[.025,.975]);return len(good),float(lo),float(hi)

def smoke():
    rng=np.random.default_rng(88);x=rng.normal(size=(77,8));y=.4*x+rng.normal(size=x.shape);a=np.array([0,2,1]);b=np.array([1,3,7]);sg=np.array([1,-1,1]);ix=rng.integers(0,77,77);w=np.bincount(ix,minlength=77)[None,:]/77
    d=(np.corrcoef(y[ix],rowvar=False)[a,b]-np.corrcoef(x[ix],rowvar=False)[a,b])*sg
    req(same((weighted_corr(y,w,a,b)-weighted_corr(x,w,a,b))*sg,d[None,:]),'Weighted bootstrap mismatch')
    v=bootstrap(x,y,a,b,sg,300,SEED)
    req(v.shape==(300,3) and np.isfinite(v).all() and same(v,bootstrap(x,y,a,b,sg,300,SEED)),'Bootstrap smoke failure')
    req(same(v,-bootstrap(y,x,a,b,sg,300,SEED)),'Paired sign failure')
    print('PASS: direct resampling, deterministic seed and paired sign tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test-dir',type=Path);args=ap.parse_args();p=args.self_test_dir
    prev=PHASE.parent/'phase 11';p87=PHASE/'Results/Step87/Step87_Edge_Inference_Review_Package.zip';lock=prev/'Results/Step86/Step86_Input_Lock_Review_Package.zip';original=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv';b3=prev/'Results/Step85B3_Calibration_Package.zip';c4=prev/'Results/Step85C4/Step85C4_Reduced_Graph_Review_Package.zip'
    if p:
        p87=p/p87.name;lock=p/lock.name;original=p/original.name;b3=p/b3.name;c4=p/c4.name
    r,lr,genes,pairs,family,eligible,result,good,cal=audit(p87,lock,original,b3,c4);smoke()
    if p: print(json.dumps(cal,indent=2));return
    out=PHASE/'Results/Step88';out.mkdir(parents=True,exist_ok=True);pack=out/'Step88_Uncertainty_Review_Package.zip';req(not pack.exists(),'Existing Step88 package; preserve first run')
    matrix=prev.joinpath(*PureWindowsPath(lr['local_matrix_path']).parts);x,y=s.load_matrix(matrix,lr,genes,pairs)
    a,b=np.array([(int(e['Gene_A_Index0']),int(e['Gene_B_Index0'])) for e in eligible]).T;sg=np.array([int(e['Discovery_Sign']) for e in eligible]);effect,se,T,rn,rt,aligned,f,fs,t,valid=s.infer(x,y,a,b,sg)
    req(valid.all() and same([effect,se,T],[r['global_aligned_mean'],r['global_paired_jackknife_SE'],r['global_T']]),'Reproduction of global statistics failed')
    for k,v in [('Normal_R',rn),('Tumor_R',rt),('Delta_R',rt-rn),('Aligned_Delta_R',aligned),('Fisher_Difference',f),('Fisher_Jackknife_SE',fs),('Directional_T',t)]:req(same(v,[float(q[k]) for q in good]),'Reproduction failure: '+k)
    print('PASS: exact frozen matrix hash and reproduction of all global and edge statistics')
    draws=bootstrap(x,y,a,b,sg,B,SEED);g=np.mean(draws,axis=1);ng,gl,gu=interval(g)
    req(ng>=.99*B,'Global bootstrap validity below 99%; review required')
    rr=[];j=0
    for q in result:
        o=dict(q);o.update(Bootstrap_Valid=0,Aligned_Delta_R_Descriptive_L95='',Aligned_Delta_R_Descriptive_U95='',Delta_R_Descriptive_L95='',Delta_R_Descriptive_U95='',Interval_Status='UNTESTABLE_MAPPING')
        if q['Secondary_Status']!='UNTESTABLE_MAPPING':
            n,lo,hi=interval(draws[:,j]);o.update(Bootstrap_Valid=n,Aligned_Delta_R_Descriptive_L95=lo,Aligned_Delta_R_Descriptive_U95=hi,Interval_Status='DESCRIPTIVE_ONLY' if lo!='' else 'INSUFFICIENT_VALID_DRAWS')
            if lo!='':o.update(Delta_R_Descriptive_L95=lo if sg[j]>0 else -hi,Delta_R_Descriptive_U95=hi if sg[j]>0 else -lo)
            j+=1
        rr.append(o)
    run=out/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir()
    s.write(run/'Step88_All_Edge_Uncertainty.csv',rr);s.write(run/'Step88_Confirmed_Edges.csv',sorted([q for q in rr if q['Secondary_Status']=='CONFIRMED'],key=lambda q:-float(q['Directional_T'])))
    report=dict(status='COMPLETE_UNCERTAINTY_REVIEW_REQUIRED',pairs=77,primary_edges=198,secondary_family=200,global_aligned_mean=effect,global_jackknife_SE=se,global_T=T,global_cutoff=s.GLOBAL,global_decision=r['global_decision'],secondary_cutoff=s.SECONDARY,secondary_confirmed=20,secondary_not_confirmed=178,secondary_untestable=2,bootstrap_replicates=B,bootstrap_seed=SEED,global_bootstrap_valid=ng,global_descriptive_percentile_95=[gl,gu],edge_descriptive_intervals=sum(q['Interval_Status']=='DESCRIPTIVE_ONLY' for q in rr),edge_invalid_interval_count=sum(q['Interval_Status']=='INSUFFICIENT_VALID_DRAWS' for q in rr),calibration=cal,interval_note='Paired patient percentile bootstrap, descriptive only; no validated 95% coverage claim, no simultaneous coverage or selection-adjusted inference. All fixed decisions unchanged.',multiplicity_note='Secondary fixed Bonferroni-style simulation envelope at .05/200; no exact p-values, no unconditional FWER guarantee, no joint primary-secondary experiment-wise control claim.',p_values_computed=False,decisions_changed=False,holdout_accessed=False,module_analysis_performed=False,phase13_tuning_authorized=False,step87_archive_sha256=s.sha(p87),local_matrix_sha256=s.sha(matrix),script_sha256=s.sha(Path(__file__)))
    report['output_hashes']={q.name:s.sha(q) for q in run.iterdir()};(run/'Step88_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for q in sorted(run.iterdir()):z.write(q,q.name)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Step89 cross-cohort replication; preserve holdout and method firewall')

if __name__=='__main__':main()
