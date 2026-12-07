"""Step85B: simulation-only calibration. No expression parsing or holdout access.
Gate tolerances are engineering screening criteria, not proof of exact FWER.
"""
from pathlib import Path
import hashlib, json, csv, datetime, argparse, sys
import numpy as np
import scipy
from scipy.stats import norm, beta
PHASE=Path(__file__).resolve().parent.parent
PROTOCOL='68f7ec77864637598d703a308061baddce01578da655877267acd0ea05d53e42'
ROLE='d2c97aa67fcd1abbdc39112809e2ae4a57fb3e133af56097d853e7f339a71a23'
SEALED='5a9282117c1566f231074a1b285bf113793d38d26c38336eb05131e598bedecc'
SEED=8512026; NREP=200000; POWER_REP=10000; BATCH=512; BOOT_REP=250; B=1999
ALPHAS=(.05,.01,.05/200)
# Fixed prior to execution; conservative simultaneous upper confidence bound.
# Marginal inflation tolerance: 20% for .05/.01, 50% at Holm first cutoff.
TOL=(1.2,1.2,1.5)
SIZES=(40,49,77)
# (name, normal correlation, tumor correlation, paired dependence, distribution, shift)
NULLS=[('gauss_r0_low',0.,0.,.2,'normal',False),('gauss_r05_high',.5,.5,.75,'normal',False),('gauss_rneg_shift',-.5,-.5,.5,'normal',True),('gauss_r08_shift',.8,.8,.5,'normal',True),('t5_shift',.5,.5,.5,'t5',True),('contaminated_shift',.5,.5,.5,'contaminated',True),('asymmetric_tails',.5,.5,.5,'asymmetric',True)]
ALTS=[('power_small',.3,.5,.5,'normal',True),('power_medium',.1,.5,.5,'normal',True),('power_large',-.1,.5,.5,'normal',True),('power_t5',.1,.5,.5,'t5',True),('power_negative',.5,.1,.5,'normal',True)]

def check(x,msg):
    if not x: raise RuntimeError(msg)
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def dump(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def verify():
    protocol=PHASE.parent/'phase 10/References/Step83_Statistical_Protocol_v1.md'
    check(hashlib.sha256(protocol.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==PROTOCOL,'Protocol hash mismatch')
    rp=PHASE/'Results/Step84D/Step84D_Report.json'; ap=PHASE/'Results/Step85A/Step85A_Report.json'
    role=read(rp); acq=read(ap)
    check(sha(rp)==ROLE==acq['step84D_report_sha256'],'Role freeze lineage mismatch')
    check(role['status']=='PASS_METADATA_ROLE_FREEZE_CONDITIONAL' and role['primary_pairs']==77 and role['holdout_pairs']==49 and role['prior_non_use_investigator_attested'],'Role lock mismatch')
    for name,h in role['output_hashes'].items():
        check(Path(name).name==name and sha(rp.parent/name)==h,'Frozen output mismatch: '+name)
    check(acq['status']=='PASS_OPAQUE_ACQUISITION_ONLY' and not acq['expression_content_accessed'] and not acq['holdout_downloaded'],'Sealing state mismatch')
    p=PHASE/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz'
    check(p.stat().st_size==10683101==acq['bytes'] and sha(p)==SEALED==acq['sha256'],'Sealed compressed file mismatch')
    return {'protocol_sha256':PROTOCOL,'step84D_report_sha256':ROLE,'step85A_report_sha256':sha(ap),'sealed_compressed_sha256':SEALED}

def generate(rng,m,n,s):
    _,rn,rt,k,dist,shift=s
    # Columns N1,N2,T1,T2. Shared independent latent factors ensure PSD.
    a=rng.standard_normal((m,n,2)); b=k*a+np.sqrt(1-k*k)*rng.standard_normal((m,n,2))
    x=np.stack((a[:,:,0],rn*a[:,:,0]+np.sqrt(1-rn*rn)*a[:,:,1],b[:,:,0],rt*b[:,:,0]+np.sqrt(1-rt*rt)*b[:,:,1]),axis=-1)
    # Positive common scale preserves within-condition population correlation.
    if dist=='t5': x*=np.sqrt(3/rng.chisquare(5,(m,n,1)))
    if dist=='contaminated': x*=np.where(rng.random((m,n,1))<.03,5.,1.)
    if dist=='asymmetric': x[:,:,2:]*=np.where(rng.random((m,n,1))<.03,5.,1.)
    if shift: x=x*np.array([1.,2.,3.,.5])+np.array([0.,-2.,4.,8.])
    return x

def estimate(x,gaussian=False):
    n=x.shape[1]; z=x-x.mean(axis=1,keepdims=True)
    z=z/np.sqrt(np.mean(z*z,axis=1,keepdims=True)); rn=np.mean(z[:,:,0]*z[:,:,1],axis=1); rt=np.mean(z[:,:,2]*z[:,:,3],axis=1)
    d=rt-rn
    inn=z[:,:,0]*z[:,:,1]-rn[:,None]*(z[:,:,0]**2+z[:,:,1]**2)/2
    it=z[:,:,2]*z[:,:,3]-rt[:,None]*(z[:,:,2]**2+z[:,:,3]**2)/2
    se=np.std(it-inn,axis=1,ddof=1)/np.sqrt(n)
    check(np.all(np.isfinite(se)&(se>0)),'Nonfinite or zero standard error')
    if not gaussian: return d,se
    # Gaussian dependent-correlation Wald comparator via Isserlis quadratic-form covariance.
    R=np.einsum('bni,bnj->bij',z,z)/n
    A=np.zeros_like(R);A[:,0,0]=A[:,1,1]=rn/2;A[:,2,2]=A[:,3,3]=-rt/2
    A[:,0,1]=A[:,1,0]=-.5;A[:,2,3]=A[:,3,2]=.5
    AR=A@R; v=2*np.einsum('bij,bji->b',AR,AR)/n
    check(np.all(v>0),'Gaussian comparator variance invalid')
    return d,se,np.sqrt(v)

def bounds(k,n,tail):
    return (0. if k==0 else float(beta.ppf(tail,k,n-k+1)),1. if k==n else float(beta.ppf(1-tail,k+1,n-k)))

def evaluate(rng,s,n,reps,null,tail):
    methods=['PAIRED_IF_WALD','GAUSSIAN_DEPENDENT_WALD'] if s[4]=='normal' else ['PAIRED_IF_WALD']
    dct={m:[] for m in methods}; ds=[]; ses={m:[] for m in methods}
    for start in range(0,reps,BATCH):
        x=generate(rng,min(BATCH,reps-start),n,s); e=estimate(x,len(methods)==2); d=e[0];ds.append(d)
        for m,se in zip(methods,e[1:]): dct[m].append(d/se);ses[m].append(se)
    d=np.concatenate(ds); truth=s[2]-s[1]; rows=[]; summary=[]
    for m in methods:
        t=np.concatenate(dct[m]);se=np.concatenate(ses[m]);cover=int(np.sum(np.abs(d-truth)<=norm.ppf(.975)*se))
        summary.append(dict(Scenario=s[0],N=n,Method=m,True_Delta=truth,Mean_Delta=float(d.mean()),Bias=float(d.mean()-truth),Empirical_SD=float(d.std(ddof=1)),Mean_SE=float(se.mean()),CI95_Coverage=cover/reps,Replicates=reps))
        for direction in ([1,-1] if null else [1 if truth>0 else -1]):
            for i,a in enumerate(ALPHAS):
                k=int(np.sum(direction*t>=norm.isf(a))); lo,hi=bounds(k,reps,tail if null else .025)
                status='POWER_ONLY'
                if null:
                    status='PASS' if hi<=a*TOL[i] else ('FAIL' if lo>a*TOL[i] else 'INDETERMINATE')
                rows.append(dict(Scenario=s[0],N=n,Method=m,Direction=direction,Alpha=a,Replicates=reps,Rejections=k,Rate=k/reps,MC_Lower=lo,MC_Upper=hi,Upper_Tolerance=a*TOL[i] if null else '',Gate=status))
    return rows,summary

def bootstrap_diagnostic(rng,s,n):
    # Centered paired bootstrap at .05 only, not a calibrated fallback or rare-tail gate.
    k=[0,0]
    for _ in range(BOOT_REP):
        x=generate(rng,1,n,s); d=estimate(x)[0][0]
        idx=rng.integers(0,n,(B,n)); db=estimate(x[0][idx])[0]-d
        for i,sign in enumerate((1,-1)):
            p=(1+np.sum(sign*db>=sign*d))/(B+1);k[i]+=int(p<=.05)
    return [dict(Scenario=s[0],N=n,Method='CENTERED_PAIRED_BOOTSTRAP',Direction=sgn,Alpha=.05,Replicates=BOOT_REP,Bootstrap_Draws=B,Rejections=v,Rate=v/BOOT_REP,MC_Lower=bounds(v,BOOT_REP,.025)[0],MC_Upper=bounds(v,BOOT_REP,.025)[1],Gate='DIAGNOSTIC_ONLY') for sgn,v in zip((1,-1),k)]

def write(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

def smoke():
    rng=np.random.default_rng(SEED); x=generate(rng,8,77,NULLS[1]); d,se,g=estimate(x,True)
    rev=x[:,:,[2,3,0,1]];dr,sr=estimate(rev)
    check(np.allclose(d,-dr) and np.allclose(se,sr),'Pair sign reversal failed')
    check(np.allclose(d,estimate(x*np.array([2,4,3,5])+10)[0]),'Positive affine invariance failed')
    for s in NULLS+ALTS:
        rows,summ=evaluate(rng,s,40,64,s in NULLS,.001);check(len(rows)>0 and len(summ)>0,'Smoke simulation failed')
    print('PASS: estimator sign/scale invariance and all synthetic scenario smoke tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true'); a=ap.parse_args();smoke()
    if a.self_test: return
    print('STEP 85B - SIMULATION CALIBRATION BEFORE EXPRESSION ACCESS',flush=True)
    links=verify(); print('PASS: protocol, frozen cohort roles, compressed primary file hash; no decompression',flush=True)
    out=PHASE/'Results/Step85B'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    ntests=len(NULLS)*len(SIZES)*2*len(ALPHAS);tail=.05/(2*ntests)
    design=dict(seed=SEED,null_replicates=NREP,power_replicates=POWER_REP,n=SIZES,null_scenarios=NULLS,alternative_scenarios=ALTS,alphas=ALPHAS,relative_upper_tolerance=TOL,primary_gate_cells=ntests,MC_interval_tail=tail,bootstrap_diagnostic_replicates=BOOT_REP,bootstrap_draws=B,gate_rule='PASS only if every primary null cell simultaneous upper MC bound <= tolerance; no automatic replacement; coverage descriptive',limitations=['Tolerances are prespecified practical screening margins, not proof of exact nominal type I error or Holm FWER.','Finite scenarios do not establish calibration for all distributions; no complete 200-edge joint-null simulation.','Bootstrap is a .05-only diagnostic; no automatic method switch.','No expression content opened; no holdout access.'])
    dump(out/'Step85B_Simulation_Design.json',design)
    rng=np.random.default_rng(SEED); nullrows=[];power=[];summ=[]
    for n in SIZES:
        for s in NULLS:
            rows,ss=evaluate(rng,s,n,NREP,True,tail);nullrows+=rows;summ+=ss
            bad=sum(r['Gate']!='PASS' for r in rows if r['Method']=='PAIRED_IF_WALD');print(f'NULL n={n} {s[0]} nonpass={bad}/6',flush=True)
        for s in ALTS:
            rows,ss=evaluate(rng,s,n,POWER_REP,False,tail);power+=rows;summ+=ss;print(f'POWER n={n} {s[0]}',flush=True)
    boot=[]
    for s in (NULLS[1],NULLS[4],NULLS[6]):
        boot+=bootstrap_diagnostic(rng,s,77);print('BOOTSTRAP DIAGNOSTIC',s[0],flush=True)
    write(out/'Step85B_Null_Calibration.csv',nullrows);write(out/'Step85B_Power.csv',power);write(out/'Step85B_Estimator_Summary.csv',summ);write(out/'Step85B_Bootstrap_Diagnostic.csv',boot)
    primary=[r for r in nullrows if r['Method']=='PAIRED_IF_WALD'];check(len(primary)==ntests,'Primary gate count mismatch')
    counts={s:sum(r['Gate']==s for r in primary) for s in ('PASS','FAIL','INDETERMINATE')};status='PASS_SIMULATION_SCREEN_ONLY' if counts['PASS']==ntests else 'REVIEW_CALIBRATION_GATE_NOT_PASSED'
    report=dict(status=status,summary=dict(primary_null_cells=ntests,gate_counts=counts,null_scenario_size_combinations=len(NULLS)*len(SIZES),null_replicates_per_combination=NREP,alternative_scenario_size_combinations=len(ALTS)*len(SIZES),bootstrap_diagnostic_rows=len(boot),expression_content_accessed=False,holdout_accessed=False,expression_parsing_authorized=False),**links,script_sha256=sha(Path(__file__)),environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),output_hashes={p.name:sha(p) for p in out.iterdir()})
    dump(out/'Step85B_Report.json',report);print('\n=== FINAL STEP 85B REPORT ===');print(json.dumps(report['summary'],indent=2));print('Status:',status);print('Output:',out);print('NEXT: review calibration and lock test before expression parsing; no automatic authorization')
if __name__=='__main__': main()
