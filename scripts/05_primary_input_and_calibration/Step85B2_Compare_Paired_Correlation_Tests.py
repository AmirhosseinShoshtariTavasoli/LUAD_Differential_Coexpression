"""Simulation-only candidate screening; never authorize real expression access.
Run beside original Step85B script. No clinical or biological analysis.
"""
from pathlib import Path
import argparse, csv, datetime, hashlib, json, zipfile
import numpy as np
from scipy.stats import norm, t
import Step85B_Calibrate_Paired_Differential_Correlation as old

PHASE=Path(__file__).resolve().parent.parent
ARCHIVE_SHA='8d33519e8f9f491ab0002edc66854866eff9e8eb2503782abaace6b6be4ba208'
OLD_SCRIPT_SHA='a2e678a5bac0d7f4f9edf37aa51af97550fec7120c560cbfbcdab69c2cde5ebf'
TRAIN_SEED=8522026; TEST_SEED=18522026; POWER_SEED=28522026; BOOT_SEED=38522026
NTRAIN=200000; NTEST=200000; NPOWER=10000; BATCH=512
SIZES=old.SIZES; ALPHAS=old.ALPHAS; TOL=old.TOL
METHODS=('ORIGINAL_IF_Z','FISHER_IF_T','FISHER_JACKKNIFE_T','FISHER_GAUSSIAN_Z')
ENVELOPES=('FISHER_IF_T','FISHER_JACKKNIFE_T')
# Extra null stress scenarios not used to fit thresholds. All preserve equal marginal Pearson r.
EXTRA=[('stress_rneg_high',-.8,-.8,.85,'normal',True),('stress_t5_low',.0,.0,.15,'t5',True),('stress_asymmetric_negative',-.5,-.5,.75,'asymmetric',True),('stress_contam_low',.8,.8,.15,'contaminated',True),('stress_asymmetric_reverse',.5,.5,.5,'asymmetric_reverse',True)]
check=old.check; sha=old.sha; dump=old.dump; write=old.write

def audit_archive(p):
    check(sha(Path(old.__file__))==OLD_SCRIPT_SHA,'Original Step85B script differs')
    check(sha(p)==ARCHIVE_SHA,'Calibration ZIP differs from uploaded archive')
    with zipfile.ZipFile(p) as z:
        check(z.testzip() is None,'ZIP CRC failure')
        names=z.namelist(); check(len(names)==len(set(names))==6,'ZIP inventory mismatch')
        rp=z.read('Step85B_Report.json'); r=json.loads(rp)
        check(r['status']=='REVIEW_CALIBRATION_GATE_NOT_PASSED' and r['summary']['gate_counts']=={'PASS':24,'FAIL':86,'INDETERMINATE':16},'Unexpected prior gate')
        check(r['script_sha256']==OLD_SCRIPT_SHA and not r['summary']['expression_parsing_authorized'],'Prior authorization mismatch')
        check(set(names)==set(r['output_hashes'])|{'Step85B_Report.json'},'Manifest inventory mismatch')
        for name,h in r['output_hashes'].items(): check(hashlib.sha256(z.read(name)).hexdigest()==h,'Manifest mismatch '+name)
    return r,hashlib.sha256(rp).hexdigest()

def generate(rng,m,n,s):
    if s[4]!='asymmetric_reverse': return old.generate(rng,m,n,s)
    # Reverse which condition has the contamination; affine invariance preserves null.
    return old.generate(rng,m,n,(*s[:4],'asymmetric',s[5]))[:,:,[2,3,0,1]]

def fisher(x):
    check(np.all(np.abs(x)<1),'Perfect correlation; untestable')
    return np.arctanh(x)

def statistics(x):
    n=x.shape[1]; z=x-x.mean(axis=1,keepdims=True)
    ss=np.sum(z*z,axis=1); check(np.all(ss>0),'Constant column')
    v=z/np.sqrt(ss[:,None,:]/n)
    rn=np.mean(v[:,:,0]*v[:,:,1],axis=1); rt=np.mean(v[:,:,2]*v[:,:,3],axis=1)
    dn=v[:,:,0]*v[:,:,1]-rn[:,None]*(v[:,:,0]**2+v[:,:,1]**2)/2
    dt=v[:,:,2]*v[:,:,3]-rt[:,None]*(v[:,:,2]**2+v[:,:,3]**2)/2
    raw=rt-rn; f=fisher(rt)-fisher(rn)
    se0=np.std(dt-dn,axis=1,ddof=1)/np.sqrt(n)
    se1=np.std(dt/(1-rt[:,None]**2)-dn/(1-rn[:,None]**2),axis=1,ddof=1)/np.sqrt(n)
    # Leave-one-patient-out correlations using centered sufficient statistics.
    vss=ss[:,None,:]-n/(n-1)*z*z
    def loo(a,b):
        cross=np.sum(z[:,:,a]*z[:,:,b],axis=1)[:,None]-n/(n-1)*z[:,:,a]*z[:,:,b]
        return cross/np.sqrt(vss[:,:,a]*vss[:,:,b])
    fj=fisher(loo(2,3))-fisher(loo(0,1))
    sej=np.sqrt((n-1)/n*np.sum((fj-fj.mean(axis=1,keepdims=True))**2,axis=1))
    # Gaussian dependent-correlation delta variance on Fisher scale (not robust to nonnormality).
    R=np.einsum('bni,bnj->bij',v,v)/n
    A=np.zeros_like(R); an=1/(1-rn**2); at=1/(1-rt**2)
    A[:,0,0]=A[:,1,1]=rn*an/2; A[:,2,2]=A[:,3,3]=-rt*at/2
    A[:,0,1]=A[:,1,0]=-an/2; A[:,2,3]=A[:,3,2]=at/2
    AR=A@R; seg=np.sqrt(2*np.einsum('bij,bji->b',AR,AR)/n)
    se=np.column_stack([se0,se1,sej,seg]); check(np.all(np.isfinite(se)&(se>0)),'Invalid SE')
    stats=np.column_stack([raw,f,f,f])/se
    check(np.all(np.isfinite(stats)),'Invalid statistic')
    return stats,f,se1

def draws(rng,n,s,reps):
    return np.concatenate([statistics(generate(rng,min(BATCH,reps-i),n,s))[0] for i in range(0,reps,BATCH)],axis=0)

def native(n,m,a):
    return float(t.isf(a,n-1) if m in ENVELOPES else norm.isf(a))

def train(rng,reps):
    cut={}; rows=[]
    for n in SIZES:
        vals={(m,a):[] for m in ENVELOPES for a in ALPHAS}
        for s in old.NULLS:
            x=draws(rng,n,s,reps)
            for m in ENVELOPES:
                q=x[:,METHODS.index(m)]
                for a in ALPHAS:
                    # Symmetric upper envelope across scenarios and both tails;
                    # target half nominal alpha as conservative screening margin.
                    c=max(float(np.quantile(q,1-a/2,method='higher')),float(np.quantile(-q,1-a/2,method='higher')),native(n,m,a))
                    vals[m,a].append(c)
                    rows.append(dict(N=n,Scenario=s[0],Method=m,Alpha=a,Cutoff=c))
            print('FIT',n,s[0],flush=True)
        for (m,a),v in vals.items(): cut[n,m,a]=max(v)
        for m in ENVELOPES:
            check(all(cut[n,m,ALPHAS[i]]<=cut[n,m,ALPHAS[i+1]] for i in range(len(ALPHAS)-1)),'Nonmonotone cutoffs')
    return cut,rows

def evaluate(rng,n,s,reps,cut,tail,null):
    x=draws(rng,n,s,reps); rows=[]
    for j,m in enumerate(METHODS):
        for mode in ('NATIVE','SIMULATION_ENVELOPE') if m in ENVELOPES else ('NATIVE',):
            for sign in (1,-1) if null else (1 if s[2]>s[1] else -1,):
                for i,a in enumerate(ALPHAS):
                    c=cut[n,m,a] if mode=='SIMULATION_ENVELOPE' else native(n,m,a)
                    k=int(np.sum(sign*x[:,j]>=c)); lo,hi=old.bounds(k,reps,tail if null else .025)
                    gate=('PASS' if hi<=a*TOL[i] else 'FAIL' if lo>a*TOL[i] else 'INDETERMINATE') if null else 'POWER_ONLY'
                    rows.append(dict(N=n,Scenario=s[0],Method=m,Mode=mode,Direction=sign,Alpha=a,Cutoff=c,Replicates=reps,Rejections=k,Rate=k/reps,MC_Lower=lo,MC_Upper=hi,Upper_Tolerance=a*TOL[i] if null else '',Gate=gate))
    return rows

def boot_pilot(rng,reps=250,b=1999):
    rows=[]
    for s in (old.NULLS[1],old.NULLS[4],old.NULLS[6]):
        k={(sg,a):0 for sg in (1,-1) for a in (.05,.01)}; invalid=0
        for _ in range(reps):
            x=generate(rng,1,77,s); _,f,se=statistics(x); f=float(f[0]); se=float(se[0]); idx=rng.integers(0,77,(b,77))
            try:
                _,fb,sb=statistics(x[0][idx]); tb=(fb-f)/sb
            except RuntimeError:
                invalid+=1; continue
            for sg,a in k:
                p=(1+np.sum(sg*tb>=sg*f/se))/(b+1); k[sg,a]+=int(p<=a)
        for (sg,a),v in k.items():
            valid=reps-invalid; lo,hi=old.bounds(v,valid,.025) if valid else (None,None)
            rows.append(dict(Scenario=s[0],N=77,Direction=sg,Alpha=a,Replicates=reps,Valid=valid,Invalid=invalid,Bootstrap_Draws=b,Rejections=v,Rate=v/valid if valid else None,MC_Lower=lo,MC_Upper=hi,Gate='PILOT_ONLY'))
        print('BOOTSTRAP PILOT',s[0],flush=True)
    return rows

def smoke():
    rng=np.random.default_rng(42); x=old.generate(rng,12,49,old.NULLS[1]); a,f,se=statistics(x)
    check(np.allclose(a[:,0],old.estimate(x)[0]/old.estimate(x)[1]),'Original estimator mismatch')
    check(np.allclose(a,-statistics(x[:,:,[2,3,0,1]])[0]),'Sign invariance failed')
    check(np.allclose(a,statistics(x*np.array([1.,2.,3.,4.])+5)[0]),'Affine invariance failed')
    for s in old.NULLS+EXTRA+old.ALTS: draws(rng,40,s,32)
    # Verify vectorized leave-one-out jackknife standard error by direct refits.
    one=x[:1]; n=one.shape[1]; fj=np.array([statistics_no_jack(np.delete(one,i,axis=1))[0] for i in range(n)])
    direct=np.sqrt((n-1)/n*np.sum((fj-fj.mean())**2))
    check(np.allclose(a[0,2],f[0]/direct),'Jackknife mismatch')
    print('PASS: estimator, sign, scale, direct jackknife and scenario checks',flush=True)

def statistics_no_jack(x):
    v=x-x.mean(axis=1,keepdims=True); v/=np.sqrt(np.mean(v*v,axis=1,keepdims=True)); return fisher(np.mean(v[:,:,2]*v[:,:,3],axis=1))-fisher(np.mean(v[:,:,0]*v[:,:,1],axis=1))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--self-test',action='store_true'); ap.add_argument('--archive',type=Path,default=PHASE/'Results/Step85B_Calibration_Package.zip'); args=ap.parse_args()
    smoke(); r,rhash=audit_archive(args.archive); print('PASS: original failed calibration archive and five manifest hashes',flush=True)
    if args.self_test: return
    links=old.verify(); check(all(r[k]==v for k,v in links.items()),'Prior calibration lineage mismatch')
    print('PASS: frozen protocol, cohort roles and sealed primary hash; no decompression',flush=True)
    out=PHASE/'Results/Step85B2'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')); out.mkdir(parents=True,exist_ok=False)
    nulls=old.NULLS+EXTRA; modes=len(METHODS)+len(ENVELOPES); cells=len(SIZES)*len(nulls)*2*len(ALPHAS)*modes; tail=.05/(2*cells)
    design=dict(training_seed=TRAIN_SEED,screening_seed=TEST_SEED,power_seed=POWER_SEED,bootstrap_seed=BOOT_SEED,training_replicates=NTRAIN,screening_replicates=NTEST,power_replicates=NPOWER,sizes=SIZES,fit_nulls=old.NULLS,screen_nulls=nulls,alphas=ALPHAS,tolerances=TOL,screen_cells=cells,MC_tail=tail,limitations=['Screening only; candidate choice and thresholds must be locked before an independent final calibration.','Simulation envelopes apply to specified distributions and sample sizes only, not universal Pearson nulls.','Envelope cutoffs are not general p-values; Holm implementation and joint-family error require separate validation.','Bootstrap pilot is not powered for rare-tail evaluation.','No automatic method selection or authorization.'])
    dump(out/'Step85B2_Design.json',design)
    cut,fit=train(np.random.default_rng(TRAIN_SEED),NTRAIN); write(out/'Step85B2_Training_Cutoffs.csv',fit)
    write(out/'Step85B2_Frozen_Candidate_Cutoffs.csv',[dict(N=n,Method=m,Alpha=a,Cutoff=c) for (n,m,a),c in cut.items()])
    nr=[]; pr=[]; rng=np.random.default_rng(TEST_SEED); rngp=np.random.default_rng(POWER_SEED)
    for n in SIZES:
        for s in nulls:
            nr+=evaluate(rng,n,s,NTEST,cut,tail,True); print('SCREEN',n,s[0],flush=True)
        for s in old.ALTS:
            pr+=evaluate(rngp,n,s,NPOWER,cut,tail,False); print('POWER',n,s[0],flush=True)
    check(len(nr)==cells,'Screen count mismatch'); write(out/'Step85B2_Null_Screen.csv',nr); write(out/'Step85B2_Power.csv',pr)
    summary=[]
    for m in METHODS:
        for mode in ('NATIVE','SIMULATION_ENVELOPE') if m in ENVELOPES else ('NATIVE',):
            a=[v for v in nr if v['Method']==m and v['Mode']==mode]; p=[v for v in pr if v['Method']==m and v['Mode']==mode and v['N']==77 and v['Alpha']==ALPHAS[-1]]
            summary.append(dict(Method=m,Mode=mode,Cells=len(a),PASS=sum(v['Gate']=='PASS' for v in a),FAIL=sum(v['Gate']=='FAIL' for v in a),INDETERMINATE=sum(v['Gate']=='INDETERMINATE' for v in a),Worst_Rate_Over_Alpha=max(v['Rate']/v['Alpha'] for v in a),Mean_N77_Power_At_Holm_First=float(np.mean([v['Rate'] for v in p]))))
    write(out/'Step85B2_Candidate_Summary.csv',summary)
    boot=boot_pilot(np.random.default_rng(BOOT_SEED)); write(out/'Step85B2_Studentized_Bootstrap_Pilot.csv',boot)
    result=dict(status='SCREENING_COMPLETE_REVIEW_REQUIRED',candidate_summary=summary,screen_cells=cells,expression_content_accessed=False,holdout_accessed=False,expression_parsing_authorized=False,previous_report_sha256=rhash,previous_archive_sha256=sha(args.archive),**links,script_sha256=sha(Path(__file__)),output_hashes={p.name:sha(p) for p in out.iterdir()})
    dump(out/'Step85B2_Report.json',result)
    print('\n=== FINAL STEP 85B2 REPORT ==='); print(json.dumps({k:v for k,v in result.items() if k in ('status','candidate_summary','screen_cells','expression_parsing_authorized')},indent=2)); print('Output:',out); print('NEXT: compare error control and power; lock candidate for fresh calibration or amend protocol. NO EXPRESSION ACCESS.')
if __name__=='__main__': main()
