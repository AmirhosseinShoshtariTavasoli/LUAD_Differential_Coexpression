"""Independent simulation-only validation of the frozen Step85B2 jackknife envelope.
Candidate fixed Bonferroni threshold, NOT Holm p-values; no real expression access.
"""
from pathlib import Path
import argparse, csv, io, json, hashlib, zipfile, datetime, sys
import numpy as np
import scipy
import Step85B2_Compare_Paired_Correlation_Tests as prior
old=prior.old; check=old.check; sha=old.sha; dump=old.dump; write=old.write
PHASE=Path(__file__).resolve().parent.parent
ZIP_SHA='eb68e12f8e6b27eaae2d449bdb27358d52da3dd629db2508effe0bee2d269869'
SCRIPT_SHA='221f8e763cc494ebbc11e1f9d185e3bd45da2c11ada391a6da4b05934e70a493'
METHOD='FISHER_JACKKNIFE_T'; MODE='SIMULATION_ENVELOPE'
SIZES=old.SIZES; ALPHAS=old.ALPHAS; PRIMARY=.05/200
NNULL=300000; NPOWER=20000; NFAMILY=5000; BATCH=512
SEED=8532026; PSEED=18532026; FSEED=28532026
# New distributions: all have equal within-condition population Pearson correlations.
NEW=[('new_independent_radial',.4,.4,.4,'independent_radial',True),
     ('new_rare_radial_outliers',-.35,-.35,.65,'rare_radial',True),
     ('new_skewed_latents',.25,.25,.6,'skewed_latents',True),
     ('new_negative_high_dependence',-.65,-.65,.95,'normal',True)]
NULLS=old.NULLS+prior.EXTRA+NEW
FAMILIES=('block_gaussian_null','block_asymmetric_null','block_gaussian_mixed')

def archive(p):
    check(sha(Path(prior.__file__))==SCRIPT_SHA,'Step85B2 script differs')
    check(sha(Path(old.__file__))==prior.OLD_SCRIPT_SHA,'Step85B script differs')
    check(sha(p)==ZIP_SHA,'Step85B2 ZIP differs from reviewed upload')
    with zipfile.ZipFile(p) as z:
        check(z.testzip() is None,'ZIP CRC failure'); names=z.namelist()
        rb=z.read('Step85B2_Report.json'); r=json.loads(rb)
        check(len(names)==len(set(names))==8 and set(names)==set(r['output_hashes'])|{'Step85B2_Report.json'},'Archive inventory mismatch')
        for name,h in r['output_hashes'].items(): check(hashlib.sha256(z.read(name)).hexdigest()==h,'Hash mismatch '+name)
        check(r['status']=='SCREENING_COMPLETE_REVIEW_REQUIRED' and r['script_sha256']==SCRIPT_SHA and not r['expression_parsing_authorized'],'Prior status mismatch')
        def rows(n):return list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig'))))
        screen=[v for v in rows('Step85B2_Null_Screen.csv') if v['Method']==METHOD and v['Mode']==MODE]
        check(len(screen)==216 and all(v['Gate']=='PASS' for v in screen),'Candidate screen mismatch')
        power=[v for v in rows('Step85B2_Power.csv') if v['Method']==METHOD and v['Mode']==MODE and int(v['N'])==77 and float(v['Alpha'])==PRIMARY]
        check(len(power)==5 and np.isclose(np.mean([float(v['Rate']) for v in power]),.1054),'Candidate power mismatch')
        cut={(int(v['N']),float(v['Alpha'])):float(v['Cutoff']) for v in rows('Step85B2_Frozen_Candidate_Cutoffs.csv') if v['Method']==METHOD}
        check(set(cut)=={(n,a) for n in SIZES for a in ALPHAS},'Cutoff inventory mismatch')
        for v in screen:check(float(v['Cutoff'])==cut[int(v['N']),float(v['Alpha'])],'Screen cutoff mismatch')
    return r,hashlib.sha256(rb).hexdigest(),cut

def generate(rng,m,n,s):
    _,rn,rt,k,dist,shift=s
    if dist not in ('independent_radial','rare_radial','skewed_latents'):return prior.generate(rng,m,n,s)
    if dist=='skewed_latents':
        a=rng.exponential(1,(m,n,2))-1; b=k*a+np.sqrt(1-k*k)*(rng.exponential(1,(m,n,2))-1)
        x=np.stack((a[:,:,0],rn*a[:,:,0]+np.sqrt(1-rn*rn)*a[:,:,1],b[:,:,0],rt*b[:,:,0]+np.sqrt(1-rt*rt)*b[:,:,1]),axis=-1)
    else:
        x=old.generate(rng,m,n,(*s[:4],'normal',False))
        if dist=='independent_radial':
            x[:,:,:2]*=np.sqrt(4/rng.chisquare(6,(m,n,1)));x[:,:,2:]*=np.sqrt(6/rng.chisquare(8,(m,n,1)))
        else:x[:,:,2:]*=np.where(rng.random((m,n,1))<.01,8.,1.)
    if shift:x=x*np.array([1.,2.,3.,.5])+np.array([0.,-2.,4.,8.])
    return x

def stat(x):
    # Same estimator as prior.statistics[:,2]; keep patient axis intact.
    n=x.shape[1]; z=x-x.mean(axis=1,keepdims=True); ss=np.sum(z*z,axis=1)
    vss=ss[:,None,:]-n/(n-1)*z*z
    def cor(a,b):
        c=np.sum(z[:,:,a]*z[:,:,b],axis=1);r=c/np.sqrt(ss[:,a]*ss[:,b]);loo=(c[:,None]-n/(n-1)*z[:,:,a]*z[:,:,b])/np.sqrt(vss[:,:,a]*vss[:,:,b]);return r,loo
    rn,ln=cor(0,1);rt,lt=cor(2,3)
    with np.errstate(divide='ignore',invalid='ignore'):
        f=np.arctanh(rt)-np.arctanh(rn);fj=np.arctanh(lt)-np.arctanh(ln)
        se=np.sqrt((n-1)/n*np.sum((fj-fj.mean(axis=1,keepdims=True))**2,axis=1));t=f/se
    check(np.all(np.isfinite(t)&(se>0)),'Invalid simulated statistic')
    return t

def draw(rng,n,s,reps):
    return np.concatenate([stat(generate(rng,min(BATCH,reps-i),n,s)) for i in range(0,reps,BATCH)])

def marginal(rng,n,s,reps,cut,tail,null=True):
    x=draw(rng,n,s,reps);out=[]
    for sign in ((1,-1) if null else (1 if s[2]>s[1] else -1,)):
        for a,tol in zip(ALPHAS,old.TOL):
            c=cut[n,a];k=int(np.sum(sign*x>=c));lo,hi=old.bounds(k,reps,tail if null else .025)
            status=lambda lim:'PASS' if hi<=lim else 'FAIL' if lo>lim else 'INDETERMINATE'
            out.append(dict(N=n,Scenario=s[0],Direction=sign,Alpha=a,Cutoff=c,Replicates=reps,Rejections=k,Rate=k/reps,MC_Lower=lo,MC_Upper=hi,Original_Tolerance_Gate=status(a*tol) if null else 'POWER_ONLY',Nominal_Gate=status(a) if null else 'POWER_ONLY'))
    return out

# 20 independent Gaussian blocks, each with 5 genes and 10 overlapping edges.
# Within each patient, the normal/tumor latent factors are paired. Common radial
# contamination across blocks creates extra edge dependence without changing null r.
I,J=np.triu_indices(5,1)
def family_draw(rng,m,n,scenario,cut):
    # shape replicates, patient, block, gene
    u=rng.normal(size=(m,n,20,1)); e=rng.normal(size=(m,n,20,5))
    v=.5*u+np.sqrt(.75)*rng.normal(size=u.shape); f=.5*e+np.sqrt(.75)*rng.normal(size=e.shape)
    rn=.3; rt=np.full((1,1,20,1),.3)
    mixed=scenario=='block_gaussian_mixed'
    if mixed:rt[:,:,:5,:]=.65
    a=np.sqrt(rn)*u+np.sqrt(1-rn)*e; b=np.sqrt(rt)*v+np.sqrt(1-rt)*f
    if scenario=='block_asymmetric_null':b*=np.where(rng.random((m,n,1,1))<.03,5.,1.)
    # Convert to (replicate * edge, patient, N1,N2,T1,T2).
    x=np.stack((a[:,:,:,I],a[:,:,:,J],b[:,:,:,I],b[:,:,:,J]),axis=-1).transpose(0,2,3,1,4).reshape(-1,n,4)
    t=stat(x).reshape(m,200)
    directions=np.where(np.arange(200)%2==0,1,-1)
    if mixed:directions[:50]=1
    hit=t*directions>=cut
    nullhit=hit[:,50:] if mixed else hit
    return np.any(nullhit,axis=1),hit[:,:50].sum(axis=1) if mixed else np.zeros(m,dtype=int)

def family(rng,n,s,cut,reps,tail):
    k=0;tp=0
    for i in range(0,reps,8):
        hit,t=family_draw(rng,min(8,reps-i),n,s,cut[n,PRIMARY]);k+=int(hit.sum());tp+=int(t.sum())
    lo,hi=old.bounds(k,reps,tail)
    return dict(N=n,Scenario=s,Family_Size=200,True_Null_Edges=150 if s.endswith('mixed') else 200,Replicates=reps,Families_With_False_Rejection=k,FWER=k/reps,MC_Lower=lo,MC_Upper=hi,Gate='PASS' if hi<=.05 else 'FAIL' if lo>.05 else 'INDETERMINATE',Mean_True_Edge_Power=tp/(reps*50) if s.endswith('mixed') else '')

def smoke(cut):
    rng=np.random.default_rng(42)
    for s in NULLS+old.ALTS:
        x=generate(rng,24,49,s);check(np.allclose(stat(x),prior.statistics(x)[0][:,2],atol=1e-10,rtol=1e-10),'Jackknife mismatch '+s[0]);check(np.allclose(stat(x),-stat(x[:,:,[2,3,0,1]]),atol=1e-10),'Sign mismatch')
    for s in FAMILIES:family(rng,40,s,cut,11,.025)
    # Small-scale end-to-end simulation paths, not evidence of calibration.
    check(len(marginal(rng,40,NULLS[0],64,cut,.025))==6,'Marginal smoke failed')
    check(len(marginal(rng,40,old.ALTS[0],64,cut,.025,False))==3,'Power smoke failed')
    print('PASS: estimator equivalence, fresh scenarios and family simulation smoke tests',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--archive',type=Path,default=PHASE/'Results/Step85B2_Calibration_Package.zip');ap.add_argument('--self-test',action='store_true');args=ap.parse_args()
    r,rh,cut=archive(args.archive);print('PASS: Step85B2 archive and seven output hashes; frozen cutoffs unchanged',flush=True);smoke(cut)
    if args.self_test:return
    links=old.verify();check(all(r[k]==v for k,v in links.items()),'Sealed lineage mismatch');print('PASS: frozen protocol, cohort roles and sealed primary hash; no decompression',flush=True)
    out=PHASE/'Results/Step85B3'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    cells=len(SIZES)*len(NULLS)*2*len(ALPHAS);fcells=len(SIZES)*len(FAMILIES);tail=.05/(2*(cells+fcells))
    design=dict(candidate=METHOD,mode=MODE,proposed_rule='Fixed one-sided cutoff at .05/200 (Bonferroni candidate); no Holm p-values, no interpolation',null_seed=SEED,power_seed=PSEED,family_seed=FSEED,null_replicates=NNULL,power_replicates=NPOWER,family_replicates=NFAMILY,sizes=SIZES,nulls=NULLS,alternatives=old.ALTS,family_scenarios=FAMILIES,alphas=ALPHAS,cutoffs=[dict(N=n,Alpha=a,Cutoff=c) for (n,a),c in sorted(cut.items())],MC_tail=tail,primary_gate='All primary-threshold marginal and family MC upper bounds at or below nominal alpha; report original tolerance separately',power_rule='Descriptive; practical adequacy needs adjudication; do not lower cutoff',limitations=['Only finite modeled nulls, not universal type I control. Fixed cutoffs are not p-values.','Only exact calibrated n values; other n need a prospective plan.','Family simulations use block-correlated edges, not the actual frozen graph.','No automatic authorization even if every gate passes. Any amendment requires explicit lock before outcome access.'])
    dump(out/'Step85B3_Frozen_Design.json',design)
    nr=[];pr=[];fr=[];rng=np.random.default_rng(SEED);rp=np.random.default_rng(PSEED);rf=np.random.default_rng(FSEED)
    for n in SIZES:
        for s in NULLS:
            a=marginal(rng,n,s,NNULL,cut,tail);nr+=a;print('NULL',n,s[0], 'primary',','.join(v['Nominal_Gate'] for v in a if v['Alpha']==PRIMARY),flush=True)
        for s in old.ALTS:pr+=marginal(rp,n,s,NPOWER,cut,tail,False);print('POWER',n,s[0],flush=True)
        for s in FAMILIES:
            q=family(rf,n,s,cut,NFAMILY,tail);fr.append(q);print('FAMILY',n,s,q['Gate'],flush=True)
    check(len(nr)==cells and len(fr)==fcells,'Simulation inventory mismatch')
    write(out/'Step85B3_Null_Recalibration.csv',nr);write(out/'Step85B3_Power.csv',pr);write(out/'Step85B3_Family_Error.csv',fr)
    primary=[v for v in nr if v['Alpha']==PRIMARY];counts=lambda rows,key:{s:sum(v[key]==s for v in rows) for s in ('PASS','FAIL','INDETERMINATE')}
    g=counts(primary,'Nominal_Gate');fg=counts(fr,'Gate');pg=counts(nr,'Original_Tolerance_Gate');p77=[v for v in pr if v['N']==77 and v['Alpha']==PRIMARY]
    result=dict(status='PASS_BOUNDED_RECALIBRATION_REVIEW_REQUIRED' if g['PASS']==len(primary) and fg['PASS']==len(fr) else 'REVIEW_RECALIBRATION_GATE_NOT_PASSED',primary_nominal_gate_counts=g,original_tolerance_counts=pg,family_gate_counts=fg,marginal_cells=len(nr),primary_cells=len(primary),family_cells=len(fr),mean_N77_power_at_fixed_cutoff=float(np.mean([v['Rate'] for v in p77])),N77_scenario_power={v['Scenario']:v['Rate'] for v in p77},expression_parsing_authorized=False,expression_content_accessed=False,holdout_accessed=False,prior_archive_sha256=sha(args.archive),prior_report_sha256=rh,**links,script_sha256=sha(Path(__file__)),environment={'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},output_hashes={p.name:sha(p) for p in out.iterdir()})
    dump(out/'Step85B3_Report.json',result);print('\n=== FINAL STEP 85B3 REPORT ===');print(json.dumps({k:v for k,v in result.items() if k not in ('output_hashes','environment')},indent=2));print('Output:',out);print('NEXT: adjudicate calibration AND power; no expression access or automatic method freeze')
if __name__=='__main__':main()
