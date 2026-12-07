"""Simulation-only calibration of frozen 200-edge signed mean Pearson difference.
No expression parsing. Primary n=77 only; no automatic authorization or p-values.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import argparse, csv, hashlib, json, zipfile, datetime
import numpy as np
from scipy.stats import t, beta
import Step85B_Calibrate_Paired_Differential_Correlation as old
PHASE=Path(__file__).resolve().parent.parent
EDGE_SHA='882f0b03290995f1c5fe32783a44f195ea6cd216d67b39ab0dfdaa91cbe06eb7'
ZIP_SHA='5e81d74fcb0ac1e5b14186e3edc221cd7ebcfe9e2cd52d9f7a20c253b9e0115d'
N=77; FIT=5000; VALID=12000; POWER=6000; BATCH=32
FIT_SEED=8542026; VALID_SEED=18542026; POWER_SEED=28542026
ALPHA=.05; FIT_QUANTILE=.975
# Fixed engineering targets, not a biological minimum or proof of general validity.
POWER_TARGETS={'gaussian_A010':.80,'heavy_tail_A010':.50}

def check(x,m):
    if not x: raise RuntimeError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):Path(p).write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def write(p,rows):
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def archive(p):
    check(sha(p)==ZIP_SHA,'Step85B3 archive hash mismatch')
    with zipfile.ZipFile(p) as z:
        check(z.testzip() is None,'ZIP CRC failure'); r=json.loads(z.read('Step85B3_Report.json'))
        names=z.namelist();check(len(names)==len(set(names))==5 and set(names)==set(r['output_hashes'])|{'Step85B3_Report.json'},'Archive inventory mismatch')
        for k,v in r['output_hashes'].items():check(hashlib.sha256(z.read(k)).hexdigest()==v,'Hash mismatch '+k)
        check(r['status']=='PASS_BOUNDED_RECALIBRATION_REVIEW_REQUIRED' and r['primary_nominal_gate_counts']['PASS']==96 and r['family_gate_counts']['PASS']==9 and not r['expression_parsing_authorized'],'Unexpected prior calibration status')
    return r

def graph(p):
    check(sha(p)==EDGE_SHA,'Original Step44 file differs from reviewed upload (exact byte hash)')
    with Path(p).open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    check(len(rows)==200 and [int(r['Discovery_Rank']) for r in rows]==list(range(1,201)),'Rank inventory mismatch')
    pairs=[(r['Gene_A'],r['Gene_B']) for r in rows];d=np.array([float(r['Discovery_Delta_R']) for r in rows]);s=np.sign(d)
    check(all(a and b and a!=b for a,b in pairs) and len({tuple(sorted(x)) for x in pairs})==200,'Invalid edge identity')
    check(np.all(np.isfinite(d)&(abs(d)<=2)&(d!=0)),'Invalid frozen directions')
    genes=sorted({g for e in pairs for g in e}); idx={g:i for i,g in enumerate(genes)}; a,b=np.array([(idx[x],idx[y]) for x,y in pairs]).T
    check(len(genes)==153 and sum(s>0)==153,'Unexpected graph')
    return genes,a,b,s

def scenarios(g):
    genes,a,b,s=g; p=len(genes); I=np.eye(p); S=np.zeros((p,p));S[a,b]=s;S[b,a]=s
    def score(R):return float(np.mean(s*R[a,b]))
    def spectral(M):
        w,v=np.linalg.eigh(M);R=(v*np.maximum(w,0))@v.T+.25*I;return R/np.sqrt(np.outer(R.diagonal(),R.diagonal()))
    plus,minus=spectral(S),spectral(-S); sp,sm=score(plus),score(minus)
    def adjust_zero(R):
        q=score(R); target=minus if q>0 else plus; weight=q/(q-score(target));return (1-weight)*R+weight*target
    rng=np.random.default_rng(85401)
    def factor(sign):return .35*I+.65*np.outer(sign,sign)
    c1=adjust_zero(factor(rng.choice([-1.,1.],p)));c2=adjust_zero(factor(rng.choice([-1.,1.],p)))
    mid=.5*I+.5*plus
    def effect(R,delta):
        target=plus if delta>0 else minus; w=delta/(score(target)-score(R));check(0<=w<=1,'Infeasible effect');return (1-w)*R+w*target
    # (name, normal matrix, tumor matrix, paired latent correlation, distribution, shift, true A)
    fit=[('null_independent',I,I,.2,'normal',False,0),('null_graph_dependence',mid,mid,.75,'normal',True,0),('null_t5',mid,mid,.5,'t5',True,0),('null_asymmetric_radial',mid,mid,.5,'asymmetric',True,0),('null_cancel_gauss',c1,c2,.4,'normal',True,0),('null_cancel_t5',c1,c2,.5,'t5',True,0),('null_cancel_skew',c1,c2,.7,'skew',True,0),('null_negative',I,effect(I,-.025),.5,'normal',True,-.025)]
    fresh=[('new_null_rare_outliers',mid,mid,.65,'rare',True,0),('new_null_cancel_asymmetric',c2,c1,.2,'asymmetric',True,0),('new_null_cancel_reverse_skew',c2,c1,.85,'skew',True,0),('new_null_negative_t5',c1,effect(c1,-.025),.4,'t5',True,-.025),('new_null_high_dependence',plus,plus,.95,'normal',True,0),('new_null_negative_radial',c2,effect(c2,-.01),.7,'independent_radial',True,-.01)]
    power=[('gaussian_A0025',I,effect(I,.025),.5,'normal',True,.025),('gaussian_A005',I,effect(I,.05),.5,'normal',True,.05),('gaussian_A010',I,effect(I,.10),.5,'normal',True,.10),('heavy_tail_A010',mid,effect(mid,.10),.5,'t5',True,.10),('asymmetric_A010',c1,effect(c1,.10),.5,'asymmetric',True,.10),('heterogeneous_A005',c1,effect(c2,.05),.5,'normal',True,.05)]
    models={}
    for name,rn,rt,k,dist,shift,truth in fit+fresh+power:
        for R in (rn,rt):check(np.allclose(R,R.T) and np.allclose(R.diagonal(),1) and np.linalg.eigvalsh(R).min()>1e-8,'Non-PD matrix '+name)
        check(abs(score(rt)-score(rn)-truth)<1e-12,'Population estimand mismatch '+name)
        delta=rt[a,b]-rn[a,b]
        if 'cancel' in name:check(np.sqrt(np.mean(delta**2))>.05,'Cancellation scenario not substantive')
        models[name]=(np.linalg.cholesky(rn),np.linalg.cholesky(rt),k,dist,shift,truth,float(np.sqrt(np.mean(delta**2))))
    return [x[0] for x in fit],[x[0] for x in fit+fresh],[x[0] for x in power],models

def generate(rng,m,n,model):
    L,R,k,dist,shift,_,_=model;p=len(L)
    if dist=='skew':
        z=rng.exponential(1,(m,n,p))-1;u=rng.exponential(1,(m,n,p))-1
    else:z=rng.standard_normal((m,n,p));u=rng.standard_normal((m,n,p))
    x=z@L.T;y=(k*z+np.sqrt(1-k*k)*u)@R.T
    if dist=='t5':
        scale=np.sqrt(3/rng.chisquare(5,(m,n,1)));x*=scale;y*=scale
    elif dist=='asymmetric':y*=np.where(rng.random((m,n,1))<.03,5.,1.)
    elif dist=='rare':y*=np.where(rng.random((m,n,1))<.01,8.,1.)
    elif dist=='independent_radial':x*=np.sqrt(4/rng.chisquare(6,(m,n,1)));y*=np.sqrt(6/rng.chisquare(8,(m,n,1)))
    if shift:
        x=x*np.linspace(.5,2,p)+np.linspace(-2,3,p);y=y*np.linspace(3,.7,p)+np.linspace(4,-3,p)
    return x,y

def aggregate(x,g):
    _,a,b,s=g;n=x.shape[1];z=x-x.mean(axis=1,keepdims=True);ss=np.sum(z*z,axis=1);v=ss[:,None,:]-n/(n-1)*z*z
    prod=z[:,:,a]*z[:,:,b];cross=prod.sum(axis=1);r=cross/np.sqrt(ss[:,a]*ss[:,b]);loo=(cross[:,None,:]-n/(n-1)*prod)/np.sqrt(v[:,:,a]*v[:,:,b])
    return np.mean(r*s,axis=-1),np.mean(loo*s,axis=-1)

def stat(x,y,g):
    an,ln=aggregate(x,g);at,lt=aggregate(y,g);d=at-an;j=lt-ln;n=x.shape[1];se=np.sqrt((n-1)/n*np.sum((j-j.mean(axis=1,keepdims=True))**2,axis=1))
    check(np.all(np.isfinite(d)&np.isfinite(se)&(se>0)),'Invalid aggregate statistic')
    return d,se,d/se

def draw(rng,n,model,reps,g):
    return np.concatenate([np.stack(stat(*generate(rng,min(BATCH,reps-i),n,model),g),axis=1) for i in range(0,reps,BATCH)])
def bounds(k,n,tail):return (0. if k==0 else float(beta.ppf(tail,k,n-k+1)),1. if k==n else float(beta.ppf(1-tail,k+1,n-k)))
def smoke(g,models):
    rng=np.random.default_rng(98);x,y=generate(rng,3,17,models['null_cancel_gauss']);d,se,z=stat(x,y,g)
    check(np.allclose(stat(y,x,g)[2],-z),'Swap sign mismatch');check(np.allclose(stat(3*x+4,.3*y-1,g)[2],z),'Scale mismatch')
    _,a,b,s=g
    def direct(v):
        R=np.corrcoef(v,rowvar=False);return float(np.mean(s*R[a,b]))
    j=np.array([direct(np.delete(y[0],i,axis=0))-direct(np.delete(x[0],i,axis=0)) for i in range(17)])
    check(np.isclose(d[0],direct(y[0])-direct(x[0])) and np.isclose(se[0],np.sqrt(16/17*np.sum((j-j.mean())**2))),'Direct jackknife mismatch')
    for model in models.values():draw(rng,20,model,3,g)
    print('PASS: all synthetic model, population estimand, direct paired jackknife and invariance checks',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--edges',type=Path,default=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv');ap.add_argument('--archive',type=Path,default=PHASE/'Results/Step85B3_Calibration_Package.zip');ap.add_argument('--self-test',action='store_true');args=ap.parse_args()
    r=archive(args.archive);g=graph(args.edges);fit,val,power,models=scenarios(g);print('PASS: prior archive hashes, 200 frozen edges, 153 genes; no expression access',flush=True);smoke(g,models)
    if args.self_test:return
    links=old.verify();check(all(r[k]==v for k,v in links.items()),'Sealed lineage mismatch');print('PASS: frozen protocol, cohort roles and compressed primary hash; no decompression',flush=True)
    out=PHASE/'Results/Step85B4'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    # Model inventory and cutoff rule committed before drawing fit or validation data.
    design=dict(n=N,fit_reps=FIT,validation_reps=VALID,power_reps=POWER,fit_seed=FIT_SEED,validation_seed=VALID_SEED,power_seed=POWER_SEED,fit_scenarios=fit,validation_scenarios=val,power_scenarios=power,edge_sha256=EDGE_SHA,fit_quantile=FIT_QUANTILE,cutoff_rule='Max of native one-sided t cutoff and each fit-null empirical 97.5th percentile (higher); never refit on independent validation',nominal_alpha=ALPHA,validation_tail=.05/(2*len(val)),power_targets=POWER_TARGETS,power_rule='Simultaneous lower Monte Carlo bound >= engineering target for each named scenario; descriptive other power',limitations=['Finite synthetic models only; no general p-value or universal type I guarantee','Population target is signed mean raw Pearson difference; not fraction of replicated edges','n=77 and exact full graph only; no partial coverage or interpolation','No automatic expression access even after gate pass'],models={name:dict(paired_latent_correlation=m[2],distribution=m[3],shift=m[4],true_A=m[5],rms_edge_difference=m[6],normal_cholesky_sha256=hashlib.sha256(m[0].tobytes()).hexdigest(),tumor_cholesky_sha256=hashlib.sha256(m[1].tobytes()).hexdigest()) for name,m in models.items()})
    dump(out/'Step85B4_Frozen_Simulation_Design.json',design)
    rng=np.random.default_rng(FIT_SEED);native=float(t.ppf(.95,N-1));fitrows=[]
    for name in fit:
        x=draw(rng,N,models[name],FIT,g);q=float(np.quantile(x[:,2],FIT_QUANTILE,method='higher'));fitrows.append(dict(Scenario=name,True_A=models[name][5],Replicates=FIT,Fit_Quantile=q,Native_Rate=float(np.mean(x[:,2]>=native))));print('FIT',name,q,flush=True)
    cutoff=max(native,max(r['Fit_Quantile'] for r in fitrows));write(out/'Step85B4_Fit.csv',fitrows);dump(out/'Step85B4_Frozen_Cutoff.json',dict(n=N,alpha=ALPHA,cutoff=cutoff,native_cutoff=native,edge_sha256=EDGE_SHA,design_sha256=sha(out/'Step85B4_Frozen_Simulation_Design.json'),fit_sha256=sha(out/'Step85B4_Fit.csv')))
    print('LOCKED CUTOFF',cutoff,flush=True)
    def evaluate(names,seed,reps,isnull):
        rng=np.random.default_rng(seed);rows=[];tail=.05/(2*len(names))
        for name in names:
            x=draw(rng,N,models[name],reps,g);k=int(np.sum(x[:,2]>=cutoff));lo,hi=bounds(k,reps,tail);goal=POWER_TARGETS.get(name)
            status=('PASS' if hi<=ALPHA else 'FAIL' if lo>ALPHA else 'INDETERMINATE') if isnull else ('DESCRIPTIVE' if goal is None else 'PASS' if lo>=goal else 'FAIL' if hi<goal else 'INDETERMINATE')
            rows.append(dict(Scenario=name,True_A=models[name][5],Replicates=reps,Rejections=k,Rate=k/reps,MC_Lower=lo,MC_Upper=hi,Native_Rate=float(np.mean(x[:,2]>=native)),Mean_A=float(x[:,0].mean()),Empirical_SD=float(x[:,0].std(ddof=1)),Mean_SE=float(x[:,1].mean()),Power_Target=goal if goal is not None else '',Gate=status));print('NULL' if isnull else 'POWER',name,status,round(k/reps,5),flush=True)
        return rows
    vr=evaluate(val,VALID_SEED,VALID,True);pr=evaluate(power,POWER_SEED,POWER,False);write(out/'Step85B4_Independent_Null.csv',vr);write(out/'Step85B4_Power.csv',pr)
    passed=all(v['Gate']=='PASS' for v in vr);powerpass=all(v['Gate']=='PASS' for v in pr if v['Scenario'] in POWER_TARGETS)
    report=dict(status='PASS_BOUNDED_GLOBAL_CALIBRATION_REVIEW_REQUIRED' if passed and powerpass else 'REVIEW_GLOBAL_CALIBRATION_OR_POWER_NOT_PASSED',n=N,edges=len(g[1]),genes=len(g[0]),cutoff=cutoff,null_pass=sum(v['Gate']=='PASS' for v in vr),null_total=len(vr),max_null_rate=max(v['Rate'] for v in vr),max_null_upper=max(v['MC_Upper'] for v in vr),power_targets_passed=powerpass,power={v['Scenario']:v['Rate'] for v in pr},expression_parsing_authorized=False,expression_content_accessed=False,holdout_accessed=False,edge_sha256=EDGE_SHA,prior_archive_sha256=ZIP_SHA,script_sha256=sha(Path(__file__)),**links,output_hashes={p.name:sha(p) for p in out.iterdir()})
    dump(out/'Step85B4_Report.json',report);print('\n=== STEP 85B4 REPORT ===');print(json.dumps(report,indent=2));print('Output:',out);print('NEXT: adjudicate independent calibration and power; no automatic expression access')
if __name__=='__main__':main()
