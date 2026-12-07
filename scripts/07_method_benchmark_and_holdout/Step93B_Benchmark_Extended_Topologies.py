"""Development-only extension; no real expression or holdout access."""
import argparse, datetime, json, time, zipfile
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B
import Step93A_Benchmark_Paired_Simulations as C

PHASE=Path(__file__).resolve().parent.parent
A93_HASH='ba5fc9108ca99e2d06c64c4d8c60d2de24151b811ca3c1578acac40253ef1e65'
A93_SCRIPT='2c28415bb62553907a710ea022e28f92f9a50431bf0e58d904d1b565f102d13c'
require=A.require
N=120; SIZES=(12,18,24,30,36); LABELS=np.repeat(np.arange(len(SIZES)),SIZES)
IDX=np.triu_indices(N,1); E=len(IDX[0]); BUDGET=round(.01*E); SEED=9312026; REPS=30
# topology, n1, n2, effect multipliers, paired innovation coupling, heavy tails, nuisance
SCENARIOS={
 'UNEQUAL_DENSE':('dense',60,57,1.,1.,.5,False,False),
 'SPARSE_HUB':('hub',60,57,1.,1.,.5,False,False),
 'SPARSE_HETEROGENEOUS':('hub',60,57,1.,.45,.5,False,False),
 'SPARSE_IMBALANCED':('hub',80,30,1.,1.,.5,False,False),
 'SPARSE_HEAVY_TAILS':('hub',60,57,1.,1.,.5,True,False),
 'SPARSE_NUISANCE':('hub',60,57,1.,1.,.2,False,True),
 'SPARSE_NULL':('hub',60,57,0.,0.,.5,False,False),
}

def verify(path):
 require(A.sha(path)==A93_HASH and A.sha(Path(C.__file__))==A93_SCRIPT,'Step93A archive/script mismatch')
 C.verify(PHASE/'Results/Step92/Step92B_Community_Review_Package.zip')
 with zipfile.ZipFile(path) as z:
  r=json.loads(z.read('Step93A_Report.json'));require(set(z.namelist())==set(r['output_hashes'])|{'Step93A_Report.json'},'Unexpected archive members')
  for n,h in r['output_hashes'].items():require(A.digest(z.read(n))==h,'Hash mismatch '+n)
  records=A.rows(z.read('Step93A_Replicate_Metrics.csv')); summaries=A.rows(z.read('Step93A_Scenario_Summary.csv'))
 require(r['script_sha256']==A93_SCRIPT and r['step92b_archive_sha256']==C.B_HASH,'Lineage mismatch')
 require(r['status']=='COMPLETE_DEVELOPMENT_SIMULATION_REVIEW_REQUIRED' and len(records)==1440 and len(summaries)==72,'Unexpected Step93A inventory')
 require(len({(v['Scenario'],v['Replicate'],v['Method'],v['Direction']) for v in records})==1440,'Duplicate Step93A records')
 for k in ('primary_cohort_used_for_tuning','holdout_accessed','real_expression_accessed','algorithm_frozen','performance_claim_authorized'):require(r[k] is False,'Invalid upstream flag '+k)
 return r

def population(topology,effect,cohort,nuisance):
 cn=np.eye(N);ct=np.eye(N)
 for b,m in enumerate(SIZES):
  start=sum(SIZES[:b]);sl=slice(start,start+m)
  if topology=='dense':
   adj=np.ones((m,m))-np.eye(m)
   base=.20 if b in (0,1,4) else .55
   delta=(.30 if b<2 else -.30 if b<4 else 0.)*effect
  else:
   # Connected sparse support: cycle among peripheral genes and two local hubs.
   adj=np.zeros((m,m));
   for k in range(2,m):
    l=2+(k-2+1)%(m-2);adj[k,l]=adj[l,k]=.5
    h=(k-2)%2;adj[h,k]=adj[k,h]=1.
   adj[0,1]=adj[1,0]=.5
   adj/=np.linalg.norm(adj,ord=2)
   base=.30 if b in (0,1,4) else .55
   delta=(.45 if b<2 else -.45 if b<4 else 0.)*effect
   if b==4 and nuisance:delta=.40 if cohort==0 else -.20
  cn[sl,sl]+=base*adj;ct[sl,sl]+=(base+delta)*adj
 require(np.linalg.eigvalsh(cn).min()>1e-8 and np.linalg.eigvalsh(ct).min()>1e-8,'Covariance not positive definite')
 return cn,ct

def sample(cn,ct,n,coupling,heavy,rng):
 x=rng.normal(size=(N,n));y=coupling*x+np.sqrt(1-coupling**2)*rng.normal(size=(N,n))
 if heavy:
  scale=np.sqrt(5/rng.chisquare(5,size=n));x*=scale;y*=scale
 return np.linalg.cholesky(cn)@x,np.linalg.cholesky(ct)@y

def methods(d1,s1,d2,s2):
 out=C.methods(d1,s1,d2,s2,IDX)
 # Standardized ranking comparators, not calibrated tests or published packages.
 a=np.maximum(s1,1e-4);b=np.maximum(s2,1e-4);same=(np.sign(d1)==np.sign(d2))&(d1!=0)
 out['MIN_CONCORDANT_STANDARDIZED']=(np.where(same,np.sign(d1),0),np.where(same,np.minimum(np.abs(d1)/a,np.abs(d2)/b),0.))
 z=(d1/a**2+d2/b**2)/np.sqrt(1/a**2+1/b**2)
 out['FIXED_EFFECT_STANDARDIZED']=(np.sign(z),np.abs(z))
 return out

def benchmark(name,rep):
 topology,n1,n2,e1,e2,coupling,heavy,nuisance=SCENARIOS[name]
 rng=np.random.default_rng(np.random.SeedSequence([SEED,list(SCENARIOS).index(name),rep]));est=[];truth=[];start=time.perf_counter()
 for c,n,effect in ((0,n1,e1),(1,n2,e2)):
  cn,ct=population(topology,effect,c,nuisance);truth.append((ct-cn)[IDX]);est.extend(A.paired_delta_jackknife(*sample(cn,ct,n,coupling,heavy,rng)))
 shared=time.perf_counter()-start;d1,s1,d2,s2=est;require(np.isfinite(s1).all() and np.isfinite(s2).all(),'Invalid simulated SE')
 out=[];t1,t2=truth
 for method,(sg,w) in methods(d1,s1,d2,s2).items():
  for sign in (1,-1):
   start=time.perf_counter();true=(sign*t1>1e-12)&(sign*t2>1e-12);chosen,available=B.select(sg,w,sign,BUDGET);pred,s=B.partition(N,*IDX,w,chosen)
   tp=int(true[chosen].sum());fp=len(chosen)-tp;nt=int(true.sum());fn=nt-tp
   active=np.zeros(N,bool);active[IDX[0][true]]=True;active[IDX[1][true]]=True
   labels=np.arange(N)+N;labels[active]=LABELS[active]
   ari,mp,mr=C.pair_metrics(labels,pred);aa=C.pair_metrics(labels[active],pred[active])[0] if active.sum()>1 else None
   out.append(dict(Scenario=name,Replicate=rep,Method=method,Direction=sign,N1=n1,N2=n2,True_Edges=nt,Budget=BUDGET,Selected=len(chosen),Shortfall=BUDGET-len(chosen),TP=tp,FP=fp,FN=fn,Precision=C.ratio(tp,len(chosen)),Recall=C.ratio(tp,nt),F1=C.ratio(2*tp,2*tp+fp+fn),Budget_Recall_Ceiling=C.ratio(min(BUDGET,nt),nt),Signed_AP=C.ap_tied(true,np.where(sg==sign,w,0.)),Module_ARI_All=ari,Module_ARI_Active=aa,Module_Pair_Precision=mp,Module_Pair_Recall=mr,Isolates=s['Isolated_Nodes'],Nontrivial_Communities=s['Communities_Size_GE2'],Shared_Estimation_Seconds=shared,Selection_Clustering_Metrics_Seconds=time.perf_counter()-start))
 return out

def aggregate(rows):
 keys=('Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Module_Pair_Precision','Module_Pair_Recall','Selected','Shortfall','FP','Isolates','Shared_Estimation_Seconds','Selection_Clustering_Metrics_Seconds');out=[]
 for name in SCENARIOS:
  for method in dict.fromkeys(r['Method'] for r in rows):
   for sign in (1,-1):
    g=[r for r in rows if (r['Scenario'],r['Method'],r['Direction'])==(name,method,sign)]
    if not g:continue
    s=dict(Scenario=name,Method=method,Direction=sign,Replicates=len(g))
    for key in keys:
     x=np.array([r[key] for r in g if r[key] is not None],float);s[key+'_N']=len(x);s[key+'_Mean']=float(x.mean()) if len(x) else None;s[key+'_SD']=float(x.std(ddof=1)) if len(x)>1 else None
    out.append(s)
 return out

def selftest():
 for name in SCENARIOS:
  rows=benchmark(name,0);require(len(rows)==16,'Method count')
  for r in rows:
   require(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'] and r['Selected']<=BUDGET,'Edge accounting')
   require((r['True_Edges']==0)==(name=='SPARSE_NULL'),'Truth status')
   require(-1<=r['Module_ARI_All']<=1.00000001,'Invalid ARI')
   if name=='SPARSE_NULL':require(r['Signed_AP'] is None and r['Recall'] is None,'Null metrics')
 print('PASS: covariance PSD, seven scenario generators, 16 method/sign combinations, truth and null metric accounting',flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--attest-development-only',action='store_true');args=p.parse_args();selftest()
 if args.self_test:return
 require(args.attest_development_only,'Development only')
 base=PHASE/'Results/Step93';pack=base/'Step93B_Extended_Benchmark_Review_Package.zip';require(not pack.exists(),'Preserve existing archive')
 verify(base/'Step93A_Simulation_Review_Package.zip');print('PASS: Step93A archive, upstream prototype and script lineage',flush=True)
 out=base/('Step93B_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
 design='''# Step93B — Extended development simulations\nUnequal planted modules (12,18,24,30,36); dense equicorrelation or sparse two-hub/cycle covariance support, normalized by spectral norm. First two blocks strengthen, next two weaken, last block inactive or opposite cohort nuisance. All population matrices positive definite; common nonzero signed population changes define edge truth; shared active blocks define module truth. Sparse signals are weaker per edge than dense signals, so differences between topology scenarios are not isolated topology effects. Seven fixed scenarios, 30 replicates per scenario, fresh seed 9312026, paired innovations and shared radial t5 scale where specified. Six prior methods plus minimum concordant standardized magnitude and fixed-effect standardized signed score (SE floor 1e-4); neither is a calibrated test or implementation of a published differential-network package. Same 71-edge budget per sign and same Louvain engine, no zero padding. Null false selections are descriptive; no FDR control. AP accounts for ties and all candidate edges; undefined metrics retained. ARI includes singleton inactive genes and active-only ARI. No real expression accessed, no parameter freeze, no new cohort tuning or holdout access. Development benchmark only; final simulation seeds and independent evaluation remain separate.\n'''
 (out/'Step93B_Design.md').write_text(design,encoding='utf-8');rows=[];start=time.perf_counter()
 for name in SCENARIOS:
  for rep in range(1,REPS+1):rows.extend(benchmark(name,rep))
  print('COMPLETE',name,REPS,'replicates',flush=True)
 summary=aggregate(rows);require(len(rows)==3360 and len(summary)==112,'Unexpected output inventory')
 B.write_csv(out/'Step93B_Replicate_Metrics.csv',rows);B.write_csv(out/'Step93B_Scenario_Summary.csv',summary)
 files=['Step93B_Design.md','Step93B_Replicate_Metrics.csv','Step93B_Scenario_Summary.csv']
 r=dict(status='COMPLETE_EXTENDED_DEVELOPMENT_BENCHMARK_REVIEW_REQUIRED',genes=N,module_sizes=SIZES,scenarios=SCENARIOS,replicates_per_scenario=REPS,replicate_rows=len(rows),summary_rows=len(summary),methods=8,sign_budget=BUDGET,seed=SEED,step93a_archive_sha256=A93_HASH,step93a_script_sha256=A93_SCRIPT,script_sha256=A.sha(Path(__file__)),numpy_version=np.__version__,networkx_version=nx.__version__,runtime_seconds=time.perf_counter()-start,primary_cohort_used_for_tuning=False,holdout_accessed=False,real_expression_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,output_hashes={n:A.sha(out/n) for n in files})
 (out/'Step93B_Report.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
 with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
  for n in files+['Step93B_Report.json']:z.write(out/n,n)
 print(json.dumps(r,indent=2));print('UPLOAD:',pack)

if __name__=='__main__':main()
