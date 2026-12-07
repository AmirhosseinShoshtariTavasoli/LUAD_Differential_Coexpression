"""Development-only extension; no real expression or holdout access."""
import argparse, datetime, json, time, zipfile, shutil, subprocess, os
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B
import Step93A_Benchmark_Paired_Simulations as C
import Step93B_Benchmark_Extended_Topologies as D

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
 require(A.sha(path)=='2373179dfa870a9603f068cb9efc4d9f1f463a68e4633751123f70a7396dbde0','Step93B archive mismatch')
 require(A.sha(Path(D.__file__))=='2276a53f3544c7aa6d27e3026528d111c3c543e581415b641e87f5731a49635c','Step93B script mismatch')
 D.verify(PHASE/'Results/Step93/Step93A_Simulation_Review_Package.zip')
 with zipfile.ZipFile(path) as z:
  r=json.loads(z.read('Step93B_Report.json'))
  require(set(z.namelist())==set(r['output_hashes'])|{'Step93B_Report.json'},'Unexpected archive members')
  for n,h in r['output_hashes'].items():require(A.digest(z.read(n))==h,'Hash mismatch '+n)
  records=A.rows(z.read('Step93B_Replicate_Metrics.csv'))
 require(len(records)==3360 and all(r[k] is False for k in ('primary_cohort_used_for_tuning','holdout_accessed','real_expression_accessed','algorithm_frozen','performance_claim_authorized')),'Invalid prior report')
 old={(v['Scenario'],int(v['Replicate']),v['Method'],int(v['Direction'])):v for v in records};require(len(old)==3360,'Duplicate records')
 return old

def fisher(x,y):
 n=x.shape[1];r=np.corrcoef(x)[IDX];t=np.corrcoef(y)[IDX]
 require(n>3 and x.shape==y.shape and np.isfinite(r).all() and np.isfinite(t).all(),'Invalid Fisher inputs')
 return np.arctanh(np.clip(t,-.99,.99))-np.arctanh(np.clip(r,-.99,.99)),2/(n-3)

def fisher_methods(f1,v1,f2,v2):
 z=(f1/v1+f2/v2)/np.sqrt(1/v1+1/v2)
 same=(np.sign(f1)==np.sign(f2))&(f1!=0)
 m=np.minimum(np.abs(f1)/np.sqrt(v1),np.abs(f2)/np.sqrt(v2))
 return {'FISHER_FIXED_EFFECT_RANK':(np.sign(z),np.abs(z)),'FISHER_MIN_CONCORDANT_RANK':(np.where(same,np.sign(f1),0),np.where(same,m,0.))}

def compare(rows,old):
 fields=('True_Edges','Selected','TP','FP','FN','Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Module_Pair_Precision','Module_Pair_Recall','Isolates','Nontrivial_Communities');bad={};n=0
 for r in rows:
  if r['Method'].startswith('FISHER_'):continue
  k=(r['Scenario'],r['Replicate'],r['Method'],r['Direction']);prev=old[k];n+=1
  for f in fields:
   x,y=r[f],prev[f]
   match=(y=='' if x is None else y!='' and np.isclose(float(x),float(y),atol=1e-10,rtol=1e-9))
   if not match:bad[f]=bad.get(f,0)+1
 require(n==len(old),'Missing old records')
 return dict(rows_compared=n,fields_compared=len(fields),mismatches_by_field=bad)

def preflight(explicit=None):
 p=explicit or shutil.which('Rscript')
 if not p and os.name=='nt':
  hits=sorted((Path(os.environ.get('ProgramFiles',r'C:\Program Files'))/'R').glob('R-*/bin/Rscript.exe'),reverse=True)
  if hits:p=str(hits[0])
 if not p:return {'status':'RSCRIPT_NOT_FOUND','packages':{}}
 code='cat("R_VERSION=",as.character(getRversion()),"\\n",sep=""); for (p in c("DGCA","MetaDCN")) { ok <- requireNamespace(p,quietly=TRUE); cat(p,"=",if(ok) as.character(packageVersion(p)) else "UNAVAILABLE","\\n",sep="") }'
 try:
  q=subprocess.run([p,'--vanilla','-e',code],capture_output=True,text=True,timeout=60,check=False)
  vals=dict(line.split('=',1) for line in q.stdout.splitlines() if '=' in line)
  return dict(status='COMPLETE' if q.returncode==0 else 'R_PREFLIGHT_FAILED',r_version=vals.get('R_VERSION'),packages={k:vals.get(k,'UNKNOWN') for k in ('DGCA','MetaDCN')},returncode=q.returncode)
 except (OSError,subprocess.TimeoutExpired):return dict(status='R_PREFLIGHT_FAILED',packages={})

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
 rng=np.random.default_rng(np.random.SeedSequence([SEED,list(SCENARIOS).index(name),rep]));est=[];truth=[];fs=[];start=time.perf_counter()
 for c,n,effect in ((0,n1,e1),(1,n2,e2)):
  cn,ct=population(topology,effect,c,nuisance);truth.append((ct-cn)[IDX]);x,y=sample(cn,ct,n,coupling,heavy,rng);est.extend(A.paired_delta_jackknife(x,y));fs.extend(fisher(x,y))
 shared=time.perf_counter()-start;d1,s1,d2,s2=est;require(np.isfinite(s1).all() and np.isfinite(s2).all(),'Invalid simulated SE')
 out=[];t1,t2=truth
 all_methods=methods(d1,s1,d2,s2);all_methods.update(fisher_methods(*fs))
 for method,(sg,w) in all_methods.items():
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
  rows=benchmark(name,0);require(len(rows)==20,'Method count')
  for r in rows:
   require(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'] and r['Selected']<=BUDGET,'Edge accounting')
   require((r['True_Edges']==0)==(name=='SPARSE_NULL'),'Truth status')
   require(-1<=r['Module_ARI_All']<=1.00000001,'Invalid ARI')
   if name=='SPARSE_NULL':require(r['Signed_AP'] is None and r['Recall'] is None,'Null metrics')
 print('PASS: covariance PSD, seven scenario generators, 20 method/sign combinations, truth and null metric accounting',flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--attest-development-only',action='store_true');p.add_argument('--rscript');args=p.parse_args();selftest()
 if args.self_test:return
 require(args.attest_development_only,'Development only')
 base=PHASE/'Results/Step93';pack=base/'Step93C_Fisher_Benchmark_Review_Package.zip';require(not pack.exists(),'Preserve existing archive')
 old=verify(base/'Step93B_Extended_Benchmark_Review_Package.zip');print('PASS: Step93B archive, upstream prototype and script lineage',flush=True)
 out=base/('Step93C_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
 design='''# Step93C — Fisher ranking comparison and package feasibility\nExactly the Step93B development simulation seeds and configurations, not independent evaluation. Two literature-informed Fisher-z ranking adaptations: fixed-effect pooled and minimum concordant standardized Fisher change. Each cohort uses atanh of correlation clipped to +/-0.99, tumor minus normal, variance 2/(n-3) under an independence approximation. Pooled score=(d1/v1+d2/v2)/sqrt(1/v1+1/v2); minimum concordant score=min(abs(d1)/sqrt(v1),abs(d2)/sqrt(v2)) if signs agree, else zero. NOT full DGCA or MetaDCN implementations; no paired inference, p-values, FDR or package superiority claims. Same edge budget and Louvain engine. R availability and package namespaces checked locally; no installation or package algorithm execution. Sources: DGCA DOI 10.1186/s12918-016-0349-1; MetaDCN DOI 10.1093/bioinformatics/btw788; https://rdrr.io/cran/DGCA/man/dCorrs.html ; https://rdrr.io/github/metaOmics/MetaDCN/man/MetaDCN.html. No real expression or holdout access, freeze or performance claim.\n'''
 (out/'Step93C_Design.md').write_text(design,encoding='utf-8');rows=[];start=time.perf_counter()
 for name in SCENARIOS:
  for rep in range(1,REPS+1):rows.extend(benchmark(name,rep))
  print('COMPLETE',name,REPS,'replicates',flush=True)
 summary=aggregate(rows);require(len(rows)==4200 and len(summary)==140,'Unexpected output inventory')
 B.write_csv(out/'Step93C_Replicate_Metrics.csv',rows);B.write_csv(out/'Step93C_Scenario_Summary.csv',summary)
 files=['Step93C_Design.md','Step93C_Replicate_Metrics.csv','Step93C_Scenario_Summary.csv']
 r=dict(status='COMPLETE_FISHER_RANKING_AND_PACKAGE_PREFLIGHT_REVIEW_REQUIRED',genes=N,module_sizes=SIZES,scenarios=SCENARIOS,replicates_per_scenario=REPS,replicate_rows=len(rows),summary_rows=len(summary),methods=10,sign_budget=BUDGET,seed=SEED,step93b_archive_sha256=A.sha(base/'Step93B_Extended_Benchmark_Review_Package.zip'),step93b_script_sha256=A.sha(Path(D.__file__)),previous_result_comparison=compare(rows,old),r_preflight=preflight(args.rscript),full_package_benchmark_completed=False,script_sha256=A.sha(Path(__file__)),numpy_version=np.__version__,networkx_version=nx.__version__,runtime_seconds=time.perf_counter()-start,primary_cohort_used_for_tuning=False,holdout_accessed=False,real_expression_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,output_hashes={n:A.sha(out/n) for n in files})
 (out/'Step93C_Report.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
 with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
  for n in files+['Step93C_Report.json']:z.write(out/n,n)
 print(json.dumps(r,indent=2));print('UPLOAD:',pack)

if __name__=='__main__':main()
