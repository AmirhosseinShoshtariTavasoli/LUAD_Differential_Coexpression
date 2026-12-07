"""Development-only truth-known benchmark. No expression/holdout access."""
import argparse, csv, datetime, hashlib, json, math, time, zipfile
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B

PHASE=Path(__file__).resolve().parent.parent
B_HASH='66dd7047d1b533e0d5aea40a8db35871d416f8a34198db803aa1b1a278c0af9b'
B_SCRIPT='8dc43033774dc20bbb1a7d953fc1c4fd09850e79688f45e0225eef897510940c'
SEED=9302026
N=120; BLOCK=20; REPS=20
SCENARIOS={
 'NULL':(60,57,0.,0.,False,False),
 'SHARED_GAUSSIAN':(60,57,.4,.4,False,False),
 'HETEROGENEOUS':(60,57,.4,.15,False,False),
 'IMBALANCED':(80,30,.4,.4,False,False),
 'HEAVY_TAILS':(60,57,.4,.4,True,False),
 'COHORT_SPECIFIC':(60,57,.4,.4,False,True),
}
require=A.require

def verify(path):
 require(A.sha(path)==B_HASH,'Step92B archive differs from reviewed version')
 require(A.sha(Path(B.__file__))==B_SCRIPT and A.sha(Path(A.__file__))==B.SCRIPT_A_SHA,'Prototype script hash mismatch')
 with zipfile.ZipFile(path) as z:
  r=json.loads(z.read('Step92B_Report.json'))
  require(set(z.namelist())==set(r['output_hashes'])|{'Step92B_Report.json'},'Unexpected archive members')
  for n,h in r['output_hashes'].items():require(A.digest(z.read(n))==h,'Hash mismatch '+n)
 require(r['status']=='COMPLETE_DEVELOPMENT_COMMUNITY_PROTOTYPE_REVIEW_REQUIRED' and r['graphs']==10 and r['selected_edge_records']==49950,'Unexpected prototype status')
 for k in ('primary_cohort_used_for_tuning','holdout_accessed','algorithm_frozen','performance_claim_authorized'):require(r[k] is False,'Invalid upstream flag '+k)
 return r

def covariance(rhos):
 c=np.eye(N)
 for k,r in enumerate(rhos):
  require(-1/(BLOCK-1)<r<1,'Invalid population block correlation')
  sl=slice(k*BLOCK,(k+1)*BLOCK);c[sl,sl]=r;np.fill_diagonal(c[sl,sl],1.)
 return c

def population(effect,cohort,nuisance):
 # 2 strengthened, 2 weakened, 2 null/nuisance blocks.
 normal=np.full(6,.25);normal[2:4]=.65
 tumor=normal.copy();tumor[:2]+=effect;tumor[2:4]-=effect
 if nuisance:
  if cohort==0:tumor[4]+=.40;tumor[5]+=.35
  else:tumor[5]-=.20
 return covariance(normal),covariance(tumor)

def sample(cn,ct,n,heavy,rng):
 # Correlated Gaussian innovations for matched conditions; shared radial scale
 # in t case preserves population Pearson correlation within each condition.
 x=rng.normal(size=(N,n));y=.5*x+np.sqrt(.75)*rng.normal(size=(N,n))
 if heavy:
  scale=np.sqrt(5/rng.chisquare(5,size=n));x*=scale;y*=scale
 return np.linalg.cholesky(cn)@x,np.linalg.cholesky(ct)@y

def ratio(a,b):return float(a/b) if b else None

def ap_tied(truth,scores):
 # Non-interpolated AP; group exact tied scores, including zero scores.
 total=int(truth.sum())
 if not total:return None
 order=np.argsort(-scores,kind='stable');s=scores[order];t=truth[order]
 ends=np.r_[np.flatnonzero(s[1:]!=s[:-1]),len(s)-1];tp=np.cumsum(t)[ends]
 return float(np.sum(np.diff(np.r_[0,tp])/total*tp/(ends+1)))

def pair_metrics(truth,pred):
 i,j=np.triu_indices(len(truth),1);a=truth[i]==truth[j];b=pred[i]==pred[j]
 ab=int((a&b).sum());na=int(a.sum());nb=int(b.sum());m=len(i)
 expected=na*nb/m;den=.5*(na+nb)-expected
 ari=(ab-expected)/den if den else float(np.array_equal(a,b))
 return float(ari),ratio(ab,nb),ratio(ab,na)

def methods(d1,s1,d2,s2,idx):
 sg,valid,w,r=A.score(d1,d2,s1,s2,1.)
 a=dict(i=idx[0],j=idx[1],delta1=d1,delta2=d2,sign=sg,weakest=w,robust=r)
 out=B.method_scores(a)
 # Equal-information uncertainty-weighted signed-effect comparator; no p-values.
 v1=np.where(valid,1/np.maximum(s1*s1,1e-8),0.);v2=np.where(valid,1/np.maximum(s2*s2,1e-8),0.)
 m=np.divide(v1*d1+v2*d2,v1+v2,out=np.zeros_like(d1),where=(v1+v2)>0)
 out['INVERSE_VARIANCE_MEAN']=(np.sign(m),np.abs(m))
 return out

def benchmark(scenario,rep):
 n1,n2,e1,e2,heavy,nuisance=SCENARIOS[scenario];idx=np.triu_indices(N,1);E=len(idx[0]);budget=max(1,int(round(.01*E)))
 rng=np.random.default_rng(np.random.SeedSequence([SEED,list(SCENARIOS).index(scenario),rep]));est=[];truth=[]
 t0=time.perf_counter()
 for c,n,effect in ((0,n1,e1),(1,n2,e2)):
  cn,ct=population(effect,c,nuisance);truth.append((ct-cn)[idx]);est.extend(A.paired_delta_jackknife(*sample(cn,ct,n,heavy,rng)))
 shared=time.perf_counter()-t0
 d1,s1,d2,s2=est;require(np.isfinite(s1).all() and np.isfinite(s2).all(),'Invalid simulated SE')
 out=[];t1,t2=truth
 for method,(sg,w) in methods(d1,s1,d2,s2,idx).items():
  for sign in (1,-1):
   t0=time.perf_counter(); true=(sign*t1>1e-12)&(sign*t2>1e-12)
   chosen,available=B.select(sg,w,sign,budget);pred,summary=B.partition(N,*idx,w,chosen)
   tp=int(true[chosen].sum());fp=len(chosen)-tp;nt=int(true.sum());fn=nt-tp
   # Truth partition: shared within-block changes form modules; inactive genes singleton.
   labels=np.arange(N)+N;active=np.zeros(N,dtype=bool);active[idx[0][true]]=True;active[idx[1][true]]=True;labels[active]=np.arange(N)[active]//BLOCK
   ari,mp,mr=pair_metrics(labels,pred);aa=pair_metrics(labels[active],pred[active])[0] if active.sum()>1 else None
   out.append(dict(Scenario=scenario,Replicate=rep,Method=method,Direction=sign,N1=n1,N2=n2,True_Edges=nt,Budget=budget,Selected=len(chosen),Shortfall=budget-len(chosen),TP=tp,FP=fp,FN=fn,Precision=ratio(tp,len(chosen)),Recall=ratio(tp,nt),F1=ratio(2*tp,2*tp+fp+fn),Budget_Recall_Ceiling=ratio(min(budget,nt),nt),Signed_AP=ap_tied(true,np.where(sg==sign,w,0.)),Module_ARI_All=ari,Module_ARI_Active=aa,Module_Pair_Precision=mp,Module_Pair_Recall=mr,Isolates=summary['Isolated_Nodes'],Nontrivial_Communities=summary['Communities_Size_GE2'],Shared_Estimation_Seconds=shared,Selection_Clustering_Metrics_Seconds=time.perf_counter()-t0))
 return out

def aggregate(rows):
 keys=('Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Module_Pair_Precision','Module_Pair_Recall','Selected','Shortfall','FP','Isolates','Shared_Estimation_Seconds','Selection_Clustering_Metrics_Seconds');out=[]
 for scenario in SCENARIOS:
  for method in dict.fromkeys(r['Method'] for r in rows):
   for sign in (1,-1):
    g=[r for r in rows if (r['Scenario'],r['Method'],r['Direction'])==(scenario,method,sign)]
    if not g:continue
    s=dict(Scenario=scenario,Method=method,Direction=sign,Replicates=len(g))
    for key in keys:
     x=np.array([r[key] for r in g if r[key] is not None],dtype=float);s[key+'_N']=len(x);s[key+'_Mean']=float(x.mean()) if len(x) else None;s[key+'_SD']=float(x.std(ddof=1)) if len(x)>1 else None
    out.append(s)
 return out

def selftest():
 require(ap_tied(np.array([1,0,1],bool),np.ones(3))==2/3,'Tie AP mismatch')
 require(ap_tied(np.array([1,0,1],bool),np.array([3,1,2]))==1.,'Perfect AP mismatch')
 require(pair_metrics(np.array([0,0,1,2]),np.array([5,5,4,3]))==(1.,1.,1.),'ARI mismatch')
 for name in SCENARIOS:
  rows=benchmark(name,0);require(len(rows)==12,'Method count mismatch')
  for r in rows:
   require(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'] and r['Selected']<=r['Budget'],'Edge accounting mismatch')
   require(r['True_Edges']==(0 if name=='NULL' else 380),'Truth definition mismatch')
   require(r['Module_ARI_All']<=1.00000001,'Invalid ARI')
 print('PASS: tied AP, partition metrics, all six scenario generators, twelve method/sign combinations and truth accounting',flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--attest-development-only',action='store_true');args=p.parse_args();selftest()
 if args.self_test:return
 require(args.attest_development_only,'Development simulations only')
 base=PHASE/'Results/Step93';pack=base/'Step93A_Simulation_Review_Package.zip';require(not pack.exists(),'Preserve existing benchmark archive')
 verify(PHASE/'Results/Step92/Step92B_Community_Review_Package.zip');print('PASS: reviewed Step92B archive, 4 output hashes and exact prototype scripts',flush=True)
 out=base/('Step93A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
 design='''# Step93A — Development simulation benchmark\n120 genes in six disjoint 20-gene blocks; two strengthened and two weakened blocks in non-null scenarios, two inactive/nuisance blocks. Shared true edges must have the same nonzero population Pearson change in both cohorts. Gaussian paired innovations with coupling 0.5; shared t5 radial scaling in heavy-tail scenario. Six fixed scenarios, 20 independent replicates each; seed sequence [9302026, scenario index, replicate 1..20]. Null, shared Gaussian, heterogeneous effect, sample imbalance, heavy tails, and cohort-specific/opposite changes. Same 1% candidate-edge budget per sign (71), Louvain resolution 1, seed 9202026; no zero-weight padding. Six methods include the five Step92B methods and inverse-variance weighted signed mean (variance floor 1e-8). Null precision is undefined for empty selections; recall/AP undefined for no truth; report false selections and shortfalls. AP includes all candidate edges with ineligible/opposite-sign scores zero and exact ties grouped. Module recovery uses ARI with inactive genes as singleton truth, plus active-only ARI and full pairwise precision/recall. Recall ceiling under budget reported. Timings separate common estimation from selection/clustering/metrics; not end-to-end speed comparisons. Simulation design is deliberately block structured and limited, not a general performance guarantee. This is development benchmarking, not final evaluation. Fresh seeds, broader topology, parameter freeze and established-method comparison remain future tasks. No real expression accessed, no inference, no holdout, no performance claim.\n'''
 (out/'Step93A_Design.md').write_text(design,encoding='utf-8')
 rows=[];start=time.perf_counter()
 for name in SCENARIOS:
  for rep in range(1,REPS+1):rows.extend(benchmark(name,rep))
  print('COMPLETE',name,REPS,'replicates',flush=True)
 require(len(rows)==1440,'Unexpected benchmark row count');summary=aggregate(rows);require(len(summary)==72,'Unexpected summary count')
 B.write_csv(out/'Step93A_Replicate_Metrics.csv',rows);B.write_csv(out/'Step93A_Scenario_Summary.csv',summary)
 files=['Step93A_Design.md','Step93A_Replicate_Metrics.csv','Step93A_Scenario_Summary.csv']
 r=dict(status='COMPLETE_DEVELOPMENT_SIMULATION_REVIEW_REQUIRED',genes=N,blocks=6,scenarios=list(SCENARIOS),scenario_parameters=SCENARIOS,replicates_per_scenario=REPS,replicate_rows=len(rows),summary_rows=len(summary),methods=6,sign_budget=71,seed=SEED,step92b_archive_sha256=B_HASH,script_sha256=A.sha(Path(__file__)),numpy_version=np.__version__,networkx_version=nx.__version__,runtime_seconds=time.perf_counter()-start,primary_cohort_used_for_tuning=False,holdout_accessed=False,real_expression_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,output_hashes={n:A.sha(out/n) for n in files})
 (out/'Step93A_Report.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
 with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
  for n in files+['Step93A_Report.json']:z.write(out/n,n)
 print(json.dumps(r,indent=2));print('UPLOAD:',pack)

if __name__=='__main__':main()
