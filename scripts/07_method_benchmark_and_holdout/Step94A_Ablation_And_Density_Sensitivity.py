"""Development-only ablation. Reuses Step93C seeds; no validation expression.
Fixed prototype lambda=1 retained irrespective of descriptive grid results.
"""
import argparse, datetime, json, time, zipfile
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B
import Step93A_Benchmark_Paired_Simulations as C
import Step93C_Fisher_Benchmark_And_Package_Preflight as F
import Step93D2_Benchmark_DGCA_Package as D

PHASE=Path(__file__).resolve().parent.parent
DGCA_SHA='6ffe1d197eeed8a86d697ae1a1fe16703a72730613366f769b730dcb50b5edf3'
DGCA_SCRIPT='c47eb6b534beb2b7d4e24c1b6bb0fe7687ec079b6691cd4420aefab205399cb0'
LAMBDAS=(0.,.5,1.,1.5,2.)
DENSITIES=(.005,.01,.02)
require=A.require


def verify(base):
    p=base/'Step93D2_DGCA_Package_Benchmark_Review_Package.zip'
    require(A.sha(p)==DGCA_SHA and A.sha(Path(D.__file__))==DGCA_SCRIPT,'DGCA lineage mismatch')
    old=D.verify_archive(base/'Step93C_Fisher_Benchmark_Review_Package.zip')
    require(A.sha(Path(F.__file__))==D.SCRIPT_SHA,'Fisher source mismatch')
    with zipfile.ZipFile(p) as z:
        r=json.loads(z.read('Step93D2_Report.json'))
        require(len(r['output_hashes'])==10 and set(z.namelist())==set(r['output_hashes'])|{'Step93D2_Report.json'},'Unexpected archive inventory')
        for n,h in r['output_hashes'].items():require(A.digest(z.read(n))==h,'Hash mismatch '+n)
        rows=A.rows(z.read('Step93D2_DGCA_Replicate_Metrics.csv'))
        audit=A.rows(z.read('Step93D2_Native_Score_Audit.csv'))
        summary=A.rows(z.read('Step93D2_DGCA_Scenario_Summary.csv'))
        perm=A.rows(z.read('Prior_Permutation_Diversity.csv'))
    require(r['step93c_archive_sha256']==D.ARCHIVE_SHA and r['script_sha256']==DGCA_SCRIPT,'Report lineage mismatch')
    require(r['preflight_script_sha256']==D.PREFLIGHT_SHA and A.sha(Path(D.__file__).parent/'Step93D1_Published_Package_Runtime_Preflight_v2.R')==D.PREFLIGHT_SHA,'Preflight script mismatch')
    require(all(r[k] is False for k in ('primary_cohort_used_for_tuning','holdout_accessed','real_expression_accessed','algorithm_frozen','performance_claim_authorized','native_p_values_used','independent_simulation_benchmark')),'Firewall violation')
    keys={(v['Scenario'],int(v['Replicate']),v['Method'],int(v['Direction'])) for v in rows}
    target={(s,i,m,d) for s in F.SCENARIOS for i in range(1,31) for m in ('DGCA_FIXED_EFFECT_RANK','DGCA_MIN_CONCORDANT_RANK') for d in (1,-1)}
    require(len(rows)==840 and keys==target,'DGCA metric inventory')
    require(len(audit)==420 and {(v['Scenario'],int(v['Replicate']),int(v['Cohort'])) for v in audit}=={(s,i,c) for s in F.SCENARIOS for i in range(1,31) for c in (1,2)},'Native audit inventory')
    require(all(int(v['Gene_Pairs'])==7140 and 0<=float(v['Pearson_Max_Error'])<1e-8 and 0<=float(v['Fisher_Max_Error'])<1e-7 for v in audit),'Native score audit failed')
    require(len(perm)==1 and perm[0]['Permutations']=='4' and perm[0]['Distinct_Adjacency_Lists']=='1','Permutation diagnostic mismatch')
    require(len(summary)==28 and all(int(v['Replicates'])==30 for v in summary),'Summary inventory')
    for v in rows:
        prev=old[(v['Scenario'],int(v['Replicate']),v['Method'].replace('DGCA_','FISHER_',1),int(v['Direction']))]
        for field in D.FIELDS:
            x,y=v[field],prev[field]
            require((x==y=='') or (x!='' and y!='' and np.isclose(float(x),float(y),atol=1e-10,rtol=1e-9)),'DGCA mismatch '+field)
        require(int(v['Selected_Intersection'])==int(v['Selected'])==int(v['Reference_Selected']),'Selection mismatch')
    return old


def method_grid(d1,s1,d2,s2,fs):
    out={}
    prev=None
    for lam in LAMBDAS:
        sg,valid,weak,w=A.score(d1,d2,s1,s2,lam)
        require(valid.all(),'Undefined synthetic jackknife')
        if prev is not None:require(np.all(w<=prev+1e-14),'Penalty monotonicity failed')
        prev=w
        out[f'PENALTY_{lam:.1f}']=(sg,w)
    m=(d1+d2)/2
    out['MEAN_SIGNED_EFFECT']=(np.sign(m),np.abs(m))
    out['FISHER_FIXED_EFFECT_RANK']=F.fisher_methods(*fs)['FISHER_FIXED_EFFECT_RANK']
    return out


def benchmark(name,rep):
    # Reuse original development seeds for paired comparisons, not new evidence.
    data=D.generate(name,rep);est=[];fs=[]
    for x,y,t in data:est.extend(A.paired_delta_jackknife(x,y));fs.extend(F.fisher(x,y))
    t1,t2=data[0][2],data[1][2];out=[]
    for method,(sg,w) in method_grid(*est,fs).items():
        for sign in (1,-1):
            true=(sign*t1>1e-12)&(sign*t2>1e-12);nt=int(true.sum())
            active=np.zeros(F.N,bool);active[F.IDX[0][true]]=True;active[F.IDX[1][true]]=True
            labels=np.arange(F.N)+F.N;labels[active]=F.LABELS[active]
            ap=C.ap_tied(true,np.where(sg==sign,w,0.))
            for density in DENSITIES:
                budget=round(density*F.E);chosen,available=B.select(sg,w,sign,budget)
                pred,s=B.partition(F.N,*F.IDX,w,chosen)
                tp=int(true[chosen].sum());fp=len(chosen)-tp;fn=nt-tp
                ari,mp,mr=C.pair_metrics(labels,pred);aa=C.pair_metrics(labels[active],pred[active])[0] if active.sum()>1 else None
                out.append(dict(Scenario=name,Replicate=rep,Method=method,Direction=sign,Density=density,True_Edges=nt,Budget=budget,Available=available,Selected=len(chosen),Shortfall=budget-len(chosen),TP=tp,FP=fp,FN=fn,Precision=C.ratio(tp,len(chosen)),Recall=C.ratio(tp,nt),F1=C.ratio(2*tp,2*tp+fp+fn),Budget_Recall_Ceiling=C.ratio(min(budget,nt),nt),Signed_AP=ap,Module_ARI_All=ari,Module_ARI_Active=aa,Module_Pair_Precision=mp,Module_Pair_Recall=mr,Isolates=s['Isolated_Nodes'],Nontrivial_Communities=s['Communities_Size_GE2']))
    return out


def compare(rows,old):
    mapping={'PENALTY_0.0':'WEAKEST_CONCORDANT','PENALTY_1.0':'REPRODUCIBILITY_PENALIZED','MEAN_SIGNED_EFFECT':'MEAN_SIGNED_EFFECT','FISHER_FIXED_EFFECT_RANK':'FISHER_FIXED_EFFECT_RANK'}
    n=0;bad={}
    for r in rows:
        if r['Density']!=.01 or r['Method'] not in mapping:continue
        prev=old[(r['Scenario'],r['Replicate'],mapping[r['Method']],r['Direction'])];n+=1
        for f in D.FIELDS:
            x,y=r[f],prev[f]
            if not (y=='' if x is None else y!='' and np.isclose(float(x),float(y),atol=1e-10,rtol=1e-9)):bad[f]=bad.get(f,0)+1
    return n,bad


def aggregate(rows):
    groups={}
    for r in rows:groups.setdefault((r['Scenario'],r['Method'],r['Direction'],r['Density']),[]).append(r)
    out=[]
    for (name,m,sign,density),g in groups.items():
        s=dict(Scenario=name,Method=m,Direction=sign,Density=density,Replicates=len(g))
        for k in ('Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Selected','Available','Shortfall','FP'):
            a=np.array([v[k] for v in g if v[k] is not None],float)
            s[k+'_N']=len(a);s[k+'_Mean']=float(a.mean()) if len(a) else None;s[k+'_SD']=float(a.std(ddof=1)) if len(a)>1 else None
        out.append(s)
    return out


def selftest():
    for name in F.SCENARIOS:
        rows=benchmark(name,1);require(len(rows)==42,'Grid inventory')
        for r in rows:
            require(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'] and r['Selected']<=r['Budget'],'Edge accounting')
            if name=='SPARSE_NULL':require(r['True_Edges']==0 and r['Signed_AP'] is None,'Null accounting')
        for method in set(r['Method'] for r in rows):
            for sign in (1,-1):
                g=sorted((r for r in rows if r['Method']==method and r['Direction']==sign),key=lambda r:r['Density'])
                require(g[0]['Selected']<=g[1]['Selected']<=g[2]['Selected'] and g[0]['TP']<=g[1]['TP']<=g[2]['TP'],'Nested edge budget test')
    print('PASS: seven scenario grid tests, penalty monotonicity, edge budget nesting, null and truth accounting',flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-development-only',action='store_true');p.add_argument('--self-test',action='store_true');args=p.parse_args();selftest()
    if args.self_test:return
    require(args.attest_development_only,'Development-only attestation required')
    base=PHASE/'Results'/'Step94';pack=base/'Step94A_Ablation_Review_Package.zip';require(not pack.exists(),'Preserve existing archive')
    old=verify(PHASE/'Results'/'Step93');F.verify(PHASE/'Results'/'Step93'/'Step93B_Extended_Benchmark_Review_Package.zip')
    print('PASS: DGCA archive, 10 hashes, 840 metric comparisons, 420 native audits and prior lineage',flush=True)
    out=base/('Step94A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter();rows=[]
    for name in F.SCENARIOS:
        for rep in range(1,31):rows.extend(benchmark(name,rep))
        print('COMPLETE',name,30,'replicates',flush=True)
    summary=aggregate(rows);require(len(rows)==8820 and len(summary)==294,'Grid inventory mismatch')
    n,bad=compare(rows,old);require(n==1680,'Replay inventory mismatch');require(not bad,'Replay discrepancies: '+str(bad))
    design='''# Step94A — Development ablation and density sensitivity\nFixed lambda grid 0, 0.5, 1, 1.5, 2 and per-sign edge-budget fractions 0.5%, 1%, 2% of all undirected gene pairs (36, 71, 143 edges). Compare the mean signed-effect and Fisher fixed-effect ranking baselines at each budget. Same Step93C simulations, seeds, paired jackknife and Louvain engine. Lambda=0 removes uncertainty penalty but retains directional agreement; comparison with mean signed effect changes both concordance and aggregation, not a pure direction-filter ablation. No zero padding; larger lambda can produce shortfalls. AP is budget-independent; null selections are descriptive and not FDR. Report all settings; do not choose a winning setting post hoc. Retain the original lambda=1 and 1% per-sign budget as the candidate for subsequent frozen evaluation, regardless of grid performance. No real expression or holdout access, no performance claim. Fresh independent simulations and explicit algorithm freeze remain pending. DGCA package comparison verified earlier; Fisher comparator here uses equivalent Python scores, not new R calls. MetaDCN not benchmarked.\n'''
    (out/'Step94A_Design.md').write_text(design,encoding='utf-8')
    B.write_csv(out/'Step94A_Replicate_Metrics.csv',rows);B.write_csv(out/'Step94A_Grid_Summary.csv',summary)
    files=['Step94A_Design.md','Step94A_Replicate_Metrics.csv','Step94A_Grid_Summary.csv']
    r=dict(status='COMPLETE_DEVELOPMENT_ABLATION_REVIEW_REQUIRED',scenarios=list(F.SCENARIOS),replicates=210,lambdas=LAMBDAS,densities=DENSITIES,budgets=[round(d*F.E) for d in DENSITIES],methods=7,rows=len(rows),summary_rows=len(summary),prior_rows_compared=n,prior_metric_mismatches=bad,prototype_lambda=1.,prototype_density=.01,step93d2_archive_sha256=DGCA_SHA,step93c_archive_sha256=D.ARCHIVE_SHA,script_sha256=A.sha(Path(__file__)),numpy_version=np.__version__,networkx_version=nx.__version__,runtime_seconds=time.perf_counter()-start,primary_cohort_used_for_tuning=False,holdout_accessed=False,real_expression_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,output_hashes={f:A.sha(out/f) for f in files})
    (out/'Step94A_Report.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for f in files+['Step94A_Report.json']:z.write(out/f,f)
    print(json.dumps(r,indent=2));print('UPLOAD:',pack)

if __name__=='__main__':main()
