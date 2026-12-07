"""Freeze development algorithm and independent evaluation. No new-cohort data access.
--attest-development-only freezes; --run-fresh-simulations uses the reviewed freeze.
"""
import argparse, datetime, json, zipfile, time
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B
import Step93A_Benchmark_Paired_Simulations as C
import Step93C_Fisher_Benchmark_And_Package_Preflight as F
import Step93D2_Benchmark_DGCA_Package as D
import Step94A_Ablation_And_Density_Sensitivity as G
PHASE=Path(__file__).resolve().parent.parent
require=A.require
FRESH_SEED=9403026
REPS=100
BOOT_SEED=9402027
BASELINES=('MEAN_SIGNED_EFFECT','FISHER_FIXED_EFFECT_RANK')
CANDIDATE='REPRODUCIBILITY_PENALIZED'
A94_SHA='fda1a2ea1039880cee205fc3374465055d3cb5b7b1a63e2de0705d85d29e58a4'
PROTOCOL='''# Step94B — Frozen algorithm and evaluation protocol v1

## Algorithm
Original 1,000 genes (canonical alphabetical order); no feature or edge selection based on GSE40419 or GSE140343. Two old paired cohorts: GSE19804 (60), GSE32863 (57). For each pair of genes, d_c = Pearson tumor minus Pearson adjacent-normal; SE_c = paired delete-one jackknife. For concordant nonzero d_c and finite SEs, w=max(0,min(|d_1|-SE_1,|d_2|-SE_2)); otherwise w=0. Lambda=1 fixed. Separate signs; rank by descending nonzero weight then canonical upper-triangle index; round(0.01 * number of undirected candidate edges) per sign; no padding. Weighted NetworkX Louvain resolution=1, seed=9202026; include singleton isolates. This is edge weighting plus an existing clustering engine, not a new Louvain optimizer. Neither weights nor fixed-budget selections are significance tests. Preserve original candidate regardless of prior grid performance.

## Independent simulation assessment (94C)
Reuse the seven fully specified Step93C scenario generators (including null) without parameter changes, with fresh SeedSequence([9403026, scenario index, replicate]) and 100 replicates per scenario (1..100). Each simulation is shared by the same ten Step93C methods, fixed 71 edges/sign (or fewer if unavailable); same truth labels and metrics. Primary descriptive contrast: candidate minus Fisher fixed-effect F1, equally weighted across six non-null scenarios, signs averaged within each replicate; additional prespecified contrast against mean signed effect. Secondary: AP and ARI_All using identical averaging, precision, recall, active-only ARI and budget shortfalls by scenario/sign. Paired stratified replicate bootstrap (2,000 draws, seed 9402027) percentile intervals for F1/AP/ARI_All contrasts, resampling whole replicates with both signs together within each scenario; descriptive simulation Monte Carlo uncertainty, not clinical or experiment-wide inference. Null: report number selected, any-selection fraction, and shortfalls (no FDR claim). Report all scenarios and all methods, including failures. No post-evaluation tuning, no fresh seed selection, no claim of general superiority based on this finite simulation suite. Prior and fresh replicates share generator families, not random realizations. Fisher scores use the DGCA-verified ranking approximation, not paired p-values. MetaDCN excluded because runtime and permutation diversity were not validated.

## Untouched cohort assessment (94D)
Only after Step94C and freeze archive review may GSE140343 expression be accessed. Metadata and provenance review first; require at least 40 unambiguous matched tumor/adjacent-normal pairs. Frozen reference graphs: original five Step92B methods plus Fisher fixed-effect built on the same old cohort matrices before holdout access, 4,995 edges/sign, same clustering. No GSE40419 tuning, no replacement of unavailable edges, no re-ranking, no holdout-based parameter or reference partition changes. GSE140343 is a separate study, not verified donor-level independence. RNA-seq FPKM from the original study; verify source hashes and sample identities. Use gene-level FPKM when uniquely identified; transform log2(FPKM+1). For multiple unambiguously supported distinct gene-level features mapping to one frozen gene, median of log values; do not combine gene and transcript rows. If only transcript-level records are available or feature identities ambiguous, stop for a technical mapping amendment before any differential-correlation calculation. Exact stable ID/current symbol mapping first, then unique documented historical aliases with stable-ID corroboration; ambiguous mappings unavailable. Freeze annotation release, supported-feature and pair maps before computing correlation differences. No data-dependent DEG/variability screening beyond nonfinite or constant expression technical exclusions. Require at least 80% of original genes and at least 80% of frozen selected edges testable for EACH method/sign; if not, report feasibility failure and coverage, not a comparative success. Same technically eligible gene set and paired samples across methods. Report all missing edges as untestable, not opposite direction.

Holdout primary descriptive metric: fraction of original 4,995 selected edges/sign whose holdout Pearson difference has the frozen direction; separately report testable denominator and its direction fraction; report signed mean holdout d on testable selected edges (and actual denominators), median, zero/opposite counts. Contrast candidate with Fisher fixed-effect and mean signed effect, signs equally weighted. No significance or calibrated cutoffs transferred from Step87, no patient-level inference from dependent edges. Module secondary metric: frozen non-singleton communities with >=5 eligible genes and >=80% membership coverage; report coverage and within-module mean sign-aligned holdout differential Pearson correlation across all testable member pairs; no holdout re-clustering or preservation p-values. Compare summaries descriptively, not as ground-truth recovery. Report all other frozen reference methods, all module failures, and coverage. Protein data from the same patients are not independent validation. No holdout access for algorithm fitting, no iteration after outcomes, and no performance claim without reporting negative results and these limitations.
'''

def read_archive(path, expected, report):
    require(A.sha(path)==expected,'Archive hash mismatch: '+path.name)
    with zipfile.ZipFile(path) as z:
        require(len(set(z.namelist()))==len(z.namelist()),'Duplicate member')
        r=json.loads(z.read(report));require(set(z.namelist())==set(r['output_hashes'])|{report},'Archive inventory mismatch')
        files={n:z.read(n) for n in r['output_hashes']}
        for n,b in files.items():require(A.digest(b)==r['output_hashes'][n],'Output hash mismatch '+n)
    return r,files

def audit(a94, c93, d93, b92):
    r,f=read_archive(a94,A94_SHA,'Step94A_Report.json')
    require(A.sha(Path(G.__file__))==r['script_sha256'],'Step94A script mismatch')
    require(A.sha(c93)==r['step93c_archive_sha256'] and A.sha(d93)==r['step93d2_archive_sha256'],'Upstream hash mismatch')
    oldr,oldf=read_archive(c93,r['step93c_archive_sha256'],'Step93C_Report.json')
    dr,df=read_archive(d93,r['step93d2_archive_sha256'],'Step93D2_Report.json')
    br,bf=read_archive(b92,'66dd7047d1b533e0d5aea40a8db35871d416f8a34198db803aa1b1a278c0af9b','Step92B_Report.json')
    for rr in (r,oldr,dr,br):
        require(all(rr[k] is False for k in ('primary_cohort_used_for_tuning','holdout_accessed','algorithm_frozen','performance_claim_authorized')),'Firewall violation')
    require(r['prototype_lambda']==1 and r['prototype_density']==.01 and r['prior_rows_compared']==1680 and not r['prior_metric_mismatches'],'Unexpected configuration')
    require(A.sha(Path(F.__file__))==oldr['script_sha256'] and A.sha(Path(D.__file__))==dr['script_sha256'] and A.sha(Path(B.__file__))==br['script_sha256'],'Script lineage mismatch')
    rs=A.rows(f['Step94A_Replicate_Metrics.csv']); ss=A.rows(f['Step94A_Grid_Summary.csv'])
    numeric=set(rs[0])-{'Scenario','Method'}
    rows=[{k:(None if v=='' else float(v)) if k in numeric else v for k,v in x.items()} for x in rs]
    keys={(v['Scenario'],v['Replicate'],v['Method'],v['Direction'],v['Density']) for v in rows}
    target={(s,i,m,d,q) for s in F.SCENARIOS for i in range(1,31) for m in ['PENALTY_'+str(l) for l in G.LAMBDAS]+list(BASELINES) for d in (1,-1) for q in G.DENSITIES}
    require(len(rows)==8820 and keys==target,'Grid identity mismatch')
    for v in rows:
        require(v['TP']+v['FP']==v['Selected'] and v['TP']+v['FN']==v['True_Edges'] and v['Budget']-v['Selected']==v['Shortfall'] and v['Selected']<=v['Available'],'Edge accounting mismatch')
    old={(v['Scenario'],int(v['Replicate']),v['Method'],int(v['Direction'])):v for v in A.rows(oldf['Step93C_Replicate_Metrics.csv'])}
    require(G.compare(rows,old)==(1680,{}),'Prior metric comparison failed')
    actual=G.aggregate(rows); sm={(v['Scenario'],v['Method'],int(v['Direction']),float(v['Density'])):v for v in ss}
    require(len(actual)==len(ss)==len(sm)==294,'Summary inventory mismatch')
    for v in actual:
        x=sm[v['Scenario'],v['Method'],v['Direction'],v['Density']]
        for k,t in v.items():
            if k in ('Scenario','Method'):require(t==x[k],'Summary identity mismatch')
            else:require((x[k]=='' if t is None else x[k]!='' and np.isclose(t,float(x[k]),atol=1e-10,rtol=1e-9)),'Summary mismatch '+k)
    print('PASS: 20 output hashes across four archives; 8820 grid records, 294 summaries, 1680 prior comparisons',flush=True)
    return br,bf

def fisher_real(genes,data):
    idx=np.triu_indices(len(genes),1); fs=[];delta=[]
    for c in A.COHORTS:
        x,y=data[c]; r=np.corrcoef(x)[idx];t=np.corrcoef(y)[idx]
        require(np.isfinite(r).all() and np.isfinite(t).all(),'Invalid development correlation')
        fs.extend((np.arctanh(np.clip(t,-.99,.99))-np.arctanh(np.clip(r,-.99,.99)),2/(x.shape[1]-3)));delta.append(t-r)
    sg,w=F.fisher_methods(*fs)['FISHER_FIXED_EFFECT_RANK'];edges=[];assignments=[];summaries=[]
    for d in (1,-1):
        chosen,available=B.select(sg,w,d,round(.01*len(idx[0])));labels,s=B.partition(len(genes),*idx,w,chosen)
        summaries.append(dict(Method='FISHER_FIXED_EFFECT_RANK',Direction=d,Target_Edges=round(.01*len(idx[0])),Available_Edges=available,Shortfall=round(.01*len(idx[0]))-len(chosen),**s))
        for k,g in enumerate(genes):assignments.append(dict(Method='FISHER_FIXED_EFFECT_RANK',Direction=d,Gene=g,Community=int(labels[k])))
        for rank,k in enumerate(chosen,1):edges.append(dict(Method='FISHER_FIXED_EFFECT_RANK',Direction=d,Rank=rank,Gene_A=genes[idx[0][k]],Gene_B=genes[idx[1][k]],Weight=float(w[k]),Delta_GSE19804=float(delta[0][k]),Delta_GSE32863=float(delta[1][k])))
    return edges,assignments,summaries

def fresh(name,rep,seed=FRESH_SEED):
    topology,n1,n2,e1,e2,coupling,heavy,nuisance=F.SCENARIOS[name]
    rng=np.random.default_rng(np.random.SeedSequence([seed,list(F.SCENARIOS).index(name),rep]));est=[];fs=[];truth=[]
    for c,n,effect in ((0,n1,e1),(1,n2,e2)):
        cn,ct=F.population(topology,effect,c,nuisance);x,y=F.sample(cn,ct,n,coupling,heavy,rng)
        truth.append((ct-cn)[F.IDX]);est.extend(A.paired_delta_jackknife(x,y));fs.extend(F.fisher(x,y))
    methods=F.methods(*est);methods.update(F.fisher_methods(*fs));out=[]
    for m,(sg,w) in methods.items():
        for d in (1,-1):
            true=(d*truth[0]>1e-12)&(d*truth[1]>1e-12);nt=int(true.sum());chosen,available=B.select(sg,w,d,F.BUDGET);pred,s=B.partition(F.N,*F.IDX,w,chosen)
            tp=int(true[chosen].sum());fp=len(chosen)-tp;fn=nt-tp
            active=np.zeros(F.N,bool);active[F.IDX[0][true]]=True;active[F.IDX[1][true]]=True;labels=np.arange(F.N)+F.N;labels[active]=F.LABELS[active]
            ari,mp,mr=C.pair_metrics(labels,pred);aa=C.pair_metrics(labels[active],pred[active])[0] if active.sum()>1 else None
            out.append(dict(Scenario=name,Replicate=rep,Method=m,Direction=d,True_Edges=nt,Budget=F.BUDGET,Available=available,Selected=len(chosen),Shortfall=F.BUDGET-len(chosen),TP=tp,FP=fp,FN=fn,Precision=C.ratio(tp,len(chosen)),Recall=C.ratio(tp,nt),F1=C.ratio(2*tp,2*tp+fp+fn),Signed_AP=C.ap_tied(true,np.where(sg==d,w,0.)),Module_ARI_All=ari,Module_ARI_Active=aa,Module_Pair_Precision=mp,Module_Pair_Recall=mr,Isolates=s['Isolated_Nodes'],Nontrivial_Communities=s['Communities_Size_GE2']))
    require(len(out)==20,'Unexpected method count');return out

def contrast(rows,reps):
    by={(r['Scenario'],r['Replicate'],r['Method'],r['Direction']):r for r in rows};out=[];rng=np.random.default_rng(BOOT_SEED)
    names=[s for s in F.SCENARIOS if s!='SPARSE_NULL'];draw=rng.integers(0,reps,size=(2000,len(names),reps))
    for baseline in BASELINES:
        for metric in ('F1','Signed_AP','Module_ARI_All'):
            vals=np.array([[np.mean([by[s,i,CANDIDATE,d][metric]-by[s,i,baseline,d][metric] for d in (1,-1)]) for i in range(1,reps+1)] for s in names]);require(np.isfinite(vals).all(),'Undefined contrast')
            boot=vals[np.arange(len(names))[None,:,None],draw].mean(axis=(1,2));lo,hi=np.quantile(boot,[.025,.975])
            out.append(dict(Baseline=baseline,Metric=metric,Mean_Difference=float(vals.mean()),Descriptive_Bootstrap_Lower=float(lo),Descriptive_Bootstrap_Upper=float(hi),Replicates_Per_Scenario=reps,Scenarios=len(names)))
    return out

def summarize(rows):
    groups={}
    for r in rows:groups.setdefault((r['Scenario'],r['Method'],r['Direction']),[]).append(r)
    out=[]
    for (s,m,d),g in groups.items():
        v=dict(Scenario=s,Method=m,Direction=d,Replicates=len(g),Any_Selection_Fraction=float(np.mean([x['Selected']>0 for x in g])))
        for k in ('Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Selected','Shortfall','FP'):
            x=np.array([r[k] for r in g if r[k] is not None]);v[k+'_N']=len(x);v[k+'_Mean']=float(x.mean()) if len(x) else None;v[k+'_SD']=float(x.std(ddof=1)) if len(x)>1 else None
        out.append(v)
    return out

def selftest():
    rows=[]
    for s in F.SCENARIOS:rows.extend(fresh(s,1,seed=9499999))
    require(len(rows)==140 and len(summarize(rows))==140 and len(contrast(rows,1))==6,'Smoke test inventory')
    for r in rows:require(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'],'Truth accounting')
    rng=np.random.default_rng(27);data={c:(rng.normal(size=(30,n)),rng.normal(size=(30,n))) for c,n in A.COHORTS.items()};e,a,s=fisher_real([f'G{i:03}' for i in range(30)],data);require(len(a)==60 and len(s)==2 and len(e)<=8,'Fisher freeze smoke test')
    print('PASS: fresh-seed seven-scenario smoke tests, paired contrasts, Fisher graph construction',flush=True)

def code_hashes():
    import Step93B_Benchmark_Extended_Topologies as E
    return {Path(m.__file__).name:A.sha(Path(m.__file__)) for m in (A,B,C,D,E,F,G)}|{Path(__file__).name:A.sha(Path(__file__))}

def package(out,pack,report_name,report):
    report['output_hashes']={p.name:A.sha(p) for p in sorted(out.iterdir())}
    (out/report_name).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack)

def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-development-only',action='store_true');p.add_argument('--self-test',action='store_true');p.add_argument('--audit-upload-directory');p.add_argument('--run-fresh-simulations',action='store_true');p.add_argument('--reviewed-freeze-sha');args=p.parse_args()
    if args.self_test:selftest();return
    base=PHASE/'Results/Step94'; b93=PHASE/'Results/Step93';b92=PHASE/'Results/Step92'; freeze=base/'Step94B_Algorithm_Freeze_Review_Package.zip'
    if args.audit_upload_directory:
        q=Path(args.audit_upload_directory);audit(q/'Step94A_Ablation_Review_Package.zip',q/'Step93C_Fisher_Benchmark_Review_Package.zip',q/'Step93D2_DGCA_Package_Benchmark_Review_Package.zip',q/'Step92B_Community_Review_Package.zip');return
    require(args.attest_development_only,'Development-only attestation required')
    if args.run_fresh_simulations:
        require(args.reviewed_freeze_sha and len(args.reviewed_freeze_sha)==64,'Reviewed freeze SHA required')
        r,f=read_archive(freeze,args.reviewed_freeze_sha,'Step94B_Report.json')
        require(r['algorithm_frozen'] and not r['holdout_accessed'] and r['code_hashes']==code_hashes() and f['Step94B_Frozen_Protocol.md'].decode()==PROTOCOL,'Frozen configuration differs')
        require(np.__version__==r['numpy_version'] and nx.__version__==r['networkx_version'],'Environment changed')
        pack=base/'Step94C_Fresh_Simulation_Review_Package.zip';require(not pack.exists(),'Preserve earlier archive');out=base/('Step94C_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
        rows=[]
        for name in F.SCENARIOS:
            for i in range(1,REPS+1):rows.extend(fresh(name,i))
            print('COMPLETE',name,REPS,flush=True)
        require(len(rows)==14000,'Fresh record count mismatch');B.write_csv(out/'Step94C_Replicate_Metrics.csv',rows);B.write_csv(out/'Step94C_Scenario_Summary.csv',summarize(rows));B.write_csv(out/'Step94C_Paired_Contrasts.csv',contrast(rows,REPS))
        package(out,pack,'Step94C_Report.json',dict(status='COMPLETE_FRESH_SIMULATION_REVIEW_REQUIRED',freeze_sha256=A.sha(freeze),replicates=700,rows=len(rows),seed=FRESH_SEED,algorithm_frozen=True,holdout_accessed=False,primary_cohort_used_for_tuning=False,real_expression_accessed=False,performance_claim_authorized=False,code_hashes=code_hashes()));return
    require(not freeze.exists(),'Preserve original freeze');selftest()
    br,bf=audit(base/'Step94A_Ablation_Review_Package.zip',b93/'Step93C_Fisher_Benchmark_Review_Package.zip',b93/'Step93D2_DGCA_Package_Benchmark_Review_Package.zip',b92/'Step92B_Community_Review_Package.zip')
    ar=B.verify_archive(b92/'Step92A_Development_Review_Package.zip');old=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip';meta=PHASE.parent/'phase 11/Results/Step84_Final_Review_Package.zip'
    complete,_=A.old_pair_metadata(meta);genes,data,used=A.load_dev(old,complete);require(used==ar['source_member_hashes'],'Development source member mismatch')
    e,ass,s=fisher_real(genes,data);require(len(e)==9990 and len(ass)==2000,'Fisher budget shortfall; stop and document before holdout')
    # Preserve the five previously frozen partitions exactly, add Fisher only.
    oldedges=A.rows(bf['Step92B_Selected_Edges.csv']);oldassign=A.rows(bf['Step92B_Community_Assignments.csv']);oldsummary=A.rows(bf['Step92B_Graph_Summary.csv'])
    require(len(oldedges)==49950 and len(oldassign)==10000 and {v['Gene'] for v in oldassign}==set(genes),'Reference graph inventory')
    out=base/('Step94B_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    (out/'Step94B_Frozen_Protocol.md').write_bytes(PROTOCOL.encode());B.write_csv(out/'Step94B_Frozen_Genes.csv',[{'Gene':g} for g in genes]);B.write_csv(out/'Step94B_Frozen_Edges.csv',oldedges+e);B.write_csv(out/'Step94B_Frozen_Communities.csv',oldassign+ass);B.write_csv(out/'Step94B_Frozen_Graph_Summary.csv',oldsummary+s)
    report=dict(status='ALGORITHM_AND_EVALUATION_PROTOCOL_FROZEN_REVIEW_REQUIRED',algorithm_frozen=True,lambda_value=1.,density_per_sign=.01,genes=len(genes),reference_methods=6,reference_graphs=12,selected_edge_records=len(oldedges)+len(e),community_records=len(oldassign)+len(ass),fresh_simulation_seed=FRESH_SEED,fresh_replicates_per_scenario=REPS,holdout='GSE140343',holdout_accessed=False,holdout_access_authorized=False,primary_cohort_used_for_tuning=False,performance_claim_authorized=False,source_archive_sha256=A.ARCHIVE_SHA,step94a_archive_sha256=A94_SHA,step92b_archive_sha256=A.sha(b92/'Step92B_Community_Review_Package.zip'),code_hashes=code_hashes(),numpy_version=np.__version__,networkx_version=nx.__version__)
    package(out,freeze,'Step94B_Report.json',report)
if __name__=='__main__':main()
