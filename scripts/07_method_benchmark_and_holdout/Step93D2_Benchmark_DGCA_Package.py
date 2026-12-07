"""Actual DGCA edge-score benchmark on existing development simulations only.
No native p-values, no MetaDCN patch, no real expression or holdout access.
Requires previous Phase 13 scripts, Rscript and DGCA 1.0.3.
"""
import argparse, csv, datetime, json, os, shutil, subprocess, tempfile, time, zipfile
from pathlib import Path
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as A
import Step92B_Construct_Reproducibility_Communities as B
import Step93A_Benchmark_Paired_Simulations as C
import Step93C_Fisher_Benchmark_And_Package_Preflight as F

PHASE=Path(__file__).resolve().parent.parent
BASE=PHASE/'Results'/'Step93'
require=A.require
ARCHIVE_SHA='692e44306e3485ff21c766769b43e3ec3198bad2636e43fd7893f2e6023ed33d'
SCRIPT_SHA='a36a41dfeaa68e5ce8c1581d5fe1436924173e553856a57396f2d131d5ab6b23'
PREFLIGHT_SHA='fa1fa6403d437f7477ce2e36ca5fbcb2d679202846472b2e7a3f2e2f018fc363'
R_CODE=r'''
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, as.character(packageVersion('DGCA'))=='1.0.3')
folder <- args[1]
manifest <- read.csv(file.path(folder,'manifest.csv'),stringsAsFactors=FALSE)
writeLines(capture.output(sessionInfo()),file.path(folder,'R_SessionInfo.txt'))
writeLines(c(paste('DGCA',as.character(packageVersion('DGCA'))),
             paste('R',as.character(getRversion())),
             paste('RemoteSha',paste(packageDescription('DGCA')$RemoteSha,collapse=''))),file.path(folder,'R_Versions.txt'))
for (k in seq_len(nrow(manifest))) {
  id <- manifest$ID[k]; n <- manifest$Pairs[k]
  x <- as.matrix(read.csv(file.path(folder,paste0(id,'.csv')),header=FALSE,check.names=FALSE))
  p <- nrow(x); stopifnot(p==120L,ncol(x)==2*n,all(is.finite(x)))
  genes <- sprintf('SIM%03d',seq_len(p)); rownames(x) <- genes; colnames(x) <- sprintf('S%03d',seq_len(2*n))
  des <- cbind(Normal=rep(c(1L,0L),each=n),Tumor=rep(c(0L,1L),each=n)); rownames(des) <- colnames(x)
  d <- DGCA::ddcorAll(inputMat=x,design=des,compare=c('Normal','Tumor'),corrType='pearson',nPairs='all',adjust='none',nPerms=0L,classify=FALSE,heatmapPlot=FALSE,verbose=FALSE,plotFdr=FALSE)
  needed <- c('Gene1','Gene2','Normal_cor','Tumor_cor','zScoreDiff')
  stopifnot(is.data.frame(d),nrow(d)==choose(p,2),all(needed %in% names(d)))
  i <- match(as.character(d$Gene1),genes); j <- match(as.character(d$Gene2),genes)
  stopifnot(!anyNA(i),!anyNA(j),all(i!=j))
  lo <- pmin(i,j); hi <- pmax(i,j); key <- lo*p+hi
  stopifnot(length(unique(key))==choose(p,2))
  # Canonical row-major upper-triangle order matches NumPy triu_indices.
  o <- order(key); target <- sort(as.vector(outer(seq_len(p),seq_len(p),function(i,j) ifelse(i<j,i*p+j,NA))),na.last=NA)
  stopifnot(identical(as.numeric(key[o]),as.numeric(target)))
  m <- as.matrix(d[o,c('Normal_cor','Tumor_cor','zScoreDiff')]); stopifnot(all(is.finite(m)))
  con <- file(file.path(folder,paste0(id,'.bin')),'wb'); writeBin(as.double(m),con,size=8L,endian='little'); close(con)
  if(k%%60L==0L || k==nrow(manifest)) {cat('DGCA cohorts complete:',k,'/',nrow(manifest),'\n');flush.console()}
}
'''

def verify_archive(path):
    require(A.sha(path)==ARCHIVE_SHA,'Step93C archive hash mismatch')
    require(A.sha(Path(F.__file__))==SCRIPT_SHA,'Step93C script hash mismatch')
    with zipfile.ZipFile(path) as z:
        r=json.loads(z.read('Step93C_Report.json'))
        require(set(z.namelist())==set(r['output_hashes'])|{'Step93C_Report.json'},'Unexpected archive inventory')
        for n,h in r['output_hashes'].items():require(A.digest(z.read(n))==h,'Hash mismatch '+n)
        rows=A.rows(z.read('Step93C_Replicate_Metrics.csv'))
    require(r['replicate_rows']==4200 and len(rows)==4200,'Previous replicate inventory')
    require(all(r[k] is False for k in ('primary_cohort_used_for_tuning','holdout_accessed','real_expression_accessed','algorithm_frozen','performance_claim_authorized')),'Prior firewall flags invalid')
    old={(r['Scenario'],int(r['Replicate']),r['Method'],int(r['Direction'])):r for r in rows}
    require(len(old)==4200,'Duplicate old records')
    return old

def verify_preflight():
    require(A.sha(PHASE/'Scripts'/'Step93D1_Published_Package_Runtime_Preflight_v2.R')==PREFLIGHT_SHA,'Preflight script hash mismatch')
    files=sorted(BASE.glob('Step93D1_v2_Run_*/Step93D1_v2_Runtime_Status.csv'))
    require(bool(files),'Missing corrected runtime status')
    path=files[-1]; rows=A.rows(path.read_bytes()); status={r['Stage']:r for r in rows}
    for k in ('DGCA','DGCA_COHORT_1','DGCA_COHORT_2','MetaDCN_GeneNet','MetaDCN_Permutation_Diversity_Check','igraph_Explicit_Name_Argument'):
        require(status[k]['Status']=='PASS','Preflight failed '+k)
    require(status['DGCA']['Detail']=='1.0.3' and status['MetaDCN_Permutation_Independence']['Status']=='WARNING' and status['igraph_Legacy_Argument']['Status']=='ERROR','Unexpected runtime decision')
    p=path.parent/'Permutation_Diversity.csv'; d=A.rows(p.read_bytes())
    require(len(d)==1 and int(d[0]['Permutations'])==4 and int(d[0]['Distinct_Adjacency_Lists'])==1,'Permutation diagnostic mismatch')
    return path,p

def generate(name,rep):
    topology,n1,n2,e1,e2,coupling,heavy,nuisance=F.SCENARIOS[name]
    rng=np.random.default_rng(np.random.SeedSequence([F.SEED,list(F.SCENARIOS).index(name),rep]))
    out=[]
    for c,n,effect in ((0,n1,e1),(1,n2,e2)):
        cn,ct=F.population(topology,effect,c,nuisance)
        x,y=F.sample(cn,ct,n,coupling,heavy,rng)
        out.append((x,y,(ct-cn)[F.IDX]))
    return out

def check_native(x,y,m):
    require(m.shape==(F.E,3) and np.isfinite(m).all(),'Invalid package output')
    rn=np.corrcoef(x)[F.IDX];rt=np.corrcoef(y)[F.IDX]
    f,v=F.fisher(x,y)
    err_cor=float(max(np.max(abs(m[:,0]-rn)),np.max(abs(m[:,1]-rt))))
    err_z=float(np.max(abs(m[:,2]-f/np.sqrt(v))))
    require(err_cor<1e-8 and err_z<1e-7,'DGCA native scores disagree with independent calculation')
    return m[:,2]*np.sqrt(v),v,err_cor,err_z

def evaluate(name,rep,method,sg,w,t1,t2,n1,n2,reference):
    out=[]
    for sign in (1,-1):
        start=time.perf_counter();true=(sign*t1>1e-12)&(sign*t2>1e-12)
        chosen,_=B.select(sg,w,sign,F.BUDGET);pred,s=B.partition(F.N,*F.IDX,w,chosen)
        refchosen,_=B.select(*reference,sign,F.BUDGET)
        tp=int(true[chosen].sum());fp=len(chosen)-tp;nt=int(true.sum());fn=nt-tp
        active=np.zeros(F.N,bool);active[F.IDX[0][true]]=True;active[F.IDX[1][true]]=True
        labels=np.arange(F.N)+F.N;labels[active]=F.LABELS[active]
        ari,mp,mr=C.pair_metrics(labels,pred);aa=C.pair_metrics(labels[active],pred[active])[0] if active.sum()>1 else None
        out.append(dict(Scenario=name,Replicate=rep,Method=method,Direction=sign,N1=n1,N2=n2,True_Edges=nt,Budget=F.BUDGET,Selected=len(chosen),Shortfall=F.BUDGET-len(chosen),TP=tp,FP=fp,FN=fn,Precision=C.ratio(tp,len(chosen)),Recall=C.ratio(tp,nt),F1=C.ratio(2*tp,2*tp+fp+fn),Budget_Recall_Ceiling=C.ratio(min(F.BUDGET,nt),nt),Signed_AP=C.ap_tied(true,np.where(sg==sign,w,0.)),Module_ARI_All=ari,Module_ARI_Active=aa,Module_Pair_Precision=mp,Module_Pair_Recall=mr,Isolates=s['Isolated_Nodes'],Nontrivial_Communities=s['Communities_Size_GE2'],Shared_Estimation_Seconds=None,Selection_Clustering_Metrics_Seconds=time.perf_counter()-start,Selected_Intersection=len(np.intersect1d(chosen,refchosen)),Reference_Selected=len(refchosen)))
    return out

FIELDS=('True_Edges','Selected','Shortfall','TP','FP','FN','Precision','Recall','F1','Budget_Recall_Ceiling','Signed_AP','Module_ARI_All','Module_ARI_Active','Module_Pair_Precision','Module_Pair_Recall','Isolates','Nontrivial_Communities')

def compare(rows,old):
    bad={}; diffs=[]
    for r in rows:
        prev=old[(r['Scenario'],r['Replicate'],r['Method'].replace('DGCA_','FISHER_',1),r['Direction'])]
        for f in FIELDS:
            x,y=r[f],prev[f]
            match=(y=='' if x is None else y!='' and np.isclose(float(x),float(y),atol=1e-10,rtol=1e-9))
            if not match:
                bad[f]=bad.get(f,0)+1
                diffs.append(dict(Scenario=r['Scenario'],Replicate=r['Replicate'],Method=r['Method'],Direction=r['Direction'],Field=f,Package_Value=x,Prior_Value=y))
    return bad,diffs

def selftest():
    cases=0
    for name in F.SCENARIOS:
        data=generate(name,1); fs=[];refs=[]
        for x,y,t in data:
            f,v=F.fisher(x,y); mock=np.column_stack((np.corrcoef(x)[F.IDX],np.corrcoef(y)[F.IDX],f/np.sqrt(v)))
            ff,vv,er,ez=check_native(x,y,mock);fs.extend((ff,vv));refs.extend((f,v));cases+=1
        for m,(sg,w) in F.fisher_methods(*fs).items():
            ref=F.fisher_methods(*refs)[m]
            rows=evaluate(name,1,'DGCA_'+m[7:],sg,w,data[0][2],data[1][2],data[0][0].shape[1],data[1][0].shape[1],ref)
            require(len(rows)==2 and all(r['TP']+r['FP']==r['Selected'] and r['TP']+r['FN']==r['True_Edges'] and r['Selected_Intersection']==r['Selected'] for r in rows),'Synthetic metric/selection test failed')
    print('PASS: Python bridge mock-score tests on',cases,'synthetic cohorts; actual R execution not tested by this self-test',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-development-only',action='store_true');p.add_argument('--self-test',action='store_true');p.add_argument('--rscript');args=p.parse_args()
    selftest()
    if args.self_test:return
    require(args.attest_development_only,'Development-only attestation required')
    pack=BASE/'Step93D2_DGCA_Package_Benchmark_Review_Package.zip';require(not pack.exists(),'Preserve existing archive')
    old=verify_archive(BASE/'Step93C_Fisher_Benchmark_Review_Package.zip');F.verify(BASE/'Step93B_Extended_Benchmark_Review_Package.zip');pre,perm=verify_preflight()
    print('PASS: previous simulation archives, source scripts and corrected runtime diagnostic',flush=True)
    rscript=args.rscript or shutil.which('Rscript')
    if not rscript and os.name=='nt':rscript=str(Path(os.environ.get('ProgramFiles',r'C:\Program Files'))/'R'/'R-4.6.2'/'bin'/'Rscript.exe')
    require(rscript and Path(rscript).is_file(),'Specify --rscript with full path')
    out=BASE/('Step93D2_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(pre,out/'Prior_Runtime_Status.csv');shutil.copyfile(perm,out/'Prior_Permutation_Diversity.csv')
    rows=[];audits=[];start=time.perf_counter()
    with tempfile.TemporaryDirectory(prefix='DGCA_synthetic_',dir=out) as folder:
        tmp=Path(folder);manifest=[];jobs=[]
        for name in F.SCENARIOS:
            for rep in range(1,F.REPS+1):
                jobs.append((name,rep));data=generate(name,rep)
                for c,(x,y,t) in enumerate(data,1):
                    ident=f'S{len(jobs):03d}_C{c}';manifest.append(dict(ID=ident,Pairs=x.shape[1]))
                    np.savetxt(tmp/(ident+'.csv'),np.concatenate((x,y),axis=1),delimiter=',',fmt='%.17g')
        B.write_csv(tmp/'manifest.csv',manifest);(tmp/'DGCA_Bridge.R').write_text(R_CODE,encoding='utf-8');shutil.copyfile(tmp/'DGCA_Bridge.R',out/'DGCA_Bridge.R')
        print('RUN: actual DGCA on',len(manifest),'synthetic cohort matrices',flush=True)
        # Stream package messages and preserve the log even if the package fails.
        with (out/'DGCA_Run.log').open('w',encoding='utf-8') as log:
            q=subprocess.Popen([rscript,'--vanilla',str(tmp/'DGCA_Bridge.R'),str(tmp)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace')
            for line in q.stdout:
                log.write(line);log.flush()
                if 'DGCA cohorts complete:' in line:print(line.rstrip(),flush=True)
            rc=q.wait()
        require(rc==0,'R package benchmark failed; inspect '+str(out/'DGCA_Run.log'))
        for n in ('R_SessionInfo.txt','R_Versions.txt'):shutil.copyfile(tmp/n,out/n)
        for idx,(name,rep) in enumerate(jobs,1):
            data=generate(name,rep);fs=[];refs=[]
            for c,(x,y,t) in enumerate(data,1):
                ident=f'S{idx:03d}_C{c}';raw=np.fromfile(tmp/(ident+'.bin'),dtype='<f8');require(raw.size==3*F.E,'Native binary length mismatch')
                ff,v,er,ez=check_native(x,y,raw.reshape(3,F.E).T);fs.extend((ff,v));refs.extend(F.fisher(x,y))
                audits.append(dict(Scenario=name,Replicate=rep,Cohort=c,Pairs=x.shape[1],Gene_Pairs=F.E,Pearson_Max_Error=er,Fisher_Max_Error=ez))
            ref=F.fisher_methods(*refs)
            for m,(sg,w) in F.fisher_methods(*fs).items():
                rows.extend(evaluate(name,rep,'DGCA_'+m[7:],sg,w,data[0][2],data[1][2],data[0][0].shape[1],data[1][0].shape[1],ref[m]))
    require(len(rows)==840 and len(audits)==420,'Incomplete DGCA benchmark')
    bad,diffs=compare(rows,old);summary=F.aggregate(rows);require(len(summary)==28,'Summary count')
    B.write_csv(out/'Step93D2_DGCA_Replicate_Metrics.csv',rows);B.write_csv(out/'Step93D2_DGCA_Scenario_Summary.csv',summary);B.write_csv(out/'Step93D2_Native_Score_Audit.csv',audits)
    if diffs:B.write_csv(out/'Step93D2_Prior_Metric_Discrepancies.csv',diffs)
    (out/'Step93D2_Design.md').write_text('''# Actual DGCA package score benchmark\nDGCA 1.0.3 ddcorAll, Pearson, nPerms=0, no adjustment or classification for ranking. Native zScoreDiff converted back to Fisher change using sqrt(2/(n-3)); combine across cohorts with the same two fixed Step93C ranking rules, same edge budget and weighted Louvain. Native scores independently checked against all 420 cohort correlation matrices. This is actual package edge scoring plus custom cross-cohort aggregation and clustering, NOT native DGCA module analysis, paired inference or an independent simulation benchmark. Same Step93C seeds; do not count as additional independent evidence. Floating-point ties or clustering differences are reported, not suppressed. MetaDCN excluded because runtime diagnostics found identical adjacency outputs and a legacy igraph incompatibility; no package patch or native FDR interpretation. No real expression or holdout access. No algorithm superiority claim.\n''',encoding='utf-8')
    files=sorted(p.name for p in out.iterdir() if p.is_file());r=dict(status='COMPLETE_DGCA_PACKAGE_SCORE_BENCHMARK_REVIEW_REQUIRED',replicates=210,cohort_calls=420,gene_pairs_per_call=F.E,benchmark_rows=len(rows),summary_rows=len(summary),max_pearson_error=max(x['Pearson_Max_Error'] for x in audits),max_fisher_error=max(x['Fisher_Max_Error'] for x in audits),prior_rows_compared=len(rows),fields_compared=len(FIELDS),metric_mismatches_by_field=bad,selection_set_mismatches=sum(x['Selected_Intersection']!=x['Selected'] or x['Reference_Selected']!=x['Selected'] for x in rows),metadcn_status='EXCLUDED_RUNTIME_AND_PERMUTATION_LIMITATIONS',dgca_package_edge_scoring_completed=True,native_dgca_module_benchmark_completed=False,native_p_values_used=False,independent_simulation_benchmark=False,primary_cohort_used_for_tuning=False,holdout_accessed=False,real_expression_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,step93c_archive_sha256=ARCHIVE_SHA,script_sha256=A.sha(Path(__file__)),preflight_script_sha256=PREFLIGHT_SHA,numpy_version=np.__version__,networkx_version=nx.__version__,runtime_seconds=time.perf_counter()-start,output_hashes={n:A.sha(out/n) for n in files})
    (out/'Step93D2_Report.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for n in files+['Step93D2_Report.json']:z.write(out/n,n)
    print(json.dumps(r,indent=2));print('UPLOAD:',pack)

if __name__=='__main__':main()
