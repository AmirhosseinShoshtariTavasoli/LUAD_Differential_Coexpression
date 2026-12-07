"""Archive-only final Step94 audit. No expression access or algorithm tuning."""
import argparse, csv, datetime, hashlib, io, json, math, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

PHASE = Path(__file__).resolve().parent.parent
LOCKS = {
 'Step94A_Ablation_Review_Package.zip': 'fda1a2ea1039880cee205fc3374465055d3cb5b7b1a63e2de0705d85d29e58a4',
 'Step94B_Algorithm_Freeze_Review_Package.zip': '342f4dde7c6d595e491f59b335d16e0efe566761b6c69dc67dc1ad42ccba6ad9',
 'Step94C_Fresh_Simulation_Review_Package.zip': '5642c5e37f694026fdcd56d40f624814595a39a78a759a8f44e2a4517e4530dc',
 'Step94D1_Holdout_Metadata_Review_Package.zip': 'b160826e54b3d8c4a1a5e995c9cd675a24874694e744ba71697730d68f60f9cb',
 'Step94D2_Holdout_Schema_Review_Package.zip': '3db32b8e7301e65f91f199f8c125978b644a89896f8b2364caa5bb305e021b5e',
 'Step94D3A_Uniform_Source_Preflight_Review_Package.zip': 'da16472f51d478243a7c2c2ae0465be3965f81f0f596d9405886bcefbfa772f9',
 'Step94D3B_Uniform_Mapping_Review_Package.zip': '0998b06f9b96d5a90fe4439a1d9433d31c093dc972f5312e8b173e627d674f8a',
 'Step94D3C_Holdout_QC_Review_Package.zip': 'e5fc5c92780924b4d9de53b33c38505acde9f5bb78db2d4a599012ba80279d74',
 'Step94D4_Holdout_Evaluation_Review_Package.zip': '0859662967a3e414ecd0fd4f14dafd37324eee46238df2618c6c4e3b203dc54c',
}
CAND='REPRODUCIBILITY_PENALIZED'; FISH='FISHER_FIXED_EFFECT_RANK'; MEAN='MEAN_SIGNED_EFFECT'
BASELINES=(FISH,MEAN)
SCENARIOS=('UNEQUAL_DENSE','SPARSE_HUB','SPARSE_HETEROGENEOUS','SPARSE_IMBALANCED','SPARSE_HEAVY_TAILS','SPARSE_NUISANCE','SPARSE_NULL')
METHODS={CAND,FISH,MEAN,'DISCOVERY_ONLY','REPLICATION_ONLY','WEAKEST_CONCORDANT'}

def check(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def readcsv(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def close(a,b): return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12)
def compare(x,y,where):
    check(set(x)==set(y),where+' fields')
    for k,v in x.items():
        w=y[k]
        ok=(w in ('',None)) if v is None else close(v,w) if isinstance(v,(int,float,np.number)) and w not in ('',None) else str(v)==str(w)
        check(ok,where+' '+k+': '+str(v)+' != '+str(w))
def group(rows,keys):
    d=defaultdict(list)
    for r in rows:d[tuple(r[k] for k in keys)].append(r)
    return d

def load(base,scripts):
    data={};reports={}
    for name,h in LOCKS.items():
        raw=(base/name).read_bytes();check(sha(raw)==h,'Archive hash '+name)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            prefix=name.split('_')[0]; rp=prefix+'_Report.json'; r=json.loads(z.read(rp)); names=z.namelist()
            check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{rp},'Archive inventory '+name)
            d={n:z.read(n) for n in r['output_hashes']}
        check(all(sha(d[n])==v for n,v in r['output_hashes'].items()),'Output hash '+name)
        data.update(d);reports[prefix]=r
    b,c,h,q=[reports[s] for s in ('Step94B','Step94C','Step94D4','Step94D3C')]
    check(b['code_hashes']==c['code_hashes'] and len(b['code_hashes'])==8,'Frozen code ledger')
    for name,digest in b['code_hashes'].items():check(sha((scripts/name).read_bytes())==digest,'Frozen script '+name)
    check(sha((scripts/'Step94D4_Evaluate_Frozen_Holdout_Networks.py').read_bytes())==h['script_sha256'],'Evaluation script hash')
    check(h['freeze_sha256']==c['freeze_sha256']==LOCKS['Step94B_Algorithm_Freeze_Review_Package.zip'] and h['qc_archive_sha256']==LOCKS['Step94D3C_Holdout_QC_Review_Package.zip'] and h['local_matrix_sha256']==q['local_matrix_sha256'],'Evaluation lineage')
    check(h['algorithm_frozen'] and h['holdout_correlations_computed'] and not any(h[k] for k in ('holdout_used_for_tuning','primary_cohort_used_for_tuning','reference_networks_changed','p_values_computed','expression_values_exported','performance_claim_authorized')),'Holdout firewall')
    check(c['algorithm_frozen'] and not any(c[k] for k in ('holdout_accessed','primary_cohort_used_for_tuning','real_expression_accessed','performance_claim_authorized')),'Simulation firewall')
    return data,reports

def audit_sim(d,r):
    raw=readcsv(d['Step94C_Replicate_Metrics.csv']); summary=readcsv(d['Step94C_Scenario_Summary.csv']); contrasts=readcsv(d['Step94C_Paired_Contrasts.csv'])
    check(len(raw)==r['rows']==14000 and r['replicates']==700 and r['seed']==9403026,'Simulation inventory')
    by={(x['Scenario'],int(x['Replicate']),x['Method'],int(x['Direction'])):x for x in raw}; methods={x['Method'] for x in raw}
    check(len(methods)==10 and METHODS<=methods and len(by)==len(raw) and set(by)=={(s,i,m,t) for s in SCENARIOS for i in range(1,101) for m in methods for t in (-1,1)},'Simulation keys')
    for x in raw:
        nt,tp,fp,fn,sel,budget,short=map(lambda k:int(x[k]),('True_Edges','TP','FP','FN','Selected','Budget','Shortfall'))
        check(tp+fp==sel and tp+fn==nt and sel+short==budget==71 and min(nt,tp,fp,fn,sel,short)>=0,'Truth accounting')
        for k,num,den in [('Precision',tp,sel),('Recall',tp,nt),('F1',2*tp,2*tp+fp+fn)]:
            check(close(x[k],num/den) if den else x[k]=='','Undefined metric '+k)
    groups=group(raw,('Scenario','Method','Direction')); check(len(summary)==len(groups)==140,'Simulation group count')
    check(len({(x['Scenario'],x['Method'],x['Direction']) for x in summary})==140,'Duplicate summaries')
    for s in summary:
        g=groups[s['Scenario'],s['Method'],s['Direction']]; a={k:s[k] for k in ('Scenario','Method','Direction')};a.update(Replicates=len(g),Any_Selection_Fraction=float(np.mean([int(x['Selected'])>0 for x in g])))
        for k in ('Precision','Recall','F1','Signed_AP','Module_ARI_All','Module_ARI_Active','Selected','Shortfall','FP'):
            v=np.array([float(x[k]) for x in g if x[k]!='']);a.update({k+'_N':len(v),k+'_Mean':float(v.mean()) if len(v) else None,k+'_SD':float(v.std(ddof=1)) if len(v)>1 else None})
        compare(a,s,'Simulation summary')
    check(len(contrasts)==6 and {(x['Baseline'],x['Metric']) for x in contrasts}=={(m,k) for m in BASELINES for k in ('F1','Signed_AP','Module_ARI_All')},'Simulation contrast keys')
    draw=np.random.default_rng(9402027).integers(0,100,size=(2000,6,100))
    for x in contrasts:
        k=x['Metric'];m=x['Baseline'];v=np.array([[np.mean([float(by[s,i,CAND,t][k])-float(by[s,i,m,t][k]) for t in (1,-1)]) for i in range(1,101)] for s in SCENARIOS[:-1]])
        lo,hi=np.quantile(v[np.arange(6)[None,:,None],draw].mean(axis=(1,2)),[.025,.975])
        compare(dict(Baseline=m,Metric=k,Mean_Difference=float(v.mean()),Descriptive_Bootstrap_Lower=float(lo),Descriptive_Bootstrap_Upper=float(hi),Replicates_Per_Scenario=100,Scenarios=6),x,'Simulation contrast')
    overall=[]
    for m in sorted(methods):
        a=[x for x in raw if x['Method']==m and x['Scenario']!='SPARSE_NULL'];n=[x for x in raw if x['Method']==m and x['Scenario']=='SPARSE_NULL']
        overall.append(dict(Method=m,NonNull_Records=len(a),**{k:float(np.mean([float(x[k]) for x in a if x[k]!=''])) for k in ('Precision','Recall','F1','Signed_AP','Module_ARI_All')},Null_Records=len(n),Null_Mean_Selected=float(np.mean([int(x['Selected']) for x in n])),Null_Any_Selection_Fraction=float(np.mean([int(x['Selected'])>0 for x in n]))))
    return overall,contrasts

def audit_holdout(d,r):
    fr=readcsv(d['Step94B_Frozen_Edges.csv']); er=readcsv(d['Step94D4_Edge_Results.csv']); ass=readcsv(d['Step94B_Frozen_Communities.csv']); mr=readcsv(d['Step94D4_Module_Results.csv'])
    eligible={x['Gene'] for x in readcsv(d['Step94D3C_Eligible_Genes.csv'])};genes={x['Gene'] for x in readcsv(d['Step94B_Frozen_Genes.csv'])}
    check(len(genes)==1000 and len(eligible)==998 and genes-eligible=={'GSTT1','HLA-DRB4'},'Gene eligibility')
    keys=('Method','Direction','Rank','Gene_A','Gene_B'); fkeys={tuple(x[k] for k in keys) for x in fr};ekeys={tuple(x[k] for k in keys) for x in er}
    check(len(fkeys)==len(ekeys)==len(er)==len(fr)==59940 and fkeys==ekeys,'Frozen edge identities')
    pairvalues={}
    for x in er:
        valid=x['Gene_A'] in eligible and x['Gene_B'] in eligible; s=int(x['Direction']); k=tuple(sorted((x['Gene_A'],x['Gene_B'])))
        if not valid:
            check(x['Status']=='UNTESTABLE' and all(x[a]=='' for a in ('Normal_r','Tumor_r','Delta_r','Aligned_Delta')),'Unavailable edge');continue
        n,t,v,a=map(lambda k:float(x[k]),('Normal_r','Tumor_r','Delta_r','Aligned_Delta'))
        check(abs(n)<=1+1e-12 and abs(t)<=1+1e-12 and close(v,t-n) and close(a,s*v),'Edge arithmetic')
        check(x['Status']==('AGREES' if a>0 else 'OPPOSITE' if a<0 else 'ZERO'),'Edge direction')
        if k in pairvalues:check(all(close(u,w) for u,w in zip(pairvalues[k],(n,t))),'Repeated pair discordance')
        else:pairvalues[k]=(n,t)
    eg=group(er,('Method','Direction')); net=readcsv(d['Step94D4_Network_Summary.csv']); check(len(eg)==len(net)==12 and set(eg)=={(m,s) for m in METHODS for s in ('-1','1')},'Network groups')
    cov={(x['Method'],x['Direction']):x for x in readcsv(d['Step94D3C_Edge_Coverage.csv'])};nn=[]
    for x in net:
        key=x['Method'],x['Direction'];g=eg[key]; counts=Counter(a['Status'] for a in g); v=[float(a['Aligned_Delta']) for a in g if a['Status']!='UNTESTABLE'];k=len(v)
        check(len(g)==4995 and k==int(cov[key]['Technically_Eligible_Edges']) and k>=3996,'Coverage')
        y=dict(Method=key[0],Direction=int(key[1]),Frozen_Edges=len(g),Testable=k,Untestable=len(g)-k,Agreement=counts['AGREES'],Opposite=counts['OPPOSITE'],Zero=counts['ZERO'],Agreement_All=counts['AGREES']/len(g),Agreement_Testable=counts['AGREES']/k,Mean_Aligned_Delta=float(np.mean(v)),Median_Aligned_Delta=float(np.median(v)))
        compare(y,x,'Network summary');nn.append(y)
    check(sum(x['Testable'] for x in nn)==r['testable_edge_records']==59928,'Testable inventory')
    ag=group(ass,('Method','Direction','Community'));mk={(x['Method'],x['Direction'],x['Community']) for x in mr};check(len(ass)==12000 and len(mr)==len(ag)==len(mk)==1678 and mk==set(ag),'Module inventory')
    for g in group(ass,('Method','Direction')).values():check(len(g)==1000 and {x['Gene'] for x in g}==genes,'Partition gene identities')
    for x in mr:
        g=ag[x['Method'],x['Direction'],x['Community']];total=len(g);k=sum(y['Gene'] in eligible for y in g);s='SINGLETON' if total==1 else 'INSUFFICIENT_ELIGIBLE_GENES' if k<5 else 'INSUFFICIENT_COVERAGE' if k*5<total*4 else 'EVALUATED'
        check(x['Status']==s and int(x['Frozen_Members'])==total and int(x['Eligible_Members'])==k and close(x['Membership_Coverage'],k/total) and int(x['Evaluated_Member_Pairs'])==(k*(k-1)//2 if s=='EVALUATED' else 0),'Module accounting')
        check(abs(float(x['Mean_Aligned_Delta']))<=2+1e-12 if s=='EVALUATED' else x['Mean_Aligned_Delta']=='','Module estimate')
    mg=group(mr,('Method','Direction'));ms=readcsv(d['Step94D4_Module_Summary.csv']);mm=[]
    for x in ms:
        key=x['Method'],x['Direction'];g=mg[key];c=Counter(a['Status'] for a in g);v=[float(a['Mean_Aligned_Delta']) for a in g if a['Status']=='EVALUATED']
        y=dict(Method=key[0],Direction=int(key[1]),All_Communities=len(g),Singletons=c['SINGLETON'],NonSingletons=len(g)-c['SINGLETON'],Evaluated=c['EVALUATED'],Insufficient_Eligible_Genes=c['INSUFFICIENT_ELIGIBLE_GENES'],Insufficient_Coverage=c['INSUFFICIENT_COVERAGE'],Positive_Modules=sum(a>0 for a in v),Mean_Module_Aligned_Delta=float(np.mean(v)) if v else None,Median_Module_Aligned_Delta=float(np.median(v)) if v else None)
        compare(y,x,'Module summary');mm.append(y)
    check(len(ms)==len(mg)==12 and sum(x['Evaluated'] for x in mm)==r['evaluated_modules']==82,'Module evaluation count')
    by={(x['Method'],x['Direction']):x for x in nn};ct=readcsv(d['Step94D4_Method_Contrasts.csv']);check(len(ct)==8 and {(x['Baseline'],x['Metric']) for x in ct}=={(m,k) for m in BASELINES for k in ('Agreement_All','Agreement_Testable','Mean_Aligned_Delta','Median_Aligned_Delta')},'Holdout contrast inventory')
    for x in ct:
        k=x['Metric'];m=x['Baseline'];a,b=[float(np.mean([by[g,s][k] for s in (-1,1)])) for g in (CAND,m)];compare(dict(Candidate=CAND,Baseline=m,Metric=k,Candidate_Sign_Average=a,Baseline_Sign_Average=b,Difference=a-b),x,'Holdout contrast')
    for actual,reported in ((nn,r['network_summary']),(mm,r['module_summary']),(ct,r['contrasts'])):
        check(len(actual)==len(reported),'JSON summary inventory')
        for a,b in zip(actual,reported):
            # CSV strings in contrasts: compare against numeric JSON in the opposite order.
            compare(b,a,'JSON/CSV agreement')
    overall=[]
    for m in sorted(METHODS):
        a=[x for x in nn if x['Method']==m];b=[x for x in mm if x['Method']==m]
        overall.append(dict(Method=m,Frozen_Edges=sum(x['Frozen_Edges'] for x in a),Testable=sum(x['Testable'] for x in a),Agreement=sum(x['Agreement'] for x in a),**{k:float(np.mean([x[k] for x in a])) for k in ('Agreement_All','Agreement_Testable','Mean_Aligned_Delta','Median_Aligned_Delta')},Evaluated_Modules=sum(x['Evaluated'] for x in b),Positive_Modules=sum(x['Positive_Modules'] for x in b)))
    return overall,ct,len(pairvalues)

DESIGN='''# Step94E — Final methodological assessment
Archive-only verification: preserve all frozen reference networks, simulation scenarios, parameters and negative results. No expression matrices opened, no new correlation, simulation, clustering, edge selection or significance testing. Validate archive hashes, frozen code, edge identities, coverage, archived edge arithmetic, module membership accounting, summary metrics and paired simulation bootstrap contrasts. Module mean values and individual expression correlations cannot be independently recomputed without raw expression; this audit validates their archived consistency, not their underlying estimates.

The original reproducibility-penalized candidate (lambda=1, 1% edge budget per direction) did not outperform Fisher fixed-effect in fresh simulations or the primary holdout direction metric. It is an uncertainty-aware weighting scheme followed by existing Louvain, not a new community optimizer. Fixed edge budgets admit false edges under null; no FDR or calibrated selection claim. DGCA package edge scores verified Fisher ranking implementation, not native paired inference or full module benchmark; MetaDCN excluded because runtime/permutation issues remained unresolved. Simulations use fresh seeds but previously explored generator families; sparse scenarios combine topology and weak signals. Holdout study uses uniformly processed NCBI raw counts with a pre-correlation log2(CPM+1) amendment; potential composition, sequencing batch, tissue mix and donor overlap limitations remain. Holdout directional and module summaries are descriptive, not tests of superiority or module preservation. No further tuning on GSE140343 or GSE40419. Biological validation must not reinterpret these findings as algorithm superiority, and same-patient protein data are orthogonal rather than independent replication.
'''
def writecsv(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-archive-only',action='store_true');p.add_argument('--audit-upload-directory');a=p.parse_args();check(a.attest_archive_only or a.audit_upload_directory,'Archive-only attestation required')
    base=Path(a.audit_upload_directory) if a.audit_upload_directory else PHASE/'Results'/'Step94';scripts=Path(__file__).resolve().parent
    d,r=load(base,scripts);sim,sc=audit_sim(d,r['Step94C']);hold,hc,unique=audit_holdout(d,r['Step94D4'])
    print('PASS: nine archives, 39 output hashes, eight frozen code hashes, evaluation script; 140 simulation summaries, six bootstrap contrasts, 59940 edge records, 1678 module records and eight holdout contrasts')
    primary=next(x for x in sc if x['Baseline']==FISH and x['Metric']=='F1');hprimary=next(x for x in hc if x['Baseline']==FISH and x['Metric']=='Agreement_All');candidate=next(x for x in hold if x['Method']==CAND)
    report=dict(status='PASS_FINAL_METHODOLOGICAL_ASSESSMENT',archives_verified=len(LOCKS),output_hashes_verified=sum(len(x['output_hashes']) for x in r.values()),frozen_code_hashes_verified=8,fresh_replicates=700,fresh_rows=14000,simulation_summaries_verified=140,simulation_contrasts_verified=6,holdout_pairs=49,holdout_genes=998,holdout_edges=59940,testable_edge_records=59928,unique_testable_gene_pairs=unique,module_records=1678,evaluated_modules=82,holdout_contrasts_verified=8,primary_simulation_f1_difference=float(primary['Mean_Difference']),primary_simulation_f1_interval=[float(primary['Descriptive_Bootstrap_Lower']),float(primary['Descriptive_Bootstrap_Upper'])],primary_holdout_agreement_difference=float(hprimary['Difference']),candidate_holdout=candidate,superiority_established=False,algorithm_frozen=True,new_expression_accessed=False,new_correlations_computed=False,holdout_used_for_tuning=False,performance_claim_authorized=False,source_archive_hashes=LOCKS,script_sha256=sha(Path(__file__).read_bytes()),note='Archive-only audit; no raw correlation or module mean recomputation. All real-cohort comparisons descriptive; no algorithm superiority claim.')
    if a.audit_upload_directory:print(json.dumps(report,indent=2));return
    pack=base/'Step94E_Final_Methodological_Review_Package.zip';check(not pack.exists(),'Preserve earlier archive');out=base/('Step94E_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir()
    writecsv(out/'Step94E_Fresh_Simulation_Overall.csv',sim);writecsv(out/'Step94E_Holdout_Overall.csv',hold);writecsv(out/'Step94E_Simulation_Contrasts.csv',sc);writecsv(out/'Step94E_Holdout_Contrasts.csv',hc);(out/'Step94E_Assessment.md').write_text(DESIGN,encoding='utf-8')
    report['output_hashes']={p.name:sha(p.read_bytes()) for p in sorted(out.iterdir())};(out/'Step94E_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Phase 14 biological validation; no further algorithm tuning')
if __name__=='__main__':main()
