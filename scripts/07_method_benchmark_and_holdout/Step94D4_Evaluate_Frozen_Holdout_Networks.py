"""Frozen Step94B holdout evaluation, following approved count-source amendment.
No tuning, edge replacement, clustering, patient exclusions, or significance tests.
Keep all previous Step94 scripts and archives. Expression matrix remains local.
"""
import argparse, csv, datetime, json, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import Step94D3C_Normalize_And_QC_Holdout as C
from Step94D3C_Normalize_And_QC_Holdout import archive, rows, check, sha, PHASE, LOCKS, writecsv
QC='Step94D3C_Holdout_QC_Review_Package.zip'
QC_SHA='e5fc5c92780924b4d9de53b33c38505acde9f5bb78db2d4a599012ba80279d74'
FREEZE='Step94B_Algorithm_Freeze_Review_Package.zip'
CAND='REPRODUCIBILITY_PENALIZED'
BASELINES=['FISHER_FIXED_EFFECT_RANK','MEAN_SIGNED_EFFECT']
METHODS={CAND,*BASELINES,'DISCOVERY_ONLY','REPLICATION_ONLY','WEAKEST_CONCORDANT'}
DESIGN='''Frozen Step94B protocol, with Step94D3B count-source and normalization amendment. Pearson tumor minus normal, same 49 pairs and same 998 eligible genes across all methods. No reranking, replacement, re-clustering or tuning. Primary descriptive metric: positive direction-aligned holdout differences / original 4,995 edges per sign; also report testable denominator and fraction, aligned mean and median on testable edges, zero and opposite counts. Candidate minus Fisher fixed-effect and mean signed effect, equally weighted across signs. Module secondary metric: each original non-singleton community with >=5 eligible genes and >=80% membership coverage, mean sign-aligned differential Pearson over ALL unordered eligible member pairs, not just selected edges. Report all original communities including singleton isolates and ineligible modules. No pooled significance or preservation p-values; no transfer of Step87 cutoffs. No ground-truth recovery claim on real data. Missing edges untestable, not opposite direction. Uniform NCBI counts do not remove sequencing batch, tissue composition or compositional bias; donor independence not established. No raw expression exported. All results descriptive; retain negative outcomes and frozen simulation results.'''
def stringify(records):
    return [{k:'' if v is None else str(v) for k,v in x.items()} for x in records]

def review(base,meta,mapbase,hg_path=None):
    d,r=archive(base/QC,QC_SHA,'Step94D3C_Report.json')
    check(r['status']=='PASS_HOLDOUT_TECHNICAL_QC_REVIEW_REQUIRED' and r['coverage_gate_pass'] and r['mapping_frozen'] and r['algorithm_frozen'] and r['numeric_expression_values_parsed'] and not r['correlations_computed'] and not r['performance_claim_authorized'] and not r['expression_values_exported'],'QC gate mismatch')
    check(r['script_sha256']==sha(Path(C.__file__).read_bytes()),'QC script hash mismatch')
    check(r['freeze_sha256']==LOCKS[FREEZE] and r['mapping_archive_sha256']==C.DIGEST,'Lineage mismatch')
    _,_,resolved,sample,manifest,edges,pairs,genes,identity=C.review(base,meta,mapbase,hg_path)
    check(stringify(resolved)==rows(d['Step94D3C_Frozen_Mapping.csv']),'Frozen mapping mismatch')
    check(r['frozen_mapping_sha256']==sha(d['Step94D3C_Frozen_Mapping.csv']),'Mapping hash mismatch')
    check(sample==rows(d['Step94D3C_Paired_Sample_Order.csv']),'Paired order mismatch')
    check(r['source_hashes']=={x['URL']:x['SHA256'] for x in manifest},'Source hashes mismatch')
    eligible=[x['Gene'] for x in rows(d['Step94D3C_Eligible_Genes.csv'])]
    q=rows(d['Step94D3C_Gene_QC.csv']);check([x['Gene'] for x in q]==genes,'QC gene order mismatch')
    check(len(eligible)==998 and len(genes)==1000 and len(pairs)==98 and r['pairs']==49 and r['eligible_genes']==r['mapped_genes']==998,'Frozen counts mismatch')
    check(eligible==[x['Gene'] for x in q if x['QC_Status']=='ELIGIBLE'] and set(genes)-set(eligible)==C.MISSING,'Eligibility mismatch')
    check(Counter(x['QC_Status'] for x in q)==r['qc_status_counts']=={'ELIGIBLE':998,'UNAVAILABLE_ID':2},'QC counts mismatch')
    for x,y in zip(q,resolved):
        check(x['Gene']==y['Gene'] and x['Entrez_ID']==y['Entrez_ID'] and x['Mapping_Decision']==y['Review_Decision'],'QC identity mismatch')
        check((x['Normal_Nonconstant'],x['Tumor_Nonconstant'])== (('1','1') if x['QC_Status']=='ELIGIBLE' else ('','')),'QC variance mismatch')
    f,fr=archive(base/FREEZE,LOCKS[FREEZE],'Step94B_Report.json')
    check(len(fr['code_hashes'])==8 and all(sha((Path(__file__).parent/k).read_bytes())==v for k,v in fr['code_hashes'].items()),'Frozen code changed')
    communities=rows(f['Step94B_Frozen_Communities.csv']); groups=defaultdict(list); assignments=defaultdict(list)
    for x in edges: groups[x['Method'],int(x['Direction'])].append(x)
    for x in communities: assignments[x['Method'],int(x['Direction'])].append(x)
    check(set(groups)==set(assignments)=={(m,s) for m in METHODS for s in (-1,1)},'Network group mismatch')
    aset=set(eligible);cov=[]
    for (m,s),ee in sorted(groups.items()):
        check(len(ee)==4995 and sorted(int(x['Rank']) for x in ee)==list(range(1,4996)) and len({tuple(sorted((x['Gene_A'],x['Gene_B']))) for x in ee})==4995,'Edge identity/rank mismatch')
        check(all(x['Gene_A'] in genes and x['Gene_B'] in genes and x['Gene_A']!=x['Gene_B'] and float(x['Weight'])>0 for x in ee),'Invalid reference edge')
        aa=assignments[m,s];check(len(aa)==1000 and {x['Gene'] for x in aa}==set(genes),'Partition identity mismatch')
        k=sum(x['Gene_A'] in aset and x['Gene_B'] in aset for x in ee)
        cov.append(dict(Method=m,Direction=str(s),Frozen_Edges=4995,Technically_Eligible_Edges=k,Unavailable_Edges=4995-k,Coverage=k/4995,Gate_Pass=int(k*5>=4995*4)))
    check(stringify(cov)==rows(d['Step94D3C_Edge_Coverage.csv']) and cov==r['edge_coverage'] and all(x['Gate_Pass'] for x in cov),'Coverage reconstruction mismatch')
    return r,eligible,groups,assignments,cov,manifest

def delta_matrix(n,t):
    check(n.ndim==2 and n.shape==t.shape and n.shape[1]>=3 and np.isfinite(n).all() and np.isfinite(t).all(),'Invalid paired expression')
    check(np.all(np.any(n!=n[:,:1],axis=1)) and np.all(np.any(t!=t[:,:1],axis=1)),'Constant gene unexpectedly present')
    a=np.corrcoef(n);b=np.corrcoef(t);check(np.isfinite(a).all() and np.isfinite(b).all(),'Nonfinite correlation')
    return a,b,b-a

def evaluate(n,t,eligible,groups,assignments):
    ix={g:i for i,g in enumerate(eligible)};rn,rt,d=delta_matrix(n,t)
    edge_rows=[]; summaries=[]; modules=[]; mod_summary=[]
    for (m,s),ee in sorted(groups.items()):
        v=[]
        for x in sorted(ee,key=lambda x:int(x['Rank'])):
            g,h=x['Gene_A'],x['Gene_B']; rec=dict(Method=m,Direction=s,Rank=x['Rank'],Gene_A=g,Gene_B=h,Status='UNTESTABLE',Normal_r=None,Tumor_r=None,Delta_r=None,Aligned_Delta=None)
            if g in ix and h in ix:
                i,j=ix[g],ix[h]; a=float(s*d[i,j]);v.append(a);rec.update(Status='AGREES' if a>0 else 'OPPOSITE' if a<0 else 'ZERO',Normal_r=float(rn[i,j]),Tumor_r=float(rt[i,j]),Delta_r=float(d[i,j]),Aligned_Delta=a)
            edge_rows.append(rec)
        k=len(v);p=sum(x>0 for x in v);neg=sum(x<0 for x in v);z=k-p-neg
        check(k*5>=len(ee)*4,'Post-correlation edge coverage failed')
        summaries.append(dict(Method=m,Direction=s,Frozen_Edges=len(ee),Testable=k,Untestable=len(ee)-k,Agreement=p,Opposite=neg,Zero=z,Agreement_All=p/len(ee),Agreement_Testable=p/k,Mean_Aligned_Delta=float(np.mean(v)),Median_Aligned_Delta=float(np.median(v))))
        mem=defaultdict(list)
        for x in assignments[m,s]:mem[x['Community']].append(x['Gene'])
        local=[]
        for cid,gg in sorted(mem.items(),key=lambda x:int(x[0])):
            ii=[ix[g] for g in gg if g in ix];total=len(gg);k=len(ii);coverage=k/total
            status='SINGLETON' if total==1 else 'INSUFFICIENT_ELIGIBLE_GENES' if k<5 else 'INSUFFICIENT_COVERAGE' if k*5<total*4 else 'EVALUATED'
            val=None; num=0
            if status=='EVALUATED':
                mat=d[np.ix_(ii,ii)];a=s*mat[np.triu_indices(k,1)];num=len(a);val=float(np.mean(a));check(num==k*(k-1)//2,'Module pair count mismatch')
            rec=dict(Method=m,Direction=s,Community=cid,Frozen_Members=total,Eligible_Members=k,Membership_Coverage=coverage,Status=status,Evaluated_Member_Pairs=num,Mean_Aligned_Delta=val);local.append(rec);modules.append(rec)
        vv=[x['Mean_Aligned_Delta'] for x in local if x['Status']=='EVALUATED'];count=Counter(x['Status'] for x in local)
        mod_summary.append(dict(Method=m,Direction=s,All_Communities=len(local),Singletons=count['SINGLETON'],NonSingletons=len(local)-count['SINGLETON'],Evaluated=count['EVALUATED'],Insufficient_Eligible_Genes=count['INSUFFICIENT_ELIGIBLE_GENES'],Insufficient_Coverage=count['INSUFFICIENT_COVERAGE'],Positive_Modules=sum(x>0 for x in vv),Mean_Module_Aligned_Delta=float(np.mean(vv)) if vv else None,Median_Module_Aligned_Delta=float(np.median(vv)) if vv else None))
    by={(x['Method'],x['Direction']):x for x in summaries}; contrasts=[]
    for m in BASELINES:
        for metric in ('Agreement_All','Agreement_Testable','Mean_Aligned_Delta','Median_Aligned_Delta'):
            a,b=[float(np.mean([by[k,s][metric] for s in (-1,1)])) for k in (CAND,m)]
            contrasts.append(dict(Candidate=CAND,Baseline=m,Metric=metric,Candidate_Sign_Average=a,Baseline_Sign_Average=b,Difference=a-b))
    return edge_rows,summaries,modules,mod_summary,contrasts

def selftest():
    rng=np.random.default_rng(9404026);n=rng.normal(size=(6,49));t=n.copy();t[1]=-n[1];t[2]=n[0];a,b,d=delta_matrix(n,t)
    check(abs(a[0,1]-np.corrcoef(n[0],n[1])[0,1])<1e-14 and abs(d[0,2]-(1-a[0,2]))<1e-14,'Direct Pearson test')
    check(np.allclose(delta_matrix(t,n)[2],-d),'Sign reversal test')
    try:delta_matrix(np.ones((6,49)),t);raise AssertionError('Constant accepted')
    except ValueError:pass
    # Six member community, plus unavailable seventh gene. Missing edge retained in denominator.
    names=list('ABCDEF');ee=[dict(Rank=i+1,Gene_A=g,Gene_B=h) for i,(g,h) in enumerate([('A','B'),('A','C'),('B','C'),('D','E'),('A','G')])];aa=[dict(Gene=g,Community='1') for g in names+['G']]
    gs={(m,s):ee for m in [CAND,*BASELINES] for s in (-1,1)};ass={k:aa for k in gs};e,ss,mm,ms,ct=evaluate(n,t,names,gs,ass)
    check(all(x['Testable']==4 and x['Untestable']==1 and x['Agreement']+x['Opposite']+x['Zero']==4 for x in ss),'Denominator test')
    check(all(x['Evaluated_Member_Pairs']==15 for x in mm) and abs(mm[0]['Mean_Aligned_Delta']+np.mean(d[np.triu_indices(6,1)]))<1e-14,'All member pairs test')
    check(all(x['Difference']==0 for x in ct),'Contrast test')
    print('PASS: direct Pearson, sign reversal, constant rejection, missing denominator, all-member-pair module and contrast tests',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--attest-frozen-evaluation-only',action='store_true');ap.add_argument('--reviewed-qc-sha',required=True);a=ap.parse_args();check(a.attest_frozen_evaluation_only and a.reviewed_qc_sha==QC_SHA,'Review/attestation required')
    selftest();base=PHASE/'Results'/'Step94';r,g,groups,ass,cov,manifest=review(base,PHASE.parent/'phase 11'/'Results',PHASE.parent/'phase 12'/'Results'/'Step90')
    for x in manifest:
        p=(PHASE/Path(x['Local_Path'])).resolve();check(p.is_relative_to(PHASE.resolve()) and p.stat().st_size==int(x['Bytes']) and sha(p.read_bytes())==x['SHA256'],'Source hash mismatch')
    p=(PHASE/Path(r['local_matrix_path'])).resolve();check(p.is_relative_to(PHASE.resolve()) and sha(p.read_bytes())==r['local_matrix_sha256'],'Local matrix hash mismatch')
    print('PASS: frozen protocol, code, QC, mapping, pairs, coverage and local source/matrix hashes',flush=True)
    zp=base/'Step94D4_Holdout_Evaluation_Review_Package.zip';check(not zp.exists(),'Evaluation archive exists; no repeated outcome-based evaluation')
    with np.load(p,allow_pickle=False) as z:
        check(set(z.files)=={'genes','normal','tumor','pair_indices'} and z['genes'].tolist()==g and np.array_equal(z['pair_indices'],np.arange(1,50)),'Matrix identity mismatch');n=z['normal'];t=z['tumor']
    check(n.shape==t.shape==(998,49),'Matrix shape mismatch')
    out=base/('Step94D4_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
    (out/'Step94D4_Design.md').write_text(DESIGN,encoding='utf-8')
    er,es,mm,ms,ct=evaluate(n,t,g,groups,ass)
    check(len(er)==59940 and len(es)==len(ms)==12 and len(ct)==8,'Evaluation record counts mismatch')
    for x,y in zip(es,cov):check(x['Method']==y['Method'] and str(x['Direction'])==y['Direction'] and x['Testable']==y['Technically_Eligible_Edges'],'Post-evaluation coverage mismatch')
    for name,data in [('Edge_Results',er),('Network_Summary',es),('Module_Results',mm),('Module_Summary',ms),('Method_Contrasts',ct)]:writecsv(out/('Step94D4_'+name+'.csv'),data)
    report=dict(status='COMPLETE_FROZEN_HOLDOUT_DESCRIPTIVE_EVALUATION_REVIEW_REQUIRED',pairs=49,genes=998,networks=12,edge_records=len(er),testable_edge_records=sum(x['Testable'] for x in es),module_records=len(mm),evaluated_modules=sum(x['Evaluated'] for x in ms),network_summary=es,module_summary=ms,contrasts=ct,qc_archive_sha256=QC_SHA,freeze_sha256=LOCKS[FREEZE],local_matrix_sha256=r['local_matrix_sha256'],script_sha256=sha(Path(__file__).read_bytes()),algorithm_frozen=True,holdout_correlations_computed=True,holdout_used_for_tuning=False,primary_cohort_used_for_tuning=False,reference_networks_changed=False,p_values_computed=False,expression_values_exported=False,performance_claim_authorized=False,output_hashes={p.name:sha(p.read_bytes()) for p in sorted(out.iterdir())})
    (out/'Step94D4_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    with zipfile.ZipFile(zp,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('NEXT: final methodological assessment; no further tuning')
if __name__=='__main__':main()
