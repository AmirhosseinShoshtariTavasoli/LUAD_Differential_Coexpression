"""Step91D: post-primary descriptive 2x2 estimator/aggregation sensitivity.
Requires Step91C, Step91B, Step91A, Step87 scripts. No holdout I/O.
"""
from pathlib import Path, PureWindowsPath
from collections import defaultdict
from datetime import datetime, timezone
import argparse, csv, gzip, json, zipfile, tempfile
import numpy as np
from scipy.stats import rankdata
import Step91C_Patient_Influence_And_Outlier_Sensitivity as C
A,B,E=C.A,C.B,C.E
PHASE=Path(__file__).resolve().parent.parent
C_SHA='67a92781df564fb2a959ce6be25e92bf91419a9e11174333326c5f2069c9eb34'
MAP_SHA='1e36a80bcb71fc94e199c117bfd06ef6afb30f26a0ac3658e294285da3fbac4a'
ANN=('gene','accession','chrom','start','end','strand')

def check(ok,msg): A.check(ok,msg)
def eq(x,y): return np.allclose(x,y,rtol=0,atol=1e-11,equal_nan=True)

def audit(root=None):
    lock,genes,pairs,eligible,er,obs=C.audit(root)
    d=A.unpack((root or PHASE/'Results/Step91')/'Step91C_Influence_Review_Package.zip',C_SHA)
    r,_=A.audit_manifest(d,'Step91C_Report.json')
    check(set(d)==set(r['output_hashes'])|{'Step91C_Report.json'} and len(r['output_hashes'])==3,'Unexpected C archive contents')
    check(r['status']=='COMPLETE_DESCRIPTIVE_INFLUENCE_REVIEW_REQUIRED' and not any(r[k] for k in ('decisions_changed','p_values_computed','holdout_accessed','phase13_tuning_authorized')),'Unexpected C state')
    check(r['step91b_archive_sha256']==C.B_SHA and r['step87_archive_sha256']==B.E_SHA and r['local_matrix_sha256']==lock['local_matrix_sha256'],'C lineage mismatch')
    loo=A.rows(d['Step91C_Leave_One_Pair.csv']);edges=A.rows(d['Step91C_Edge_Influence.csv'])
    check(len(loo)==77 and len(edges)==198 and [int(x['Omitted_Pair_Index']) for x in loo]==list(range(1,78)) and all(int(x['Remaining_Pairs'])==76 for x in loo),'C counts mismatch')
    lm=np.array([float(x['Aligned_Mean']) for x in loo]);change=np.array([float(x['Change_From_Full']) for x in loo]);base=r['full_aligned_mean']
    check(eq(change,lm-base) and eq([lm.min(),lm.max(),abs(change).max()],[r['loo_mean_min'],r['loo_mean_max'],r['loo_max_absolute_mean_change']]),'C LOO summary mismatch')
    lp=[int(x['Positive_Edges']) for x in loo];lc=[int(x['Confirmed20_Positive']) for x in loo]
    check([min(lp),max(lp),min(lc)]==[r['loo_positive_edges_min'],r['loo_positive_edges_max'],r['loo_confirmed20_positive_min']],'C LOO count mismatch')
    w=[];npositive=[];confirmed=[]
    for q,o in zip(edges,obs):
        check(all(q[k]==o[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign')) and q['Original_Secondary_Status']==o['Secondary_Status'] and eq(float(q['Full_Aligned_Delta_R']),float(o['Aligned_Delta_R'])),'C edge lineage mismatch')
        check(q['Winsor_Status']=='DESCRIPTIVE','Unexpected C undefined')
        v=float(q['Winsor_Aligned_Delta_R']);check(eq(v,(float(q['Winsor_Tumor_R'])-float(q['Winsor_Normal_R']))*int(q['Discovery_Sign'])),'C winsor arithmetic mismatch');w.append(v)
        npositive.append(int(q['LOO_Positive_Count']));confirmed.append(o['Secondary_Status']=='CONFIRMED')
    w=np.array(w);npositive=np.array(npositive);confirmed=np.array(confirmed)
    check(eq(w.mean(),r['winsor_aligned_mean']) and int((w>0).sum())==r['winsor_positive'] and int((w[confirmed]>0).sum())==r['winsor_confirmed20_positive'] and int((npositive==77).sum())==r['edges_positive_in_every_loo'] and npositive.sum()==sum(lp),'C counts inconsistent')
    prev=PHASE.parent/'phase 11/Results'
    md=A.unpack((root or prev)/A.NAMES['metadata'][0],A.NAMES['metadata'][1]);sample_path=next(k for k in md if k.endswith('/Step84C_Sample_Map.csv'));samples=A.rows(md[sample_path]);check(len(samples)==164,'Sample count changed')
    m=A.unpack((root or prev/'Step85C4')/'Step85C4_Reduced_Graph_Review_Package.zip',MAP_SHA);mr,_=A.audit_manifest(m,'Step85C4_Report.json');features=A.rows(m['Frozen_Supported_Features.csv'])
    check(len(features)==250 and len({int(f['Row']) for f in features})==250 and sorted({f['Frozen_Gene'] for f in features})==genes and all(f['Status']=='REVIEW_SUPPORTED' for f in features),'Mapping changed')
    check(mr['sealed_compressed_sha256']==lock['sealed_compressed_sha256'] and mr['freeze_report_sha256']==lock['freeze_report_sha256'] and not mr['holdout_accessed'],'Mapping lineage mismatch')
    check(A.rows(m['Reduced_Frozen_Edges.csv'])==[{k:e[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R')} for e in eligible],'Reduced edge list mismatch')
    print('PASS: C three output hashes, all 77 deletion summaries, 198 edge records, winsorization counts, ten mapping output hashes and frozen feature universe')
    return lock,genes,pairs,eligible,er,obs,r,samples,features

def extract(source,features,samples,pairs,expected_rows):
    aliases={};lookup={s['GSM']:s for s in samples};check(len(lookup)==len(samples),'Duplicate GSM')
    for s in samples:
        for k in ('GSM','Title'):
            v=s[k];check(v not in aliases or aliases[v]==s['GSM'],'Ambiguous alias');aliases[v]=s['GSM']
    ordered=[p[k] for k in ('Normal_GSM','Tumor_GSM') for p in pairs];check(len(set(ordered))==len(ordered) and len({p['Patient_Label'] for p in pairs})==len(pairs),'Bad pair inventory')
    for p in pairs:
        for key,cond in [('Normal_GSM','N'),('Tumor_GSM','T')]:
            s=lookup[p[key]];check(s['Condition']==cond and s['Patient_Label']==p['Patient_Label'],'Pair mismatch')
    target={int(x['Row']):x for x in features};check(len(target)==len(features),'Duplicate feature row');by=defaultdict(list);seen=set();count=0
    with gzip.open(source,'rt',encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,delimiter='\t');header=[v.strip().strip('"') for v in next(reader)]
        check(len(header)==len(set(header))==len(samples)+len(ANN),'Header changed')
        cols={aliases[h]:i for i,h in enumerate(header) if h in aliases};check(set(cols)==set(lookup) and sum(h in aliases for h in header)==len(samples),'Sample column mapping mismatch')
        check(set(h for h in header if h not in aliases)==set(ANN),'Annotation header mismatch');idx=[cols[g] for g in ordered];ann={k:header.index(k) for k in ANN}
        for count,row in enumerate(reader,1):
            check(len(row)==len(header),'Row width mismatch')
            if count not in target:continue
            hit=target[count];check(all(row[j].strip()==hit[k] for k,j in ann.items()),'Feature identity changed at '+str(count));v=np.array([float(row[j]) for j in idx],dtype=np.float64)
            check(np.isfinite(v).all() and (v>=0).all(),'Invalid RPKM');by[hit['Frozen_Gene']].append(np.log2(1+v));seen.add(count)
    check(count==expected_rows and seen==set(target),'Source row coverage mismatch')
    genes=sorted(by);med=np.stack([np.median(np.stack(by[g]),axis=0) for g in genes]);mean=np.stack([np.mean(np.stack(by[g]),axis=0) for g in genes]);return genes,med,mean

def correlations(x,y,a,b,s,method):
    if method=='Spearman':x=rankdata(x,axis=0,method='average');y=rankdata(y,axis=0,method='average')
    elif method!='Pearson':raise ValueError(method)
    rn,rt=B.corr(x,a,b),B.corr(y,a,b);return rn,rt,(rt-rn)*s

def smoke():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.gz';samples=[];pairs=[]
        for i in range(4):
            pair=dict(Patient_Label=str(i),Normal_GSM='N'+str(i),Tumor_GSM='T'+str(i));pairs.append(pair)
            for k,c in [('Normal_GSM','N'),('Tumor_GSM','T')]:samples.append(dict(GSM=pair[k],Title=c+'title'+str(i),Patient_Label=str(i),Condition=c))
        ann=dict(gene='old',accession='NM_test',chrom='1',start='1',end='5',strand='+');raw=np.array([[0,1,2,3,4,5,6,7],[2,3,4,5,6,7,8,9],[20,21,22,23,24,25,26,27]],float)
        with gzip.open(p,'wt',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(list(ANN)+[s['Title'] for s in samples]);w.writerows([list(ann.values())+list(v) for v in raw])
        g,m,u=extract(p,[dict(ann,Row=str(i),Frozen_Gene='A') for i in range(1,4)],samples,pairs,3);v=np.log2(1+raw[:,[0,2,4,6,1,3,5,7]])
        check(g==['A'] and eq(m[0],np.median(v,axis=0)) and eq(u[0],v.mean(axis=0)) and not eq(m,u),'Aggregation smoke failure')
    x=np.array([[1,2,4],[1,3,1],[3,2,1],[4,5,5],[5,4,7]],float);y=x[::-1].copy();y[:,0]=[1,2,4,4,5];a=np.array([0,1]);b=np.array([1,2]);s=np.array([1,-1]);rn,rt,al=correlations(x,y,a,b,s,'Spearman');rx=rankdata(x,axis=0);ry=rankdata(y,axis=0)
    check(eq(rn,np.corrcoef(rx,rowvar=False)[a,b]) and eq(rt,np.corrcoef(ry,rowvar=False)[a,b]) and eq(correlations(y,x,a,b,s,'Spearman')[2],-al),'Spearman tie/sign test failed');x[:,0]=1;check(np.isnan(correlations(x,y,a,b,s,'Spearman')[2][0]),'Undefined rank variance missed')
    print('PASS: synthetic feature identity and median/mean log aggregation, tie-aware Spearman and sign/undefined tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive-dir',type=Path);args=ap.parse_args();check(args.archive_dir is None or args.self_test,'Custom directory only for self-test')
    lock,genes,pairs,eligible,er,obs,cr,samples,features=audit(args.archive_dir);smoke()
    if args.self_test:return
    out=PHASE/'Results/Step91';pack=out/'Step91D_Alternative_Review_Package.zip';check(not pack.exists(),'Existing archive; preserve first run')
    prev=PHASE.parent/'phase 11';mp=prev.joinpath(*PureWindowsPath(lock['local_matrix_path']).parts);x,y=E.load_matrix(mp,lock,genes,pairs)
    source=prev/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz';check(E.sha(source)==lock['sealed_compressed_sha256'],'Source changed')
    g,med,mean=extract(source,features,samples,pairs,36742);check(g==genes and med.shape==mean.shape==(152,154) and np.array_equal(med[:,:77].T,x) and np.array_equal(med[:,77:].T,y),'Median matrix differs from locked matrix')
    a,b=np.array([(int(e['Gene_A_Index0']),int(e['Gene_B_Index0'])) for e in eligible]).T;s=np.array([int(e['Discovery_Sign']) for e in eligible]);confirmed=np.array([o['Secondary_Status']=='CONFIRMED' for o in obs]);check(confirmed.sum()==20,'Confirmed family changed')
    configs=[('MEDIAN_PEARSON',med,'Pearson'),('MEDIAN_SPEARMAN',med,'Spearman'),('MEAN_PEARSON',mean,'Pearson'),('MEAN_SPEARMAN',mean,'Spearman')];summaries=[];detail=[];effects=[];base=None
    for name,m,method in configs:
        rn,rt,al=correlations(m[:,:77].T,m[:,77:].T,a,b,s,method);ok=np.isfinite(al)
        if base is None:
            check(ok.all() and eq(rn,[float(o['Normal_R']) for o in obs]) and eq(rt,[float(o['Tumor_R']) for o in obs]) and eq(al.mean(),er['global_aligned_mean']),'Primary effects changed');base=al.copy()
        effects.append(al);mu=float(al.mean()) if ok.all() else None
        pc=float(np.corrcoef(al[ok],base[ok])[0,1]) if ok.sum()>1 and np.std(al[ok])>0 and np.std(base[ok])>0 else None
        summaries.append(dict(Model=name,Pairs=77,Fixed_Edges=198,Testable=int(ok.sum()),Undefined=int((~ok).sum()),Aligned_Mean=mu,Positive=int((al>0).sum()),Negative=int((al<0).sum()),Zero=int((al==0).sum()),Agreement_Fraction_All_198=float((al>0).sum()/198),Mean_Difference_From_Baseline=mu-float(base.mean()) if mu is not None else None,Aligned_Effect_Correlation_With_Baseline=pc,Direction_Changes_From_Baseline=int((ok&(np.sign(al)!=np.sign(base))).sum()),Confirmed20_Positive=int((al[confirmed]>0).sum())))
        for e,o,u,v,w in zip(eligible,obs,rn,rt,al):
            detail.append(dict(Model=name,Discovery_Rank=e['Discovery_Rank'],Gene_A=e['Gene_A'],Gene_B=e['Gene_B'],Discovery_Sign=e['Discovery_Sign'],Original_Secondary_Status=o['Secondary_Status'],Normal_R=float(u) if np.isfinite(u) else '',Tumor_R=float(v) if np.isfinite(v) else '',Delta_R=float(v-u) if np.isfinite(w) else '',Aligned_Delta_R=float(w) if np.isfinite(w) else '',Status='DESCRIPTIVE' if np.isfinite(w) else 'UNDEFINED_VARIANCE'))
    allpos=(np.array(effects)>0).all(axis=0);note='Post-primary descriptive 2x2 sensitivity: median or arithmetic mean of the same supported log2(RPKM+1) features, Pearson or average-tie Spearman correlation within each condition. All 77 frozen pairs and 198 eligible edges retained; no transcript selection. Alternative estimands are not confirmatory. Undefined edges remain in denominator; full-network mean withheld if any undefined. No p-values, calibrated thresholds, new significance decisions, holdout access or Phase13 tuning. No raw expression exported.'
    report=dict(status='COMPLETE_DESCRIPTIVE_ALTERNATIVE_SENSITIVITY_REVIEW_REQUIRED',models=summaries,pairs=77,genes=152,features=250,edges=198,secondary_family=200,median_matrix_identical=True,primary_results_reproduced=True,positive_in_all_four=int(allpos.sum()),confirmed_positive_in_all_four=int(allpos[confirmed].sum()),decisions_changed=False,p_values_computed=False,holdout_accessed=False,phase13_tuning_authorized=False,expression_values_in_review_archive=False,step91c_archive_sha256=C_SHA,mapping_archive_sha256=MAP_SHA,step87_archive_sha256=B.E_SHA,local_matrix_sha256=lock['local_matrix_sha256'],source_sha256=lock['sealed_compressed_sha256'],script_sha256=E.sha(Path(__file__)),note=note)
    run=out/('Step91D_Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir(parents=True,exist_ok=False)
    payload={'Step91D_Model_Summary.csv':A.csv_bytes(summaries),'Step91D_All_Edge_Sensitivities.csv':A.csv_bytes(detail),'Step91D_Design.md':('# Step91D descriptive design\n'+note+'\n').encode()};report['output_hashes']={k:A.sha(v) for k,v in payload.items()};payload['Step91D_Report.json']=json.dumps(report,indent=2,allow_nan=False).encode()
    for k,v in payload.items():(run/k).write_bytes(v)
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for k,v in payload.items():z.writestr(k,v)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Step91E final robustness assessment; no holdout access')
if __name__=='__main__':main()
