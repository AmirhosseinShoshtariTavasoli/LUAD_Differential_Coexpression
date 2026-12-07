"""Step41: cached cross-cohort module overlap and fixed-module coexpression.
No reclustering or expression correlation estimation. Hypergeometric tests are
exploratory gene-set overlap tests, not patient-level preservation tests.
"""
from pathlib import Path
import hashlib, json, itertools
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

PHASE = Path(__file__).resolve().parent.parent
RESULTS = PHASE / 'Results'
OUT = RESULTS / 'Step41'
N = 1000
MIN_FOCUS = 30
METHODS = ['Weighted_Leiden_2pct','WGCNA_Beta10']
CONDITIONS = ['Normal','Tumor']
DATASETS = ['GSE19804','GSE32863']
VARIANTS = ['Raw','Batch','Batch_x_Beadchip']

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def bh(p):
    p=np.asarray(p,dtype=float); n=len(p)
    if n==0: return p
    order=np.argsort(p,kind='stable')
    out=np.empty(n); out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

def rho(x,y):
    if len(x)<3 or np.ptp(x)==0 or np.ptp(y)==0: return np.nan
    return float(spearmanr(x,y).statistic)

def modules(labels,grey=None):
    return {str(k):np.flatnonzero(labels==k) for k in sorted(set(labels))
            if k!=grey and np.count_nonzero(labels==k)>=2}

def overlap_rows(a,b,method,condition,n):
    rows=[]
    for (x,i),(y,j) in itertools.product(a.items(),b.items()):
        k=len(np.intersect1d(i,j,assume_unique=True)); na,nb=len(i),len(j)
        rows.append(dict(Method=method,Condition=condition,Discovery_Module=x,Validation_Module=y,
            Discovery_Size=na,Validation_Size=nb,Shared_Genes=k,Expected_Overlap=na*nb/n,
            Jaccard=k/(na+nb-k),Discovery_Fraction=k/na,Validation_Fraction=k/nb,
            P_Overlap=float(hypergeom.sf(k-1,n,na,nb)),Focus_Pair=na>=MIN_FOCUS and nb>=MIN_FOCUS))
    return rows

def coherence(mat,i):
    sub=mat[np.ix_(i,i)]; tri=np.triu_indices(len(i),1)
    within=sub[tri]; outside=np.setdiff1d(np.arange(len(mat)),i,assume_unique=True)
    cross=mat[np.ix_(i,outside)]
    mean=float(within.mean()); between=float(cross.mean()) if cross.size else np.nan
    strength=(sub.sum(axis=1)-np.diag(sub))/(len(i)-1)
    return mean,between,within,strength

def main():
    print('STEP 41 - CROSS-COHORT MODULE OVERLAP AND FIXED-MODULE COEXPRESSION',flush=True)
    inputs=set()
    def read(p,**kwargs):
        inputs.add(p); return pd.read_csv(p,**kwargs)
    def report(step):
        p=RESULTS/step/f'{step}_Report.json';inputs.add(p)
        return json.loads(p.read_text(encoding='utf-8'))
    check(report('Step40')['cached_runs_verified']==200,'Step40 incomplete')
    check(report('Step37C')['runs']==16,'Step37C incomplete')
    # Check previously recorded fingerprints (including the cached matrices).
    for step in ['Step40','Step36']:
        m=read(RESULTS/step/f'{step}_Input_SHA256_Manifest.csv',dtype=str)
        for r in m.itertuples(index=False):
            p=PHASE/r.Path
            check(p.is_file() and sha(p)==r.SHA256,f'Prior input hash mismatch: {p}')
            inputs.add(p)
    genes=read(RESULTS/'Step36'/'Step36_Gene_Order.csv',dtype=str,keep_default_na=False).Gene_Symbol.tolist()
    check(len(genes)==len(set(genes))==N,'Gene universe mismatch')
    lm=read(RESULTS/'Step38'/'Step38_Best_Partition_Memberships.csv',dtype={'Gene_Symbol':str},keep_default_na=False)
    wm=read(RESULTS/'Step37C'/'Step37C_All_Module_Membership.csv',dtype={'Gene_Symbol':str,'Module':str},keep_default_na=False)
    s40=read(RESULTS/'Step40'/'Step40_Algorithm_Summary.csv')
    parts={}; inventory=[]; mats={}
    for ds,cond in itertools.product(DATASETS,CONDITIONS):
        network=f'{ds}_{cond}_Raw_Pearson'
        t=lm[(lm.Network==network)&(lm.Strategy=='MATCHED_DENSITY')&(lm.Algorithm=='Leiden')]
        q=s40[(s40.Network==network)&(s40.Strategy=='MATCHED_DENSITY')&(s40.Algorithm=='Leiden')&(s40.Weight_Mode=='Weighted')]
        check(len(q)==1 and set(t.Seed)=={int(q.iloc[0].Best_Seed)},'Leiden seed mismatch')
        check(len(t)==N and set(t.Gene_Symbol)==set(genes),'Leiden gene mismatch')
        lab=t.set_index('Gene_Symbol').loc[genes].Community_ID.to_numpy(int)
        parts[(METHODS[0],ds,cond)]=modules(lab)
        check(len(parts[(METHODS[0],ds,cond)])==int(q.iloc[0].NonSingleton_Communities),'Leiden module count mismatch')
        t=wm[(wm.Dataset==ds)&(wm.Condition==cond)&(wm.Variant=='Raw')&(wm.Power==10)]
        check(len(t)==N and set(t.Gene_Symbol)==set(genes),'WGCNA gene mismatch')
        lab=t.set_index('Gene_Symbol').loc[genes].Module.to_numpy(str)
        check(np.all(lab!=''),'Empty WGCNA labels')
        parts[(METHODS[1],ds,cond)]=modules(lab,'grey')
        for method in METHODS:
            groups=parts[(method,ds,cond)]
            check(sum(map(len,groups.values()))<=N,'Overlapping modules')
            for k,i in groups.items():
                inventory.append(dict(Method=method,Dataset=ds,Condition=cond,Module=k,Size=len(i),Focus=len(i)>=MIN_FOCUS))
        for v in (VARIANTS if ds=='GSE32863' else ['Raw']):
            p=RESULTS/'Step33B'/f'Step33B_{ds}_{cond}_{v}.npz';inputs.add(p)
            with np.load(p,allow_pickle=False) as z:
                check(z['genes'].tolist()==genes,f'Cached gene order mismatch: {p}')
                a=z['pearson'].astype(float)
            check(a.shape==(N,N) and np.isfinite(a).all() and np.allclose(a,a.T,atol=1e-7) and np.allclose(np.diag(a),1,atol=1e-7) and np.max(np.abs(a))<=1+1e-7,'Invalid correlation matrix')
            mats[(ds,cond,v)]=a
    rows=[]; fixed=[]; best=[]; mapping=[]
    for method,cond in itertools.product(METHODS,CONDITIONS):
        a=parts[(method,'GSE19804',cond)]; b=parts[(method,'GSE32863',cond)]
        rows.extend(overlap_rows(a,b,method,cond,N))
        for k,i in a.items():
            dm,db,dvec,ds=coherence(mats[('GSE19804',cond,'Raw')],i)
            for v in VARIANTS:
                vm,vb,vvec,vs=coherence(mats[('GSE32863',cond,v)],i)
                fixed.append(dict(Method=method,Condition=cond,Discovery_Module=k,Size=len(i),Focus=len(i)>=MIN_FOCUS,Validation_Variant=v,
                    Discovery_Mean_Within_R=dm,Discovery_Mean_Between_R=db,Discovery_Within_Minus_Between=dm-db,
                    Validation_Mean_Within_R=vm,Validation_Mean_Between_R=vb,Validation_Within_Minus_Between=vm-vb,
                    Within_R_Change=vm-dm,Within_Pair_R_Spearman=rho(dvec,vvec),Within_Connectivity_Spearman=rho(ds,vs)))
            for g in i: mapping.append(dict(Method=method,Condition=cond,Discovery_Module=k,Gene_Symbol=genes[g],Module_Size=len(i),Focus=len(i)>=MIN_FOCUS))
        print(f'{method} / {cond}: discovery modules={len(a)}, validation modules={len(b)}, overlap tests={len(a)*len(b)}',flush=True)
    ov=pd.DataFrame(rows); check(len(ov)>0,'No overlap tests')
    # All tested module pairs included in BH, including zero overlap. Separate
    # method/tissue families, plus conservative global family for transparency.
    ov['FDR_Within_Method_Condition']=ov.groupby(['Method','Condition'])['P_Overlap'].transform(lambda x: bh(x.to_numpy()))
    ov['FDR_Global']=bh(ov.P_Overlap.to_numpy())
    ov['Significant_Global']=ov.FDR_Global<.05
    for (m,c,k),g in ov.groupby(['Method','Condition','Discovery_Module']):
        z=g.sort_values(['Jaccard','P_Overlap','Validation_Module'],ascending=[False,True,True]).iloc[0].to_dict()
        z['Any_Global_FDR_Significant']=bool(g.Significant_Global.any())
        z['Significant_Partners']=int(g.Significant_Global.sum())
        best.append(z)
    f=pd.DataFrame(fixed); best=pd.DataFrame(best)
    check(len(f)==3*len(best),'Fixed-module accounting mismatch')
    # Merge raw and adjusted coherence side by side for sensitivity review.
    wide=f.pivot(index=['Method','Condition','Discovery_Module','Size','Focus'],columns='Validation_Variant',values=['Validation_Mean_Within_R','Validation_Within_Minus_Between','Within_Connectivity_Spearman']).reset_index()
    wide.columns=['_'.join(str(y) for y in x if y!='') if isinstance(x,tuple) else x for x in wide.columns]
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'Module_Inventory':pd.DataFrame(inventory),'All_Module_Overlap_Tests':ov,'Best_Overlap_Per_Discovery_Module':best,'Fixed_Discovery_Module_Coexpression':f,'Technical_Sensitivity':wide,'Discovery_Module_Memberships':pd.DataFrame(mapping),'Input_SHA256_Manifest':pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in sorted(inputs)])}
    for k,t in tables.items(): t.to_csv(OUT/f'Step41_{k}.csv',index=False)
    raw=f[f.Validation_Variant=='Raw']
    summary=best.merge(raw,on=['Method','Condition','Discovery_Module'],validate='one_to_one',suffixes=('','_Coexpression'))
    summary['Focus_Discovery']=summary.Discovery_Size>=MIN_FOCUS
    summary['Positive_Validation_Coherence']=summary.Validation_Within_Minus_Between>0
    summary.to_csv(OUT/'Step41_Integrated_Module_Evidence.csv',index=False)
    report_data=dict(gene_universe=N,methods=METHODS,overlap_tests=len(ov),global_significant_pairs=int(ov.Significant_Global.sum()),discovery_modules=len(best),fixed_module_evaluations=len(f),focus_min_genes=MIN_FOCUS,focus_modules=int(summary.Focus_Discovery.sum()),limitations=['Fixed discovery memberships evaluated in a separate cohort; common-gene availability used upstream.','Overlap tests assume random gene-set membership conditional on sizes; dependent, data-driven modules make FDR exploratory, not patient-level inference.','No formal WGCNA modulePreservation Zsummary or patient-resampling test.','All 1000 genes form overlap background, including grey and isolates; only non-singleton assigned modules are tested.','Best overlap is descriptive and not a one-to-one matching. Global BH covers every tested pair; focus size is descriptive only.','Within-minus-between uses signed Pearson means; correlation and connectivity concordance are descriptive, not independent-edge tests.','Discovery technical effects unknown; adjusted validation matrices are sensitivity analyses only.','No modules are automatically declared biologically validated.'])
    (OUT/'Step41_Report.json').write_text(json.dumps(report_data,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 41 REPORT ===')
    print(f'Gene universe: {N} | overlap tests: {len(ov)} | globally FDR<0.05 pairs: {ov.Significant_Global.sum()}')
    print(f'Discovery modules: {len(best)} | fixed-module evaluations: {len(f)} | focus modules (>=30 genes): {summary.Focus_Discovery.sum()}')
    for (m,c),g in summary.groupby(['Method','Condition']):
        h=g[g.Focus_Discovery]
        print(f'{m} / {c}: focus={len(h)} | any significant overlap={h.Any_Global_FDR_Significant.sum()} | positive validation within-minus-between={h.Positive_Validation_Coherence.sum()} | median best Jaccard={h.Jaccard.median():.4f}')
    print('Formal preservation significance: NOT TESTED | no reclustering or correlation matrix recomputation')
    print('Output:',OUT)
    print('STEP 41 COMPLETED - NEXT: MODULE ENRICHMENT AFTER EVIDENCE REVIEW')

if __name__=='__main__': main()
