"""Step43: fixed-discovery-module hubs, descriptive cross-cohort support.
Uses existing graphs, correlations, WGCNA memberships, ORA and DE evidence.
No reclustering, correlation estimation, enrichment or DE tests.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

PHASE=Path(__file__).resolve().parent.parent
PROJECT=PHASE.parent
R=PHASE/'Results'
OUT=R/'Step43'
KEY=['Method','Condition','Discovery_Module']
VARIANTS=['Raw','Batch','Batch_x_Beadchip']

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def flag(s):
    v=s.astype(str).str.lower().str.strip()
    check(v.isin(['true','false','1','0']).all(),'Invalid Boolean column')
    return v.isin(['true','1'])

def connectivity(a,idx):
    sub=a[np.ix_(idx,idx)].copy(); np.fill_diagonal(sub,0)
    return sub.sum(axis=1),np.count_nonzero(sub>0,axis=1)

def ranks(x):
    check(np.isfinite(x).all(),'Invalid connectivity')
    return rankdata(-x,method='min').astype(int)

def top(x,fraction):
    # Include boundary ties but never designate a zero-strength gene as hub.
    return (ranks(x)<=int(np.ceil(len(x)*fraction)))&(x>0)

def rho(a,b):
    return float(spearmanr(a,b).statistic) if np.ptp(a)>0 and np.ptp(b)>0 else np.nan

def main():
    print('STEP 43 - FIXED-MODULE HUB GENE PRIORITIZATION',flush=True)
    inputs=set()
    def read(p,**kw):
        inputs.add(p); return pd.read_csv(p,keep_default_na=False,**kw)
    def report(step):
        p=R/step/f'{step}_Report.json';inputs.add(p);return json.loads(p.read_text(encoding='utf-8'))
    check(report('Step41')['focus_modules']==34,'Step41 incomplete')
    q=report('Step42');check(q['focus_modules']==34 and q['global_significant_tests']==337,'Step42 incomplete')
    # Validate upstream source fingerprints using paths relative to their original roots.
    for step,root in [('Step41',PHASE),('Step42',PROJECT)]:
        for row in read(R/step/f'{step}_Input_SHA256_Manifest.csv',dtype=str).itertuples(index=False):
            p=root/row.Path;check(p.is_file() and sha(p)==row.SHA256,f'Prior input hash mismatch: {p}');inputs.add(p)
    genes=read(R/'Step36'/'Step36_Gene_Order.csv',dtype=str).Gene_Symbol.tolist()
    n=len(genes);check(n==len(set(genes))==1000,'Gene order mismatch'); pos={g:i for i,g in enumerate(genes)}
    mem=read(R/'Step41'/'Step41_Discovery_Module_Memberships.csv',dtype=str)
    mem=mem[flag(mem.Focus)].copy()
    mod=read(R/'Step42'/'Step42_Module_Integrated_Summary.csv',dtype={'Discovery_Module':str})
    check(len(mod)==34 and not mod.duplicated(KEY).any(),'Module summary mismatch')
    check(set(mem.groupby(KEY).groups)==set(mod[KEY].itertuples(index=False,name=None)),'Focus module mismatch')
    sig=read(R/'Step42'/'Step42_Global_Significant_Pathways.csv',dtype={'Discovery_Module':str})
    check(len(sig)==337,'Enrichment count mismatch')
    pathway_counts={}
    for r in sig.itertuples(index=False):
        for g in r.Overlap_Genes.split(';'):
            if g: pathway_counts[(r.Method,r.Condition,r.Discovery_Module,g)]=pathway_counts.get((r.Method,r.Condition,r.Discovery_Module,g),0)+1
    # Link the two original symbols through the accepted Step32C mappings, not guessed aliases.
    maps={}
    for ds in ['GSE19804','GSE32863']:
        a=read(R/'Step32C'/f'Step32C_{ds}_Mapping_Audit.csv',dtype=str);a=a[flag(a.Eligible)]
        check(a.Original_Symbol.is_unique and a.Approved_Symbol.is_unique,'Nonunique accepted mapping')
        maps[ds]=a.set_index('Original_Symbol').Approved_Symbol.to_dict()
    de=read(PROJECT/'phase 3'/'Results'/'Step29'/'Step29_All_640_Replicated_Gene_Priorities.csv',dtype=str)
    check(len(de)==640 and de.Gene_Symbol.is_unique,'Step29 priority table mismatch')
    de_map={}; excluded=0
    for r in de.itertuples(index=False):
        g=maps['GSE19804'].get(r.Gene_Symbol); v=maps['GSE32863'].get(r.Validation_Gene_Symbol)
        if g is None or g!=v: excluded+=1;continue
        if g not in pos: continue
        check(g not in de_map,'DE canonical collision')
        de_map[g]=r
    wm=read(R/'Step37C'/'Step37C_All_Module_Membership.csv',dtype={'Gene_Symbol':str,'Module':str})
    mats={}; graph={}
    for ds in ['GSE19804','GSE32863']:
        for c in ['Normal','Tumor']:
            for v in (['Raw'] if ds=='GSE19804' else VARIANTS):
                k=(ds,c,v); p=R/'Step33B'/f'Step33B_{ds}_{c}_{v}.npz';inputs.add(p)
                with np.load(p,allow_pickle=False) as z:
                    check(z['genes'].tolist()==genes,'Matrix gene order mismatch'); a=z['pearson'].astype(float)
                check(a.shape==(n,n) and np.isfinite(a).all() and np.allclose(a,a.T,atol=1e-8) and np.allclose(np.diag(a),1,atol=1e-8) and np.max(np.abs(a))<=1+1e-8,'Invalid correlation matrix')
                mats[k]=((1+np.clip(a,-1,1))/2)**10; np.fill_diagonal(mats[k],0)
                p=R/'Step36'/'Networks'/f'{ds}_{c}_{v}_Pearson_MATCHED_DENSITY_Edges.csv.gz'
                e=read(p,dtype={'Gene_A':str,'Gene_B':str});check(len(e)==9990,'Matched density edge count mismatch')
                i=e.Gene_A.map(pos).to_numpy(int);j=e.Gene_B.map(pos).to_numpy(int);w=e.Weight.to_numpy(float)
                check(np.all(i<j) and len(set(zip(i,j)))==9990 and np.all(w>0) and np.allclose(w,a[i,j],rtol=1e-7,atol=1e-8),'Edge verification failed')
                g=np.zeros((n,n));g[i,j]=w;g[j,i]=w;graph[k]=g
    records=[]; summaries=[]
    for key,group in mem.groupby(KEY,sort=True):
        method,c,m=key;meta=mod.set_index(KEY).loc[key]
        symbols=sorted(group.Gene_Symbol.tolist(),key=pos.get);idx=np.array([pos[g] for g in symbols]); size=len(idx)
        check(size==int(meta.Module_Size) and size>=30 and len(set(symbols))==size,'Module membership mismatch')
        check(method in ['Weighted_Leiden_2pct','WGCNA_Beta10'],'Unexpected method')
        A=graph if method=='Weighted_Leiden_2pct' else mats
        d,degree=connectivity(A['GSE19804',c,'Raw'],idx);dr=ranks(d);dh=top(d,.10)
        vv={v:connectivity(A['GSE32863',c,v],idx)[0] for v in VARIANTS}
        vr={v:ranks(x) for v,x in vv.items()};vh={v:top(x,.20) for v,x in vv.items()}
        robust=dh & np.logical_and.reduce(list(vh.values()))
        if method=='WGCNA_Beta10':
            z=wm[(wm.Dataset=='GSE19804')&(wm.Condition==c)&(wm.Variant=='Raw')&(wm.Power==10)&(wm.Module==m)].set_index('Gene_Symbol')
            check(set(z.index)==set(symbols) and z.index.is_unique,'WGCNA membership mismatch')
            z=z.loc[symbols];check(np.allclose(d,pd.to_numeric(z.kWithin),rtol=1e-6,atol=1e-7),'Saved WGCNA kWithin mismatch')
            kme=pd.to_numeric(z.kME).to_numpy(float)
        else: kme=np.full(size,np.nan)
        for i,g in enumerate(symbols):
            r=de_map.get(g); row=dict(zip(KEY,key));row.update(Gene_Symbol=g,Module_Size=size,Discovery_Strength=d[i],Discovery_Within_Degree=degree[i],Discovery_Rank=dr[i],Discovery_Top10pct=bool(dh[i]),Discovery_kME=kme[i],Robust_Hub=bool(robust[i]),Significant_Module_Pathways=int(meta.Global_Significant),Gene_Significant_Pathway_Count=pathway_counts.get((*key,g),0),Replicated_DE_Evidence=r is not None,DE_Priority_Tier=r.Priority_Tier if r else '',DE_Discovery_logFC=r.Discovery_logFC if r else '',DE_Validation_Adjusted_logFC=r.Adjusted_logFC if r else '',DE_Min_Abs_logFC=r.Conservative_Min_Abs_log2FC_3_Models if r else '')
            for v in VARIANTS: row.update({f'Validation_{v}_Strength':vv[v][i],f'Validation_{v}_Rank':vr[v][i],f'Validation_{v}_Top20pct':bool(vh[v][i])})
            records.append(row)
        summaries.append(dict(zip(KEY,key),Module_Size=size,Discovery_Hubs=int(dh.sum()),Robust_Hubs=int(robust.sum()),Raw_Top20_Hubs=int((dh&vh['Raw']).sum()),Significant_Module_Pathways=int(meta.Global_Significant),**{f'Rank_Spearman_{v}':rho(d,vv[v]) for v in VARIANTS}))
    allgenes=pd.DataFrame(records);s=pd.DataFrame(summaries);check(len(s)==34,'Module count mismatch')
    hubs=allgenes[allgenes.Discovery_Top10pct].copy(); robust=hubs[hubs.Robust_Hub].copy()
    # Keep module-specific evidence; no arbitrary composite score or cross-method Q comparison.
    order=KEY+['Discovery_Rank','Gene_Symbol']; allgenes=allgenes.sort_values(order);hubs=hubs.sort_values(order);robust=robust.sort_values(order)
    if len(robust):
        unique=robust.groupby(['Condition','Gene_Symbol']).agg(Methods=('Method',lambda x:';'.join(sorted(set(x)))),Method_Count=('Method','nunique'),Replicated_DE_Evidence=('Replicated_DE_Evidence','any'),Any_Significant_Pathway_Membership=('Gene_Significant_Pathway_Count',lambda x:bool((x>0).any())),Best_Discovery_Rank=('Discovery_Rank','min')).reset_index().sort_values(['Condition','Method_Count','Replicated_DE_Evidence','Best_Discovery_Rank','Gene_Symbol'],ascending=[True,False,False,True,True])
    else: unique=pd.DataFrame(columns=['Condition','Gene_Symbol','Methods','Method_Count','Replicated_DE_Evidence','Any_Significant_Pathway_Membership','Best_Discovery_Rank'])
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'All_Focus_Module_Genes':allgenes,'Discovery_Hubs':hubs,'Robust_Hub_Memberships':robust,'Unique_Robust_Hubs_By_Condition':unique,'Module_Hub_Summary':s,'Input_SHA256_Manifest':pd.DataFrame([dict(Path=str(p.relative_to(PROJECT)),SHA256=sha(p)) for p in sorted(inputs)])}
    for k,t in tables.items():t.to_csv(OUT/f'Step43_{k}.csv',index=False)
    result=dict(focus_modules=len(s),module_gene_memberships=len(allgenes),discovery_hub_memberships=len(hubs),robust_hub_memberships=len(robust),unique_condition_gene_hubs=len(unique),unique_robust_gene_symbols=int(unique.Gene_Symbol.nunique()),phase3_DE_network_genes=len(de_map),phase3_DE_mapping_unresolved_or_discordant=excluded,limitations=['Top 10% discovery and top 20% all three validation variants, ties included, positive strength required; exploratory thresholds.','Fixed discovery membership; Leiden uses existing 2% weighted edges, WGCNA uses signed beta10 adjacency. kME only for original discovery WGCNA modules.','Validation is descriptive, not statistical hub preservation. Technical adjustment not available for discovery.','Replicated DE evidence linked only when both accepted original-symbol mappings agree; no match is not evidence of no DE.','Hub status does not establish causal importance, biomarker utility or clinical validity.'])
    (OUT/'Step43_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 43 REPORT ===')
    print(f'Focus modules: {len(s)} | module-gene memberships: {len(allgenes)} | Phase3 replicated DE genes in network: {len(de_map)}')
    print(f'Discovery hub memberships: {len(hubs)} | robust hub memberships: {len(robust)} | distinct robust gene symbols: {unique.Gene_Symbol.nunique()}')
    print(s.groupby(['Method','Condition'])[['Discovery_Hubs','Raw_Top20_Hubs','Robust_Hubs']].sum().to_string())
    print(f'Robust condition-gene pairs: {len(unique)} | both methods: {int((unique.Method_Count==2).sum())} | DE-supported: {int(unique.Replicated_DE_Evidence.sum())}')
    print(unique.head(20).to_string(index=False))
    print('Hub preservation significance: NOT TESTED | no new clustering, DE or enrichment')
    print(f'Output: {OUT}\nSTEP 43 COMPLETED - NEXT: DIFFERENTIAL NETWORK REWIRING')

if __name__=='__main__':main()
