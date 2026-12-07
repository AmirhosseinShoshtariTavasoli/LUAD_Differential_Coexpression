"""Step40: compare cached community assignments. No algorithm reruns.
Weighted and binary modularity are evaluated separately; WGCNA comparisons
use shared assigned non-isolated genes and do not rank WGCNA by modularity.
"""
from pathlib import Path
import hashlib, itertools, json
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

PHASE = Path(__file__).resolve().parent.parent
RESULTS = PHASE / 'Results'
OUT = RESULTS / 'Step40'
SEEDS = set(range(42,47))
KEY = ['Network','Strategy','Algorithm']
GRAPH = ['Network','Strategy']
SHA = 'ee3c3b735ba6593d5a6af155e599403e697f498b290dc75a39ff0e3ab90b07de'

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def agreement(a,b,mask):
    a,b=np.asarray(a)[mask],np.asarray(b)[mask]
    if len(a)<2: return {'Compared_Genes':len(a),'ARI':np.nan,'NMI':np.nan}
    return {'Compared_Genes':len(a),'ARI':adjusted_rand_score(a,b),
            'NMI':normalized_mutual_info_score(a,b,average_method='arithmetic')}

def as_bool(x):
    s=x.astype(str).str.lower()
    check(s.isin(['true','false']).all(),'Invalid Boolean field')
    return s.eq('true').to_numpy()

def partition_metrics(labels, a,b,w):
    # Re-evaluate the saved partition, not the optimization algorithm.
    _, ids=np.unique(labels,return_inverse=True)
    n=len(ids); total=w.sum()
    check(total>0,'Graph without edges')
    degree=np.bincount(np.r_[a,b],weights=np.r_[w,w],minlength=n)
    volumes=np.bincount(ids,weights=degree)
    q=w[ids[a]==ids[b]].sum()/total-np.sum((volumes/(2*total))**2)
    sizes=np.bincount(ids)
    return float(q),len(sizes),int((sizes>1).sum()),int(sizes[sizes>1].sum())

def main():
    print('STEP 40 - CACHED ALGORITHM COMPARISON',flush=True)
    inputs=set()
    def read(p,**kwargs):
        inputs.add(p); return pd.read_csv(p,**kwargs)
    def report(step):
        p=RESULTS/step/f'{step}_Report.json';inputs.add(p)
        return json.loads(p.read_text(encoding='utf-8'))
    check(report('Step38')['runs']==80,'Step38 incomplete')
    r39=report('Step39B')
    check(r39['runs']==120 and r39['acla_runs']==40 and r39['source_sha256']==SHA and not r39['source_modified'],'Step39B incomplete or changed source')
    check(report('Step37C')['runs']==16,'Step37C incomplete')
    # Verify original recorded input fingerprints from both benchmarks.
    for step in ['Step38','Step39B']:
        m=read(RESULTS/step/f'{step}_Input_SHA256_Manifest.csv',dtype=str)
        for row in m.itertuples(index=False):
            p=PHASE/row.Path
            check(p.is_file() and sha(p)==row.SHA256,f'Prior input hash mismatch: {p}')
            inputs.add(p)
    genes=read(RESULTS/'Step36'/'Step36_Gene_Order.csv',dtype=str,keep_default_na=False).Gene_Symbol.tolist()
    check(len(genes)==len(set(genes))==1000,'Gene universe mismatch')
    ix={g:i for i,g in enumerate(genes)}
    topo=read(RESULTS/'Step36'/'Step36_Primary_Topology_Summary.csv')
    check(len(topo)==8 and not topo.duplicated(GRAPH).any(),'Graph inventory mismatch')
    cache={}; combined=[]; seed_pairs=[]; winners=[]; comparisons=[]; wgc=[]; wstab=[]; init_rows=[]
    for mode,step,count,algos in [('Weighted','Step38',80,{'Louvain','Leiden'}),('Binary','Step39B',120,{'Louvain','Leiden','Historical_ACLA'})]:
        path=RESULTS/step
        runs=read(path/f'{step}_All_{count}_Runs.csv')
        mem=read(path/f'{step}_All_Run_Memberships.csv.gz',dtype={'Gene_Symbol':str},keep_default_na=False)
        best=read(path/f'{step}_Best_Partition_Memberships.csv',dtype={'Gene_Symbol':str},keep_default_na=False)
        check(len(runs)==count and set(runs.Algorithm)==algos and not runs.duplicated(KEY+['Seed']).any(),'Run inventory mismatch')
        check(len(mem)==count*1000 and not mem.duplicated(KEY+['Seed','Gene_Symbol']).any(),'Membership inventory mismatch')
        check(len(best)==count//5*1000 and not best.duplicated(KEY+['Gene_Symbol']).any(),'Best inventory mismatch')
        for (network,strategy),rr in runs.groupby(GRAPH,sort=True):
            s=topo[(topo.Network==network)&(topo.Strategy==strategy)]
            check(len(s)==1,'Unknown graph'); s=s.iloc[0]
            e=read(RESULTS/'Step36'/'Networks'/f'{network}_{strategy}_Edges.csv.gz',dtype={'Gene_A':str,'Gene_B':str},keep_default_na=False)
            a=e.Gene_A.map(ix).to_numpy(int); b=e.Gene_B.map(ix).to_numpy(int)
            original=e.Weight.to_numpy(float); w=original if mode=='Weighted' else np.ones(len(a))
            check(len(a)==int(s.Edges) and np.all(a!=b) and np.isfinite(original).all() and (original>0).all(),'Invalid graph')
            active=np.bincount(np.r_[a,b],minlength=1000)>0
            check((~active).sum()==int(s.Isolates),'Isolate count mismatch')
            graphkey=(network,strategy)
            if graphkey not in cache: cache[graphkey]={'active':active,'parts':{},'dataset':str(s.Dataset),'condition':str(s.Condition)}
            for alg, ar in rr.groupby('Algorithm'):
                check(set(ar.Seed)==SEEDS,'Missing seed')
                labels={}
                for row in ar.itertuples(index=False):
                    m=mem[(mem.Network==network)&(mem.Strategy==strategy)&(mem.Algorithm==alg)&(mem.Seed==row.Seed)]
                    check(len(m)==1000 and set(m.Gene_Symbol)==set(genes),'Missing genes')
                    m=m.set_index('Gene_Symbol').loc[genes]
                    lab=m.Community_ID.to_numpy(int); labels[row.Seed]=lab
                    check(np.array_equal(as_bool(m.Isolate),~active),'Isolate mismatch')
                    q,k,non,cov=partition_metrics(lab,a,b,w)
                    check(abs(q-row.Modularity)<1e-9 and k==row.Communities and non==row.NonSingleton_Communities and cov==row.Genes_In_NonSingleton_Communities,'Saved partition metrics mismatch')
                scores=[]
                for i,j in itertools.combinations(sorted(SEEDS),2):
                    z=agreement(labels[i],labels[j],active); scores.append(z)
                    seed_pairs.append(dict(Network=network,Strategy=strategy,Weight_Mode=mode,Algorithm=alg,Seed_A=i,Seed_B=j,**z))
                win=ar.sort_values(['Modularity','Seed'],ascending=[False,True]).iloc[0]
                m=best[(best.Network==network)&(best.Strategy==strategy)&(best.Algorithm==alg)]
                check(len(m)==1000 and set(m.Gene_Symbol)==set(genes) and set(m.Seed)=={win.Seed},'Selected seed mismatch')
                lab=m.set_index('Gene_Symbol').loc[genes].Community_ID.to_numpy(int)
                check(np.array_equal(lab,labels[win.Seed]),'Best partition mismatch')
                cache[graphkey]['parts'][(mode,alg)]=lab
                combined.append(dict(Network=network,Dataset=s.Dataset,Condition=s.Condition,Strategy=strategy,Weight_Mode=mode,Algorithm=alg,Best_Seed=int(win.Seed),Best_Q=win.Modularity,Mean_Q=ar.Modularity.mean(),SD_Q=ar.Modularity.std(),NonSingleton_Communities=int(win.NonSingleton_Communities),Singleton_Communities=int(win.Singleton_Communities),Coverage_Percent=win.Genes_In_NonSingleton_Communities/10,Disconnected_Communities=int(win.Disconnected_Communities),Mean_Runtime_Seconds=ar.Runtime_Seconds.mean(),Mean_Seed_ARI=np.mean([z['ARI'] for z in scores]),Mean_Seed_NMI=np.mean([z['NMI'] for z in scores])))
            print(f'Verified {mode}: {network} {strategy}',flush=True)
    summary=pd.DataFrame(combined)
    check(len(summary)==40 and len(seed_pairs)==400 and len(cache)==8,'Benchmark accounting mismatch')
    for keys,g in summary.groupby(GRAPH+['Weight_Mode']):
        q=g.Best_Q.max()
        for row in g.itertuples(index=False):
            winners.append(dict(Network=keys[0],Strategy=keys[1],Weight_Mode=keys[2],Algorithm=row.Algorithm,Best_Q=row.Best_Q,Gap_From_Best=q-row.Best_Q,Best_Or_Tied=abs(q-row.Best_Q)<=1e-10))
    # Compare partitions on the same non-isolated genes, including cross-weight comparisons.
    for (network,strategy),c in cache.items():
        for (ka,la),(kb,lb) in itertools.combinations(c['parts'].items(),2):
            comparisons.append(dict(Network=network,Strategy=strategy,Mode_A=ka[0],Algorithm_A=ka[1],Mode_B=kb[0],Algorithm_B=kb[1],**agreement(la,lb,c['active'])))
    # WGCNA coverage, and pairwise agreement only on mutually eligible genes.
    wm=read(RESULTS/'Step37C'/'Step37C_All_Module_Membership.csv',dtype={'Gene_Symbol':str,'Module':str},keep_default_na=False)
    ws=read(RESULTS/'Step37C'/'Step37C_Module_Summary.csv')
    check(len(wm)==16000 and len(ws)==16 and not wm.duplicated(['Dataset','Condition','Variant','Power','Gene_Symbol']).any(),'WGCNA inventory mismatch')
    def wlabels(ds,cond,v,power):
        t=wm[(wm.Dataset==ds)&(wm.Condition==cond)&(wm.Variant==v)&(wm.Power==power)]
        check(len(t)==1000 and set(t.Gene_Symbol)==set(genes),'WGCNA gene mismatch')
        lab=t.set_index('Gene_Symbol').loc[genes].Module.to_numpy(str)
        check(np.all(lab!=''),'Empty WGCNA label')
        z=ws[(ws.Dataset==ds)&(ws.Condition==cond)&(ws.Variant==v)&(ws.Power==power)]
        check(len(z)==1 and (lab!='grey').sum()==int(z.iloc[0].Assigned_Genes) and len(set(lab)-{'grey'})==int(z.iloc[0].Final_Modules),'WGCNA module accounting mismatch')
        return lab
    for (network,strategy),c in cache.items():
        lab=wlabels(c['dataset'],c['condition'],'Raw',10)
        for (mode,alg),other in c['parts'].items():
            mask=(lab!='grey')&c['active']
            wgc.append(dict(Network=network,Strategy=strategy,Weight_Mode=mode,Algorithm=alg,WGCNA_Assigned=int((lab!='grey').sum()),Graph_NonIsolates=int(c['active'].sum()),**agreement(lab,other,mask)))
    for ds,cond in itertools.product(['GSE19804','GSE32863'],['Normal','Tumor']):
        lab=wlabels(ds,cond,'Raw',10)
        variants=[('Raw',8),('Raw',13)]+([('Batch',10),('Batch_x_Beadchip',10)] if ds=='GSE32863' else [])
        for v,power in variants:
            other=wlabels(ds,cond,v,power)
            wstab.append(dict(Dataset=ds,Condition=cond,Variant=v,Power=power,Primary_Assigned=int((lab!='grey').sum()),Sensitivity_Assigned=int((other!='grey').sum()),**agreement(lab,other,(lab!='grey')&(other!='grey'))))
    # Independently inspect initial versus final saved A-CLA partitions.
    ac=read(RESULTS/'Step39B'/'Step39B_All_120_Runs.csv'); ac=ac[ac.Algorithm=='Historical_ACLA']
    im=read(RESULTS/'Step39B'/'Step39B_ACLA_Initial_Final_Memberships.csv.gz',dtype={'Gene_Symbol':str},keep_default_na=False)
    check(len(ac)==40 and len(im)==40000 and not im.duplicated(GRAPH+['Seed','Gene_Symbol']).any(),'A-CLA initialization inventory mismatch')
    for r in ac.itertuples(index=False):
        t=im[(im.Network==r.Network)&(im.Strategy==r.Strategy)&(im.Seed==r.Seed)]
        check(len(t)==1000 and set(t.Gene_Symbol)==set(genes),'A-CLA initial/final missing genes')
        t=t.set_index('Gene_Symbol').loc[genes]; active=cache[(r.Network,r.Strategy)]['active']
        check(np.array_equal(as_bool(t.Isolate),~active),'Initializer isolate mismatch')
        z=agreement(t.Initial_Community_ID,t.Final_Community_ID,active)
        check(abs(z['ARI']-r.Initial_ARI_NonIsolates)<1e-9 and abs(r.Modularity-r.Initial_Q-r.Delta_Q)<1e-9,'A-CLA initialization metrics mismatch')
        init_rows.append(dict(Network=r.Network,Strategy=r.Strategy,Seed=r.Seed,Initial_Q=r.Initial_Q,Final_Q=r.Modularity,Delta_Q=r.Delta_Q,Improved=r.Delta_Q>1e-6,Initializer_Only_Seconds=r.Initial_Only_Runtime_Seconds,Full_Runtime_Seconds=r.Runtime_Seconds,**z))
    init=pd.DataFrame(init_rows)
    check(int(init.Improved.sum())==r39['improved_acla_runs'],'A-CLA improvement count mismatch')
    check(len(comparisons)==80 and len(wgc)==40 and len(wstab)==12,'Agreement accounting mismatch')
    win=pd.DataFrame(winners)
    win_counts=win.groupby(['Weight_Mode','Algorithm'],as_index=False).Best_Or_Tied.sum()
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'Algorithm_Summary':summary,'Modularity_Ranking_Within_Mode':win,'Best_Or_Tied_Counts':win_counts,'Seed_Pair_Agreement':pd.DataFrame(seed_pairs),'Graph_Partition_Agreement':pd.DataFrame(comparisons),'WGCNA_Graph_Agreement':pd.DataFrame(wgc),'WGCNA_Sensitivity_Agreement':pd.DataFrame(wstab),'ACLA_Initialization_Audit':init,'Input_SHA256_Manifest':pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in sorted(inputs)])}
    for name,t in tables.items(): t.to_csv(OUT/f'Step40_{name}.csv',index=False)
    result=dict(graphs=8,cached_runs_verified=200,graph_algorithm_summaries=40,acla_improvements=int(init.Improved.sum()),acla_runs=40,graph_agreements=80,wgcna_graph_agreements=40,wgcna_sensitivity_agreements=12,limitations=['No algorithms or correlations rerun; no inferential tests.','Q ranked only within the same graph and weight mode.','WGCNA comparisons exclude grey and graph isolates; WGCNA sensitivity excludes grey in either partition. Coverage must be interpreted alongside agreement.','Historical A-CLA is initialized by python-louvain; benchmark Louvain uses NetworkX.','Best seed is descriptive; runtime reflects these implementations and hardware.','Biological validity and cross-cohort preservation remain untested.'],downstream_proposal='Weighted Leiden at matched density for primary graph-based modules, WGCNA beta 10 as complementary independent clustering method; retain all other results for sensitivity.')
    (OUT/'Step40_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 40 REPORT ===')
    print('Cached runs verified: 200 | graph comparisons: 80 | seed comparisons: 400')
    print(win_counts.to_string(index=False))
    print('\nMEAN DESCRIPTIVE METRICS ACROSS EIGHT GRAPHS (not pooled Q ranking):')
    print(summary.groupby(['Weight_Mode','Algorithm'])[['Mean_Seed_ARI','Mean_Seed_NMI','Mean_Runtime_Seconds','Coverage_Percent']].mean().to_string(float_format=lambda x:f'{x:.5f}'))
    print(f'\nA-CLA improved: {int(init.Improved.sum())}/40 | mean initializer ARI: {init.ARI.mean():.6f}')
    print('WGCNA comparisons: 40 | WGCNA sensitivity: 12')
    print('Output:',OUT)
    print('STEP 40 COMPLETED - NEXT: CROSS-COHORT MODULE VALIDATION')

if __name__=='__main__': main()
