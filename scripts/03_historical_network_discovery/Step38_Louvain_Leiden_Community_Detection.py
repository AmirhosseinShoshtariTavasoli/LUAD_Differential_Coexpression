"""Step38: weighted modularity baselines on the eight primary Step36 graphs.
Use five prespecified seeds; keep all runs and singleton nodes. No new correlations.
"""
from pathlib import Path
import hashlib
import itertools
import json
import random
import time
import sys
import numpy as np
import pandas as pd
import networkx as nx
from sklearn.metrics import adjusted_rand_score
try:
    import igraph as ig
except ImportError:
    ig = None

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE / 'Results' / 'Step36'
OUT = PHASE / 'Results' / 'Step38'
SEEDS = [42, 43, 44, 45, 46]
STRATEGIES = ['FIXED_R', 'MATCHED_DENSITY']


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def canonical(groups, n):
    groups = sorted([sorted(g) for g in groups], key=lambda g: (-len(g), g[0]))
    flat = [v for g in groups for v in g]
    check(sorted(flat) == list(range(n)), 'Partition must cover every node exactly once')
    labels = np.empty(n, dtype=int)
    for i, g in enumerate(groups, 1):
        labels[g] = i
    return groups, labels


def read_graph(path, genes, expected_edges):
    e = pd.read_csv(path, dtype={'Gene_A': str, 'Gene_B': str}, keep_default_na=False)
    check(set(['Gene_A', 'Gene_B', 'Weight']).issubset(e.columns), f'Bad edge columns: {path}')
    ix = {g:i for i,g in enumerate(genes)}
    a, b = e.Gene_A.map(ix), e.Gene_B.map(ix)
    w = pd.to_numeric(e.Weight, errors='raise').to_numpy(float)
    check(a.notna().all() and b.notna().all(), 'Unknown gene')
    a,b = a.to_numpy(int),b.to_numpy(int)
    check(np.all(a != b) and np.isfinite(w).all() and np.all((w > 0) & (w <= 1+1e-8)), 'Invalid edges')
    pairs = list(zip(a.tolist(), b.tolist()))
    check(len({tuple(sorted(p)) for p in pairs}) == len(pairs) == expected_edges, 'Duplicate or missing edges')
    g = nx.Graph()
    g.add_nodes_from(range(len(genes)))
    g.add_weighted_edges_from((u,v,float(x)) for (u,v),x in zip(pairs,w))
    return g, pairs, w


def run_alg(g, gi, algorithm, seed):
    start = time.perf_counter()
    if algorithm == 'Louvain':
        groups = nx.community.louvain_communities(g, weight='weight', resolution=1.0, seed=seed)
    else:
        ig.set_random_number_generator(random.Random(seed))
        groups = gi.community_leiden(objective_function='modularity', weights='weight', n_iterations=-1)
    elapsed = time.perf_counter() - start
    groups, labels = canonical(groups, len(g))
    # Same evaluation function for both algorithms, including singleton isolates.
    q = float(nx.community.modularity(g, groups, weight='weight', resolution=1.0))
    sizes = np.array([len(c) for c in groups])
    isolates = set(nx.isolates(g))
    check(all(len(c)==1 for c in groups if isolates.intersection(c)), 'Isolate was grouped with other nodes')
    disconnected = sum(not nx.is_connected(g.subgraph(c)) for c in groups if len(c)>1)
    return groups, labels, dict(Modularity=q, Communities=len(groups), NonSingleton_Communities=int((sizes>1).sum()), Singleton_Communities=int((sizes==1).sum()), Genes_In_NonSingleton_Communities=int(sizes[sizes>1].sum()), Largest_Community=int(sizes.max()), Disconnected_Communities=int(disconnected), Runtime_Seconds=elapsed)


def main():
    if ig is None:
        raise SystemExit('Missing igraph. Install with: python -m pip install igraph')
    if not hasattr(nx.community,'louvain_communities'):
        raise SystemExit('NetworkX must support louvain_communities; use a compatible recent version.')
    print('STEP 38 - WEIGHTED LOUVAIN AND LEIDEN BASELINES')
    print(f'Python {sys.version.split()[0]} | NetworkX {nx.__version__} | igraph {ig.__version__}')
    print('Eight primary raw Pearson networks, five seeds each, resolution 1, common modularity objective')
    manifest_path = SRC/'Step36_Output_SHA256_Manifest.csv'
    manifest = pd.read_csv(manifest_path,dtype=str,keep_default_na=False)
    check(manifest.Path.is_unique,'Duplicate manifest paths')
    hashes = {str((PHASE/r.Path).resolve()):r.SHA256 for r in manifest.itertuples(index=False)}
    inputs = [manifest_path]
    def verified(p):
        check(p.is_file() and hashes.get(str(p.resolve()))==sha(p), f'Step36 hash verification failed: {p}')
        inputs.append(p)
        return p
    genes = pd.read_csv(verified(SRC/'Step36_Gene_Order.csv'),dtype=str,keep_default_na=False).Gene_Symbol.tolist()
    check(len(genes)==1000 and len(set(genes))==1000 and all(genes),'Invalid common gene order')
    summary = pd.read_csv(verified(SRC/'Step36_Primary_Topology_Summary.csv'))
    check(len(summary)==8,'Expected eight primary topology rows')
    records=[]; assignments=[]; stability=[]; selected=[]; comparison=[]
    for dataset,condition,strategy in itertools.product(['GSE19804','GSE32863'],['Normal','Tumor'],STRATEGIES):
        name=f'{dataset}_{condition}_Raw_Pearson'
        s=summary[(summary.Network==name)&(summary.Strategy==strategy)]
        check(len(s)==1,f'Missing topology row: {name} {strategy}')
        s=s.iloc[0]
        p=verified(SRC/'Networks'/f'{name}_{strategy}_Edges.csv.gz')
        g,pairs,w=read_graph(p,genes,int(s.Edges))
        check(nx.number_of_nodes(g)==int(s.Nodes) and nx.number_of_isolates(g)==int(s.Isolates),'Step36 node accounting mismatch')
        check(nx.number_connected_components(g)==int(s.Components),'Step36 component mismatch')
        gi=ig.Graph(n=len(genes),edges=pairs,directed=False)
        gi.es['weight']=w.tolist()
        base=dict(Network=name,Dataset=dataset,Condition=condition,Strategy=strategy,Parameter=float(s.Parameter),Nodes=len(genes),Edges=len(pairs),Isolates=int(s.Isolates),Resolution=1.0)
        active=np.array([g.degree(i)>0 for i in range(len(genes))])
        best={}
        for alg in ['Louvain','Leiden']:
            runs=[]
            for seed in SEEDS:
                groups,labels,metrics=run_alg(g,gi,alg,seed)
                row={**base,'Algorithm':alg,'Seed':seed,**metrics}
                records.append(row); runs.append((row,labels))
                assignments.append(pd.DataFrame({**base,'Algorithm':alg,'Seed':seed,'Gene_Symbol':genes,'Community_ID':labels,'Isolate':~active}))
            # Deterministic tie break; best Q is descriptive, not a significance test.
            win=max(runs,key=lambda r:(r[0]['Modularity'],-r[0]['Seed']))
            best[alg]=win
            for (ra,la),(rb,lb) in itertools.combinations(runs,2):
                stability.append({**base,'Algorithm':alg,'Seed_A':ra['Seed'],'Seed_B':rb['Seed'],'ARI_All':adjusted_rand_score(la,lb),'ARI_NonIsolates':adjusted_rand_score(la[active],lb[active])})
            selected.append(pd.DataFrame({**base,'Algorithm':alg,'Seed':win[0]['Seed'],'Gene_Symbol':genes,'Community_ID':win[1],'Isolate':~active}))
            print(f'{name} {strategy} {alg}: Q={win[0]["Modularity"]:.5f}; non-singleton={win[0]["NonSingleton_Communities"]}; singleton={win[0]["Singleton_Communities"]}; best seed={win[0]["Seed"]}')
        a,la=best['Louvain']; b,lb=best['Leiden']
        comparison.append({**base,'Louvain_Best_Seed':a['Seed'],'Leiden_Best_Seed':b['Seed'],'Louvain_Q':a['Modularity'],'Leiden_Q':b['Modularity'],'ARI_All':adjusted_rand_score(la,lb),'ARI_NonIsolates':adjusted_rand_score(la[active],lb[active])})
    runs=pd.DataFrame(records); st=pd.DataFrame(stability); comp=pd.DataFrame(comparison)
    check(len(runs)==80 and len(st)==160 and len(comp)==8,'Unexpected run accounting')
    bestrows=runs.sort_values(['Modularity','Seed'],ascending=[False,True]).drop_duplicates(['Network','Strategy','Algorithm'])
    aggregate=runs.groupby(['Network','Strategy','Algorithm'],as_index=False).agg(Mean_Q=('Modularity','mean'),SD_Q=('Modularity','std'),Mean_Runtime_Seconds=('Runtime_Seconds','mean'))
    stab=st.groupby(['Network','Strategy','Algorithm'],as_index=False).agg(Mean_Seed_ARI_All=('ARI_All','mean'),Mean_Seed_ARI_NonIsolates=('ARI_NonIsolates','mean'))
    bestrows=bestrows.merge(aggregate,on=['Network','Strategy','Algorithm']).merge(stab,on=['Network','Strategy','Algorithm'])
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'Step38_All_80_Runs.csv':runs,'Step38_Best_Partition_Summary.csv':bestrows,'Step38_All_Run_Memberships.csv.gz':pd.concat(assignments,ignore_index=True),'Step38_Best_Partition_Memberships.csv':pd.concat(selected,ignore_index=True),'Step38_Seed_Stability.csv':st,'Step38_Louvain_Leiden_Comparison.csv':comp,'Step38_Input_SHA256_Manifest.csv':pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in inputs])}
    for name,df in tables.items(): df.to_csv(OUT/name,index=False,compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
    report=dict(graphs=8,runs=80,seeds=SEEDS,resolution=1.0,objective='weighted modularity',networkx=nx.__version__,igraph=ig.__version__,python=sys.version,limitations=['Primary raw Pearson graphs only; adjusted and Spearman sensitivity deferred.','Fixed R=0.5 and density=0.02 are exploratory.','All isolates retained as singleton communities.','Best seed selected by maximum Q; stability reported across all seeds.','No biological enrichment, module preservation or statistical significance testing here.','Runtime includes only algorithm execution, not graph preparation or metrics.','A-CLA not yet run.'])
    (OUT/'Step38_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 38 REPORT ===')
    print(bestrows[['Dataset','Condition','Strategy','Algorithm','Modularity','NonSingleton_Communities','Singleton_Communities','Mean_Seed_ARI_NonIsolates']].to_string(index=False,float_format=lambda x:f'{x:.4f}'))
    print('Graphs: 8 | algorithms: 2 | seeds: 5 | runs: 80 | output files: 8')
    print('Output:',OUT)
    print('STEP 38 COMPLETED - NEXT: A-CLA BASELINE ALIGNMENT')

if __name__=='__main__': main()
