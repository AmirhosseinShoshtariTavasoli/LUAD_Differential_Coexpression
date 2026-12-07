"""Verify historical A-CLA and pilot its unchanged function on small graphs.
No full-network A-CLA optimization, no changes to Step36/38 inputs.
"""
from pathlib import Path
import hashlib
import importlib.util
import itertools
import json
import random
import time
import numpy as np
import pandas as pd
import networkx as nx
from sklearn.metrics import adjusted_rand_score

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE / 'Results' / 'Step36'
OUT = PHASE / 'Results' / 'Step39A'
EXPECTED_SHA = 'ee3c3b735ba6593d5a6af155e599403e697f498b290dc75a39ff0e3ab90b07de'
SEEDS = [42, 43]

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def load_source(p, name):
    spec = importlib.util.spec_from_file_location(name, p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def binary_graph(g):
    b = nx.Graph()
    b.add_nodes_from(g.nodes())
    b.add_weighted_edges_from((u,v,1.0) for u,v in g.edges())
    check(set(b.nodes()) == set(g.nodes()) and set(map(frozenset,b.edges())) == set(map(frozenset,g.edges())), 'Binary topology changed')
    return b

def labels_array(labels, nodes):
    check(set(labels) == set(nodes), 'Incomplete labels')
    return np.array([labels[n] for n in nodes])

def pilot(mod, g, name, seed):
    nodes = list(g.nodes())
    # The source seeds Python random internally but python-louvain uses NumPy's RNG.
    # External NumPy seeding ensures the initializer uses the same seed.
    np.random.seed(seed); random.seed(seed)
    initial = mod.louvain_init(g)
    q0 = nx.community.modularity(g, mod.partition_to_communities(initial), weight=None)
    outputs = []
    for _ in range(2):
        np.random.seed(seed); random.seed(seed)
        t = time.perf_counter()
        labels, groups, q = mod.acla_modularity(g, seed=seed)
        elapsed = time.perf_counter() - t
        flat = [n for c in groups for n in c]
        check(len(flat) == len(set(flat)) == len(nodes) and set(flat)==set(nodes), 'Invalid partition')
        arr = labels_array(labels,nodes)
        check(adjusted_rand_score(arr, labels_array({n:i for i,c in enumerate(groups) for n in c},nodes)) == 1, 'Labels/groups mismatch')
        q_check = nx.community.modularity(g, groups, weight=None)
        check(abs(q-q_check)<1e-10 and q>=q0-1e-10, 'Modularity mismatch or below initializer')
        check(all(len(c)==1 for c in groups if any(g.degree(n)==0 for n in c)), 'Isolate was grouped')
        outputs.append((arr,q,elapsed,len(groups)))
    a,b = outputs
    ari = adjusted_rand_score(a[0],b[0])
    check(ari==1 and abs(a[1]-b[1])<1e-10, 'Same-seed reproducibility failed')
    return dict(Pilot=name,Seed=seed,Nodes=len(g),Edges=g.number_of_edges(),Initial_Q=q0,Final_Q=a[1],Delta_Q=a[1]-q0,Communities=a[3],Repeat_ARI=ari,Runtime_Seconds=a[2],Repeat_Runtime_Seconds=b[2])

def main():
    print('STEP 39A - HISTORICAL A-CLA COMPATIBILITY AND PILOT')
    folder = Path(__file__).resolve().parent
    candidates = [p for p in sorted(folder.glob('A-CLA.02.01.Modularity*.py')) if sha(p)==EXPECTED_SHA]
    check(bool(candidates),'Place the exact uploaded A-CLA.02.01.Modularity(1).py in Scripts; checksum must match.')
    source=candidates[0]
    mod=load_source(source,'historical_acla')
    if not mod.HAS_LOUVAIN:
        raise SystemExit('Install python-louvain first: python -m pip install python-louvain')
    check(mod.BINARIZE is True and mod.ITERATIONS==200 and mod.ALPHA0==0.20 and mod.ALPHA_MIN==0.01 and mod.GLOBAL_WEIGHT==0.35 and mod.PATIENCE==10,'Unexpected historical settings')
    print('PASS: historical source SHA256:',sha(source))
    baseline=load_source(folder/'Step38_Louvain_Leiden_Community_Detection.py','step38_helpers')
    manifest=pd.read_csv(SRC/'Step36_Output_SHA256_Manifest.csv',dtype=str,keep_default_na=False)
    check(manifest.Path.is_unique,'Duplicate manifest entries')
    hashes={str((PHASE/r.Path).resolve()):r.SHA256 for r in manifest.itertuples(index=False)}
    def verified(p):
        check(p.is_file() and hashes.get(str(p.resolve()))==sha(p),f'Step36 hash mismatch: {p}')
        return p
    genes=pd.read_csv(verified(SRC/'Step36_Gene_Order.csv'),dtype=str,keep_default_na=False).Gene_Symbol.tolist()
    check(len(genes)==len(set(genes))==1000 and all(genes),'Invalid gene order')
    summary=pd.read_csv(verified(SRC/'Step36_Primary_Topology_Summary.csv'))
    check(len(summary)==8,'Expected eight primary topology rows')
    audits=[]; real=None
    for ds,cond,strategy in itertools.product(['GSE19804','GSE32863'],['Normal','Tumor'],['FIXED_R','MATCHED_DENSITY']):
        name=f'{ds}_{cond}_Raw_Pearson'
        s=summary[(summary.Network==name)&(summary.Strategy==strategy)]
        check(len(s)==1,'Missing primary topology row')
        s=s.iloc[0]
        p=verified(SRC/'Networks'/f'{name}_{strategy}_Edges.csv.gz')
        g,pairs,w=baseline.read_graph(p,genes,int(s.Edges))
        b=binary_graph(g)
        check(len(b)==int(s.Nodes) and nx.number_of_isolates(b)==int(s.Isolates) and nx.number_connected_components(b)==int(s.Components),'Topology accounting mismatch')
        audits.append(dict(Network=name,Strategy=strategy,Nodes=len(b),Edges=b.number_of_edges(),Isolates=nx.number_of_isolates(b),Components=nx.number_connected_components(b),Original_Weight_Min=float(w.min()),Original_Weight_Max=float(w.max()),Binary_Weight=1.0,Source_SHA256=sha(p)))
        print(f'PASS: {name} {strategy}: {len(b)} nodes, {b.number_of_edges()} edges')
        if ds=='GSE32863' and cond=='Tumor' and strategy=='FIXED_R':
            largest=max(nx.connected_components(b),key=lambda c:(len(c),-min(c)))
            # Deterministic breadth-first selection from the largest component.
            root=min(largest)
            ids=list(itertools.islice(nx.bfs_tree(b,root,sort_neighbors=sorted).nodes(),100))
            real=b.subgraph(ids).copy()
    check(real is not None and len(real)==100 and nx.is_connected(real),'Real pilot subgraph missing or disconnected')
    toy=binary_graph(nx.karate_club_graph()); toy.add_node(34,); toy.add_node(35)
    rows=[]
    for name,g in [('Karate_Club_Plus_2_Isolates',toy),('GSE32863_Tumor_FIXED_R_BFS100',real)]:
        for seed in SEEDS:
            r=pilot(mod,g,name,seed); rows.append(r)
            print(f'PASS: {name}, seed {seed}: initial Q={r["Initial_Q"]:.6f}, final Q={r["Final_Q"]:.6f}, repeat ARI={r["Repeat_ARI"]:.3f}, seconds={r["Runtime_Seconds"]:.3f}')
    OUT.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(audits).to_csv(OUT/'Step39A_Binary_Graph_Audit.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'Step39A_Pilot_Runs.csv',index=False)
    pd.DataFrame({'Node_Index':list(real.nodes()),'Gene_Symbol':[genes[i] for i in real.nodes()]}).to_csv(OUT/'Step39A_Real_Pilot_Genes.csv',index=False)
    report=dict(source=source.name,source_sha256=sha(source),networkx=nx.__version__,numpy=np.__version__,python_louvain=__import__('community').__version__,graphs_verified=len(audits),pilot_seed_cases=len(rows),actual_pilot_acla_calls=2*len(rows),full_network_runs=0,source_modified=False,initializer='python-louvain; NumPy RNG externally seeded',objective='unweighted modularity',limitations=['Small induced subgraph is a computational test only, not a biological sample.','Historical implementation uses epsilon-greedy exploration and Louvain initialization, not explicit per-node action probability vectors.','Full-network runtime remains unmeasured; candidate modularity recomputations may be expensive.','Weighted baselines are not directly comparable to binary A-CLA.'])
    (OUT/'Step39A_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 39A REPORT ===')
    print('Historical source checksum: PASS | source unchanged')
    print('Full binary graph topology checks: 8 / 8')
    print('Pilot seed cases: 4 / 4 | repeatability checks: 4 / 4 | A-CLA calls: 8')
    print('Full-network A-CLA execution: NOT PERFORMED')
    print('Output:',OUT)
    print('STEP 39A COMPLETED - NEXT: FULL NETWORK BENCHMARK AFTER PILOT REVIEW')

if __name__=='__main__': main()
