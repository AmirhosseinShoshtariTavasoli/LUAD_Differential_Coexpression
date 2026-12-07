"""Full-network benchmark of the historical A-CLA, Louvain and Leiden.
Uses unchanged, checksum-verified A-CLA and binary versions of Step36 graphs.
Each completed run is checkpointed; rerun the same command to resume.
"""
from pathlib import Path
import hashlib
import importlib.util
import importlib.metadata
import itertools
import json
import random
import sys
import time
import numpy as np
import pandas as pd
import networkx as nx
from sklearn.metrics import adjusted_rand_score

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE / 'Results' / 'Step36'
OUT = PHASE / 'Results' / 'Step39B'
PILOT = PHASE / 'Results' / 'Step39A'
EXPECTED_SHA = 'ee3c3b735ba6593d5a6af155e599403e697f498b290dc75a39ff0e3ab90b07de'
SEEDS = [42, 43, 44, 45, 46]
ALGORITHMS = ['Louvain', 'Leiden', 'Historical_ACLA']


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(p, name):
    spec = importlib.util.spec_from_file_location(name, p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def atomic_json(p, obj):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False), encoding='utf-8')
    tmp.replace(p)


def binary_graph(g):
    b = nx.Graph()
    b.add_nodes_from(g.nodes())
    b.add_weighted_edges_from((u, v, 1.0) for u, v in g.edges())
    check(set(b.nodes()) == set(g.nodes()) and set(map(frozenset, b.edges())) == set(map(frozenset, g.edges())), 'Binary topology changed')
    return b


def metrics_for(g, groups, labels, runtime):
    sizes = np.array([len(c) for c in groups])
    isolates = set(nx.isolates(g))
    check(all(len(c) == 1 for c in groups if isolates.intersection(c)), 'Isolate was grouped')
    check(len(labels) == len(g), 'Incomplete labels')
    return dict(Modularity=float(nx.community.modularity(g, groups, weight=None, resolution=1.0)),
                Communities=len(groups), NonSingleton_Communities=int((sizes > 1).sum()),
                Singleton_Communities=int((sizes == 1).sum()),
                Genes_In_NonSingleton_Communities=int(sizes[sizes > 1].sum()),
                Largest_Community=int(sizes.max()),
                Disconnected_Communities=sum(not nx.is_connected(g.subgraph(c)) for c in groups if len(c) > 1),
                Runtime_Seconds=float(runtime))


def historical_run(mod, base, g, seed):
    # Independently reproduce the initialization using the same two RNG seeds.
    np.random.seed(seed); random.seed(seed)
    t0 = time.perf_counter()
    initial = mod.louvain_init(g)
    init_elapsed = time.perf_counter() - t0
    check(set(initial) == set(g.nodes()), 'Incomplete initial partition')
    initial_groups, initial_labels = base.canonical(mod.partition_to_communities(initial), len(g))
    q0 = float(nx.community.modularity(g, initial_groups, weight=None))
    # Unmodified algorithm, including its original initialization, stopping and objective.
    np.random.seed(seed); random.seed(seed)
    t0 = time.perf_counter()
    labels, groups, q = mod.acla_modularity(g, seed=seed)
    elapsed = time.perf_counter() - t0
    groups, arr = base.canonical(groups, len(g))
    check(set(labels) == set(g.nodes()), 'Incomplete A-CLA partition')
    check(adjusted_rand_score(arr, [labels[i] for i in range(len(g))]) == 1, 'Labels/groups mismatch')
    result = metrics_for(g, groups, arr, elapsed)
    check(abs(result['Modularity'] - q) < 1e-10, 'A-CLA modularity mismatch')
    check(q >= q0 - 1e-10, 'A-CLA below its reproduced initializer')
    result.update(Initial_Q=q0, Delta_Q=float(q-q0), Initial_ARI_All=float(adjusted_rand_score(initial_labels, arr)),
                  Initial_ARI_NonIsolates=float(adjusted_rand_score(initial_labels[[g.degree(i)>0 for i in range(len(g))]], arr[[g.degree(i)>0 for i in range(len(g))]])),
                  Initial_Only_Runtime_Seconds=init_elapsed)
    return arr, result, initial_labels


def run_one(mod, base, g, gi, algorithm, seed):
    if algorithm == 'Historical_ACLA':
        return historical_run(mod, base, g, seed)
    groups, arr, metrics = base.run_alg(g, gi, algorithm, seed)
    independent = metrics_for(g, groups, arr, metrics['Runtime_Seconds'])
    check(abs(independent['Modularity'] - metrics['Modularity']) < 1e-10, 'Unweighted vs unit-weight modularity mismatch')
    return arr, independent, None


def main():
    print('STEP 39B - UNWEIGHTED HISTORICAL A-CLA, LOUVAIN AND LEIDEN', flush=True)
    folder = Path(__file__).resolve().parent
    candidates = [p for p in sorted(folder.glob('A-CLA.02.01.Modularity*.py')) if sha(p) == EXPECTED_SHA]
    check(bool(candidates), 'Cannot find checksum-verified historical A-CLA source in Scripts')
    source = candidates[0]
    mod = load(source, 'historical_acla')
    helper = folder / 'Step38_Louvain_Leiden_Community_Detection.py'
    base = load(helper, 'step38_helpers')
    check(mod.HAS_LOUVAIN and base.ig is not None, 'Missing python-louvain or igraph')
    check(mod.BINARIZE is True and mod.ITERATIONS==200 and mod.ALPHA0==0.20 and mod.ALPHA_MIN==0.01 and mod.GLOBAL_WEIGHT==0.35 and mod.PATIENCE==10, 'Unexpected source settings')
    pilot_file=PILOT/'Step39A_Report.json'
    pilot = json.loads(pilot_file.read_text(encoding='utf-8'))
    check(pilot['source_sha256']==EXPECTED_SHA and pilot['graphs_verified']==8 and pilot['pilot_seed_cases']==4 and pilot['source_modified'] is False, 'Step39A pilot not verified')
    pilot_audit = pd.read_csv(PILOT/'Step39A_Binary_Graph_Audit.csv', dtype={'Source_SHA256':str})
    check(len(pilot_audit)==8, 'Expected eight pilot graph audit entries')
    manifest_path = SRC/'Step36_Output_SHA256_Manifest.csv'
    manifest = pd.read_csv(manifest_path,dtype=str,keep_default_na=False)
    check(manifest.Path.is_unique, 'Duplicate manifest paths')
    hashes = {str((PHASE/r.Path).resolve()):r.SHA256 for r in manifest.itertuples(index=False)}
    inputs = [source, helper, pilot_file, PILOT/'Step39A_Binary_Graph_Audit.csv', manifest_path, Path(__file__).resolve()]
    def verified(p):
        check(p.is_file() and hashes.get(str(p.resolve()))==sha(p), f'Step36 hash mismatch: {p}')
        inputs.append(p); return p
    genes = pd.read_csv(verified(SRC/'Step36_Gene_Order.csv'),dtype=str,keep_default_na=False).Gene_Symbol.tolist()
    check(len(genes)==len(set(genes))==1000 and all(genes), 'Invalid gene order')
    summary = pd.read_csv(verified(SRC/'Step36_Primary_Topology_Summary.csv'))
    check(len(summary)==8, 'Expected eight primary topology rows')
    versions={p:importlib.metadata.version(p) for p in ['networkx','igraph','python-louvain','numpy','pandas','scikit-learn']}
    OUT.mkdir(parents=True,exist_ok=True)
    checkpoint = OUT/'Checkpoints'; checkpoint.mkdir(exist_ok=True)
    records=[]; assignments=[]; selected=[]; stability=[]; comparisons=[]; initial_assignments=[]
    resumed=0
    for ds,cond,strategy in itertools.product(['GSE19804','GSE32863'],['Normal','Tumor'],['FIXED_R','MATCHED_DENSITY']):
        name=f'{ds}_{cond}_Raw_Pearson'
        s=summary[(summary.Network==name)&(summary.Strategy==strategy)]
        check(len(s)==1, 'Missing topology row'); s=s.iloc[0]
        path=verified(SRC/'Networks'/f'{name}_{strategy}_Edges.csv.gz')
        a=pilot_audit[(pilot_audit.Network==name)&(pilot_audit.Strategy==strategy)]
        check(len(a)==1 and a.iloc[0].Source_SHA256==sha(path), 'Step39A graph hash mismatch')
        weighted,pairs,w=base.read_graph(path,genes,int(s.Edges)); g=binary_graph(weighted)
        check(len(g)==int(s.Nodes) and nx.number_of_isolates(g)==int(s.Isolates) and nx.number_connected_components(g)==int(s.Components), 'Graph counts mismatch')
        gi=base.ig.Graph(n=len(genes),edges=pairs,directed=False); gi.es['weight']=[1.0]*len(pairs)
        active=np.array([g.degree(i)>0 for i in range(len(genes))])
        common=dict(Network=name,Dataset=ds,Condition=cond,Strategy=strategy,Parameter=float(s.Parameter),Nodes=len(genes),Edges=len(pairs),Isolates=int(s.Isolates),Resolution=1.0,Weight_Mode='Binary')
        best={}
        for alg in ALGORITHMS:
            runs=[]
            for seed in SEEDS:
                fp=dict(graph=sha(path),gene_order=sha(SRC/'Step36_Gene_Order.csv'),source=EXPECTED_SHA,script=sha(Path(__file__)),helper=sha(helper),versions=versions,python=sys.version,algorithm=alg,seed=seed,network=name,strategy=strategy)
                cp=checkpoint/f'{name}_{strategy}_{alg}_{seed}.json'
                if cp.exists():
                    cached=json.loads(cp.read_text(encoding='utf-8'))
                    check(cached['Fingerprint']==fp, f'Checkpoint fingerprint mismatch: {cp}; archive old checkpoints before changing code or environment')
                    labels=np.array(cached['Labels'],dtype=int); result=cached['Metrics']; initial=cached['Initial_Labels']
                    check(len(labels)==len(genes), 'Invalid checkpoint labels')
                    groups=[set(np.flatnonzero(labels==lab).tolist()) for lab in np.unique(labels)]
                    recomputed=metrics_for(g,groups,labels,result['Runtime_Seconds'])
                    for key,val in recomputed.items():
                        check(abs(result[key]-val)<1e-10, f'Checkpoint metric mismatch: {key}')
                    if alg=='Historical_ACLA':
                        check(initial is not None and len(initial)==len(genes), 'Missing initial labels')
                        igroups=[set(np.flatnonzero(np.asarray(initial)==lab).tolist()) for lab in np.unique(initial)]
                        q0=nx.community.modularity(g,igroups,weight=None)
                        check(abs(q0-result['Initial_Q'])<1e-10 and abs(result['Delta_Q']-(result['Modularity']-q0))<1e-10, 'Checkpoint initialization mismatch')
                    else:
                        check(initial is None,'Unexpected initial labels')
                    resumed+=1; status='RESUMED'
                else:
                    print(f'RUNNING: {name} {strategy} {alg} seed={seed}',flush=True)
                    labels,result,initial=run_one(mod,base,g,gi,alg,seed)
                    initial=None if initial is None else initial.tolist()
                    atomic_json(cp,dict(Fingerprint=fp,Labels=labels.tolist(),Initial_Labels=initial,Metrics=result)); status='DONE'
                row={**common,'Algorithm':alg,'Seed':seed,**result}; records.append(row); runs.append((row,labels))
                assignments.append(pd.DataFrame({**common,'Algorithm':alg,'Seed':seed,'Gene_Symbol':genes,'Community_ID':labels,'Isolate':~active}))
                if initial is not None:
                    initial_assignments.append(pd.DataFrame({**common,'Seed':seed,'Gene_Symbol':genes,'Initial_Community_ID':initial,'Final_Community_ID':labels,'Isolate':~active}))
                delta=f' | DeltaQ={result["Delta_Q"]:+.6f}' if alg=='Historical_ACLA' else ''
                print(f'{status}: {name} {strategy} {alg} seed={seed} Q={result["Modularity"]:.6f}{delta} | {result["Runtime_Seconds"]:.3f}s',flush=True)
            win=max(runs,key=lambda item:(item[0]['Modularity'],-item[0]['Seed'])); best[alg]=win
            selected.append(pd.DataFrame({**common,'Algorithm':alg,'Seed':win[0]['Seed'],'Gene_Symbol':genes,'Community_ID':win[1],'Isolate':~active}))
            for (ra,la),(rb,lb) in itertools.combinations(runs,2):
                stability.append({**common,'Algorithm':alg,'Seed_A':ra['Seed'],'Seed_B':rb['Seed'],'ARI_All':adjusted_rand_score(la,lb),'ARI_NonIsolates':adjusted_rand_score(la[active],lb[active])})
        for alg_a,alg_b in itertools.combinations(ALGORITHMS,2):
            ra,la=best[alg_a]; rb,lb=best[alg_b]
            comparisons.append({**common,'Algorithm_A':alg_a,'Algorithm_B':alg_b,'Seed_A':ra['Seed'],'Seed_B':rb['Seed'],'Q_A':ra['Modularity'],'Q_B':rb['Modularity'],'ARI_All':adjusted_rand_score(la,lb),'ARI_NonIsolates':adjusted_rand_score(la[active],lb[active])})
    runs=pd.DataFrame(records); st=pd.DataFrame(stability); comp=pd.DataFrame(comparisons)
    check(len(runs)==120 and len(st)==240 and len(comp)==24 and len(initial_assignments)==40,'Run accounting mismatch')
    bestrows=runs.sort_values(['Modularity','Seed'],ascending=[False,True]).drop_duplicates(['Network','Strategy','Algorithm'])
    keys=['Network','Strategy','Algorithm']
    aggregate=runs.groupby(keys,as_index=False).agg(Mean_Q=('Modularity','mean'),SD_Q=('Modularity','std'),Mean_Runtime_Seconds=('Runtime_Seconds','mean'))
    stab=st.groupby(keys,as_index=False).agg(Mean_Seed_ARI_All=('ARI_All','mean'),Mean_Seed_ARI_NonIsolates=('ARI_NonIsolates','mean'))
    bestrows=bestrows.merge(aggregate,on=keys).merge(stab,on=keys)
    ac=runs[runs.Algorithm=='Historical_ACLA'].copy()
    ac['Improved']=ac.Delta_Q>1e-6
    init_summary=ac.groupby(['Network','Dataset','Condition','Strategy'],as_index=False).agg(Mean_Initial_Q=('Initial_Q','mean'),Mean_Final_Q=('Modularity','mean'),Best_Delta_Q=('Delta_Q','max'),Mean_Delta_Q=('Delta_Q','mean'),Improved_Seeds=('Improved','sum'),Mean_Initial_ARI_NonIsolates=('Initial_ARI_NonIsolates','mean'))
    tables={'Step39B_All_120_Runs.csv':runs,'Step39B_Best_Partition_Summary.csv':bestrows,'Step39B_All_Run_Memberships.csv.gz':pd.concat(assignments,ignore_index=True),'Step39B_Best_Partition_Memberships.csv':pd.concat(selected,ignore_index=True),'Step39B_Seed_Stability.csv':st,'Step39B_Algorithm_Comparisons.csv':comp,'Step39B_ACLA_Initialization_Summary.csv':init_summary,'Step39B_ACLA_Initial_Final_Memberships.csv.gz':pd.concat(initial_assignments,ignore_index=True),'Step39B_Input_SHA256_Manifest.csv':pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in dict.fromkeys(inputs)])}
    for fname,df in tables.items(): df.to_csv(OUT/fname,index=False,compression={'method':'gzip','mtime':0} if fname.endswith('.gz') else None)
    check(sha(source)==EXPECTED_SHA,'Historical source changed')
    report=dict(graphs=8,algorithms=ALGORITHMS,seeds=SEEDS,runs=120,acla_runs=40,resumed_runs=resumed,objective='unweighted modularity',resolution=1.0,source_sha256=EXPECTED_SHA,source_modified=False,versions=versions,python=sys.version,improved_acla_runs=int(ac.Improved.sum()),limitations=['Historical A-CLA is Louvain-initialized, not an independent de novo baseline.','Initializer uses python-louvain; separate benchmark Louvain uses NetworkX.','A-CLA uses epsilon-greedy exploration, not explicit per-node learning-automata probability vectors.','Only the original unweighted implementation is benchmarked.','Runtime includes the original A-CLA internal initialization; separate initializer reproduction is excluded.','Best seed chosen by Q; no biological or statistical significance testing.','Full candidate modularity recomputation is expensive. No accelerated substitute used.'])
    atomic_json(OUT/'Step39B_Report.json',report)
    print('\n=== FINAL STEP 39B REPORT ===')
    print(bestrows[['Dataset','Condition','Strategy','Algorithm','Modularity','NonSingleton_Communities','Mean_Seed_ARI_NonIsolates','Mean_Runtime_Seconds']].to_string(index=False,float_format=lambda x:f'{x:.5f}'))
    print('\nA-CLA IMPROVEMENT OVER ITS OWN LOUVAIN INITIALIZER:')
    print(init_summary.to_string(index=False,float_format=lambda x:f'{x:.6f}'))
    print(f'Graphs: 8 | runs: 120 | A-CLA: 40 | improved A-CLA runs: {int(ac.Improved.sum())}/40 | resumed: {resumed}')
    print('Historical source unchanged | weighted Step38 outputs unchanged')
    print('Output:',OUT)
    print('STEP 39B COMPLETED - NEXT: ALGORITHM COMPARISON')

if __name__=='__main__': main()
