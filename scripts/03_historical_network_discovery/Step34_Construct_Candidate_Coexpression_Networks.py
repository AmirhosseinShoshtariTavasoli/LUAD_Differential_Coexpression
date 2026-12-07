"""Step 34: exploratory thresholded networks from existing Step33B matrices.
Positive edges define candidate unsigned-weight graphs; negative edges are exported
separately. No correlation recalculation, edge inference, or final threshold choice.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
SOURCE = PHASE / 'Results' / 'Step33B'
OUT = PHASE / 'Results' / 'Step34'
THRESHOLD = 0.70
N_GENES = 1000


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def candidate_edges(r, genes, threshold):
    n = len(genes)
    require(r.shape == (n, n) and np.isfinite(r).all(), 'Invalid matrix shape or values')
    require(np.max(np.abs(r-r.T)) < 1e-8, 'Matrix is not symmetric')
    require(np.max(np.abs(np.diag(r)-1)) < 1e-8, 'Invalid diagonal')
    require(np.max(np.abs(r)) <= 1+1e-8, 'Correlation outside [-1,1]')
    i, j = np.triu_indices(n, k=1)
    v = r[i,j]
    pos = v >= threshold
    neg = v <= -threshold
    rows = {}
    for label, mask in [('positive',pos),('negative',neg)]:
        rows[label] = pd.DataFrame({'Source':genes[i[mask]], 'Target':genes[j[mask]],
                                    'Correlation':v[mask], 'Weight':np.abs(v[mask])})
    degree = np.bincount(np.concatenate([i[pos],j[pos]]), minlength=n)
    strength = np.bincount(np.concatenate([i[pos],j[pos]]),
                           weights=np.concatenate([v[pos],v[pos]]), minlength=n)
    require(int(degree.sum())==2*int(pos.sum()), 'Degree accounting error')
    require(abs(float(strength.sum())-2*float(v[pos].sum()))<1e-7*max(1,int(pos.sum())), 'Strength accounting error')
    nodes = pd.DataFrame({'Gene_Symbol':genes, 'Positive_Degree':degree,
                          'Positive_Strength':strength, 'Positive_Isolate':degree==0})
    # Union-find on positive edges, with all isolated nodes retained.
    parent = list(range(n))
    size = [1]*n
    def root(a):
        while a!=parent[a]:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    for a,b in zip(i[pos],j[pos]):
        a,b=root(int(a)),root(int(b))
        if a!=b:
            if size[a]<size[b]: a,b=b,a
            parent[b]=a; size[a]+=size[b]
    components = [size[k] for k in range(n) if parent[k]==k]
    require(sum(components)==n,'Component accounting error')
    stats = {'Nodes':n,'Possible_Pairs':len(v),'Positive_Edges':int(pos.sum()),
             'Negative_Edges_Separate':int(neg.sum()),'Absolute_Threshold_Pairs':int((pos|neg).sum()),
             'Positive_Density':float(pos.mean()),'Mean_Positive_Degree':float(degree.mean()),
             'Positive_Isolates':int((degree==0).sum()),'Positive_Components':len(components),
             'Largest_Positive_Component':max(components)}
    return rows,nodes,stats


def main():
    print('STEP 34 — EXPLORATORY CO-EXPRESSION NETWORK CONSTRUCTION')
    print('Reuse Step33B correlation matrices; positive candidate edges r >= 0.70; negative edges separate.')
    summary_path = SOURCE/'Step33B_Correlation_Summary.csv'
    order_path = SOURCE/'Step33B_Gene_Order.csv'
    report_path = SOURCE/'Step33B_Report.json'
    previous = pd.read_csv(summary_path,keep_default_na=False)
    order = pd.read_csv(order_path,dtype=str,keep_default_na=False)
    report = json.loads(report_path.read_text(encoding='utf-8'))
    genes = order.Gene_Symbol.to_numpy(dtype=str)
    require(len(genes)==N_GENES and len(set(genes))==N_GENES and all(genes),'Invalid gene order')
    require(order.Matrix_Index_Zero_Based.astype(int).tolist()==list(range(N_GENES)),'Invalid gene indices')
    require(len(previous)==16 and report['correlation_matrices']==16,'Expected 16 previous correlation matrices')
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'Edges').mkdir(exist_ok=True)
    (OUT/'Nodes').mkdir(exist_ok=True)
    summaries=[]; files=[summary_path,order_path,report_path]
    expected={('GSE19804','Normal','Raw','Pearson'):11199,('GSE19804','Tumor','Raw','Pearson'):5242,
              ('GSE32863','Normal','Raw','Pearson'):1733,('GSE32863','Tumor','Raw','Pearson'):648}
    for dataset,n in [('GSE19804',60),('GSE32863',57)]:
        for condition in ['Normal','Tumor']:
            for variant in (['Raw'] if dataset=='GSE19804' else ['Raw','Batch','Batch_x_Beadchip']):
                path = SOURCE/f'Step33B_{dataset}_{condition}_{variant}.npz'
                files.append(path)
                with np.load(path,allow_pickle=False) as data:
                    require(np.array_equal(data['genes'],genes),f'Gene order mismatch: {path.name}')
                    rank = int(data['design_rank'].item()); df=int(data['residual_df'].item())
                    require(rank=={'Raw':1,'Batch':2,'Batch_x_Beadchip':16}[variant] and df==n-rank,'Unexpected design')
                    for method in ['Pearson','Spearman']:
                        key=(dataset,condition,variant,method)
                        row=previous.loc[(previous.Dataset==dataset)&(previous.Condition==condition)&(previous.Variant==variant)&(previous.Method==method)]
                        require(len(row)==1,f'Missing or duplicate summary row: {key}')
                        row=row.iloc[0]
                        edges,nodes,stats=candidate_edges(data[method.lower()],genes,THRESHOLD)
                        require(stats['Absolute_Threshold_Pairs']==int(row['abs_r_ge_70']) and stats['Positive_Edges']==int(row['positive_r_ge_70']) and stats['Negative_Edges_Separate']==int(row['negative_r_le_minus_70']), f'Step33B counts disagree: {key}')
                        if key in expected:
                            require(stats['Absolute_Threshold_Pairs']==expected[key],f'Unexpected reported count: {key}')
                        stem='_'.join(key)
                        for sign,frame in edges.items():
                            frame.to_csv(OUT/'Edges'/f'{stem}_{sign}_edges.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.17g')
                        nodes.to_csv(OUT/'Nodes'/f'{stem}_nodes.csv',index=False,float_format='%.17g')
                        primary=variant=='Raw' and method=='Pearson'
                        summaries.append({'Dataset':dataset,'Condition':condition,'Variant':variant,'Method':method,'Role':'PRIMARY_CANDIDATE' if primary else 'SENSITIVITY_CANDIDATE','Threshold':THRESHOLD,'Samples':n,'Design_Rank':rank,'Residual_DF':df,**stats})
                        print(f'{stem}: positive={stats["Positive_Edges"]:,}, negative={stats["Negative_Edges_Separate"]:,}, isolates={stats["Positive_Isolates"]:,}, largest component={stats["Largest_Positive_Component"]:,}')
    require(len(summaries)==16,'Incorrect network count')
    frame=pd.DataFrame(summaries)
    frame.to_csv(OUT/'Step34_Candidate_Network_Summary.csv',index=False)
    frame.loc[frame.Role=='PRIMARY_CANDIDATE'].to_csv(OUT/'Step34_Primary_Network_Summary.csv',index=False)
    pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in files]).to_csv(OUT/'Step34_Input_Manifest.csv',index=False)
    (OUT/'Step34_Report.json').write_text(json.dumps({'genes':N_GENES,'threshold':THRESHOLD,'threshold_status':'EXPLORATORY_NOT_FINAL','primary_candidate_networks':4,'sensitivity_candidate_networks':12,'negative_edges':'Separate; absolute weights for storage only, not merged into positive graph','summaries':summaries,'limitations':['No edge significance testing or causal inference.','Fixed correlation threshold does not guarantee comparable density; sensitivity and equal-density comparisons are planned in Step35.','Different platforms, sample sizes and residual degrees of freedom may affect correlations. Discovery technical effects unknown.','Isolated nodes are retained in node tables.']},indent=2,allow_nan=False),encoding='utf-8')
    (OUT/'Step34_README.txt').write_text('Positive edge tables define exploratory weighted undirected graphs. All 1000 nodes are present in each node table, including isolates. Negative correlations are stored separately and must not be interpreted as positive connections. Raw Pearson is primary; other variants are sensitivity candidates. Step35 will compare thresholds and matched densities. No edge p-values calculated.\n',encoding='utf-8')
    print('\n=== FINAL STEP 34 REPORT ===')
    print('Candidate threshold: r >= 0.70 (positive graph); r <= -0.70 (negative edge evidence)')
    print('Primary networks: 4; sensitivity networks: 12; 1000 nodes each')
    print(frame.loc[frame.Role=='PRIMARY_CANDIDATE',['Dataset','Condition','Positive_Edges','Negative_Edges_Separate','Positive_Density','Positive_Isolates','Largest_Positive_Component']].to_string(index=False))
    print('Step33B counts: all 16 verified; 32 edge files + 16 node files + 5 audit outputs')
    print('Threshold selection: PENDING; edge significance: NOT TESTED')
    print('Output:',OUT)
    print('STEP 34 COMPLETED — NEXT: THRESHOLD AND DENSITY SENSITIVITY')

if __name__=='__main__':
    main()
