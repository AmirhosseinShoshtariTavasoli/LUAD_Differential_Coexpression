"""Step 35: compare positive fixed-r and matched-density candidate graphs.
Read Step33B matrices, verify Step34 baseline, no correlation recalculation.
No inferential edge tests or final threshold selected automatically.
"""
from pathlib import Path
import hashlib
import json
from itertools import product
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE / 'Results' / 'Step33B'
PREV = PHASE / 'Results' / 'Step34'
OUT = PHASE / 'Results' / 'Step35'
N = 1000
THRESHOLDS = (0.40, 0.50, 0.60, 0.70, 0.80)
DENSITIES = (0.001, 0.002, 0.005, 0.01, 0.02)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def positive_rank(v):
    # Stable descending sort; exact ties broken by upper-triangle gene index.
    positive = np.flatnonzero(v > 0)
    return positive[np.argsort(-v[positive], kind='stable')]


def select(v, ranked, strategy, parameter):
    if strategy == 'FIXED_R':
        idx = np.flatnonzero(v >= parameter)
        target = None
        tied = 0
        omitted_ties = 0
    else:
        target = int(np.floor(len(v) * parameter + 0.5))
        require(target > 0, 'Requested density rounds to zero')
        if target > len(ranked):
            return None, {'Target_Edges': target, 'Feasible': False}
        idx = np.sort(ranked[:target])
        cutoff = v[ranked[target-1]]
        tied = int(np.count_nonzero(v == cutoff))
        omitted_ties = int(tied - np.count_nonzero(v[idx] == cutoff))
    return idx, {'Target_Edges': target, 'Feasible': True,
                 'Cutoff_Tie_Count': tied, 'Omitted_Cutoff_Ties': omitted_ties}


def metrics(v, i, j, idx, n):
    a,b = i[idx],j[idx]
    deg = np.bincount(np.concatenate((a,b)), minlength=n)
    weights = v[idx]
    graph = coo_matrix((np.ones(len(idx)*2, dtype=np.int8),
                        (np.r_[a,b], np.r_[b,a])), shape=(n,n)).tocsr()
    count, labels = connected_components(graph, directed=False, return_labels=True)
    sizes = np.bincount(labels, minlength=count)
    require(int(deg.sum()) == 2*len(idx) and int(sizes.sum()) == n, 'Graph accounting error')
    return {'Nodes':n, 'Possible_Pairs':len(v), 'Positive_Edges':len(idx),
            'Density':len(idx)/len(v), 'Mean_Degree':float(deg.mean()),
            'Isolates':int((deg==0).sum()), 'Isolate_Fraction':float((deg==0).mean()),
            'Components':int(count), 'Largest_Component':int(sizes.max()),
            'Largest_Component_Fraction':float(sizes.max()/n),
            'Min_Retained_R':float(weights.min()) if len(idx) else None,
            'Mean_Retained_R':float(weights.mean()) if len(idx) else None,
            'Median_Retained_R':float(np.median(weights)) if len(idx) else None}


def compare(a,b):
    common = len(np.intersect1d(a,b,assume_unique=True))
    union = len(a)+len(b)-common
    return {'Edges_A':len(a),'Edges_B':len(b),'Shared_Edges':common,
            'A_Only':len(a)-common,'B_Only':len(b)-common,
            'Jaccard':common/union if union else None,
            'A_Edge_Retention':common/len(a) if len(a) else None,
            'B_Edge_Retention':common/len(b) if len(b) else None}


def main():
    print('STEP 35 - FIXED CORRELATION THRESHOLD AND MATCHED-DENSITY SENSITIVITY')
    print('Positive correlations only; existing matrices reused; no significance tests.')
    order_path = SRC/'Step33B_Gene_Order.csv'
    baseline_path = PREV/'Step34_Candidate_Network_Summary.csv'
    manifest_path = PREV/'Step34_Input_Manifest.csv'
    order = pd.read_csv(order_path, dtype=str, keep_default_na=False)
    genes = order.Gene_Symbol.to_numpy(dtype=str)
    require(len(genes)==N and len(set(genes))==N and all(genes), 'Invalid gene order')
    require(order.Matrix_Index_Zero_Based.astype(int).tolist()==list(range(N)), 'Invalid matrix indices')
    baseline = pd.read_csv(baseline_path)
    require(len(baseline)==16 and baseline.Threshold.eq(.7).all(), 'Unexpected Step34 summary')
    previous_manifest = pd.read_csv(manifest_path, dtype=str, keep_default_na=False)
    require(previous_manifest.Path.is_unique, 'Duplicate Step34 manifest paths')
    for row in previous_manifest.itertuples(index=False):
        p = PHASE/row.Path
        require(p.is_file() and sha(p)==row.SHA256, f'Step34 source hash mismatch: {p}')
    print('PASS: Step34 input hashes and gene order verified')
    files = [order_path, baseline_path, manifest_path]
    i,j = np.triu_indices(N,1)
    summaries=[]; selected={}; baseline_checks=0
    settings = [('FIXED_R',t) for t in THRESHOLDS]+[('MATCHED_DENSITY',d) for d in DENSITIES]
    for dataset,n in [('GSE19804',60),('GSE32863',57)]:
        for condition in ['Normal','Tumor']:
            for variant in (['Raw'] if dataset=='GSE19804' else ['Raw','Batch','Batch_x_Beadchip']):
                path = SRC/f'Step33B_{dataset}_{condition}_{variant}.npz'
                files.append(path)
                with np.load(path,allow_pickle=False) as data:
                    require(np.array_equal(data['genes'],genes), f'Gene order mismatch {path.name}')
                    rank = int(data['design_rank'].item()); df = int(data['residual_df'].item())
                    require(rank=={'Raw':1,'Batch':2,'Batch_x_Beadchip':16}[variant] and df==n-rank,'Design mismatch')
                    for method in ['Pearson','Spearman']:
                        key=(dataset,condition,variant,method)
                        r=data[method.lower()]
                        require(r.shape==(N,N) and np.isfinite(r).all() and np.max(np.abs(r-r.T))<1e-8 and np.max(np.abs(np.diag(r)-1))<1e-8 and np.max(np.abs(r))<=1+1e-8, f'Invalid matrix {key}')
                        v=r[i,j]; ranked=positive_rank(v)
                        for strategy,parameter in settings:
                            idx,info=select(v,ranked,strategy,parameter)
                            row={'Dataset':dataset,'Condition':condition,'Variant':variant,'Method':method,
                                 'Strategy':strategy,'Parameter':parameter,'Samples':n,'Residual_DF':df,
                                 'Primary':variant=='Raw' and method=='Pearson',**info}
                            if idx is not None:
                                stats=metrics(v,i,j,idx,N); row.update(stats)
                                selected[key+(strategy,parameter)]=idx
                                if strategy=='FIXED_R' and parameter==.7:
                                    b=baseline.loc[(baseline.Dataset==dataset)&(baseline.Condition==condition)&(baseline.Variant==variant)&(baseline.Method==method)]
                                    require(len(b)==1, f'Missing Step34 baseline: {key}')
                                    b=b.iloc[0]
                                    for now,old in [('Positive_Edges','Positive_Edges'),('Isolates','Positive_Isolates'),('Largest_Component','Largest_Positive_Component'),('Components','Positive_Components')]:
                                        require(stats[now]==int(b[old]), f'Step34 {old} mismatch: {key}')
                                    baseline_checks+=1
                            summaries.append(row)
                        print('Processed:', ' / '.join(key))
    require(baseline_checks==16 and len(summaries)==160, 'Incorrect matrix/setting accounting')
    frame=pd.DataFrame(summaries)
    # Comparisons at identical settings: paired tissue graphs, same-tissue cohorts,
    # raw Pearson vs Spearman, and raw vs adjusted within GSE32863.
    comparisons=[]
    pairs=[]
    for dataset,variant,method in [('GSE19804','Raw',m) for m in ['Pearson','Spearman']]+list(product(['GSE32863'],['Raw','Batch','Batch_x_Beadchip'],['Pearson','Spearman'])):
        pairs.append(('Normal_vs_Tumor',(dataset,'Normal',variant,method),(dataset,'Tumor',variant,method)))
    for condition,variant,method in product(['Normal','Tumor'],['Raw','Batch','Batch_x_Beadchip'],['Pearson','Spearman']):
        pairs.append(('Cross_Cohort',('GSE19804',condition,'Raw',method),('GSE32863',condition,variant,method)))
    for dataset,condition,variant in [('GSE19804',c,'Raw') for c in ['Normal','Tumor']]+list(product(['GSE32863'],['Normal','Tumor'],['Raw','Batch','Batch_x_Beadchip'])):
        pairs.append(('Pearson_vs_Spearman',(dataset,condition,variant,'Pearson'),(dataset,condition,variant,'Spearman')))
    for condition,variant,method in product(['Normal','Tumor'],['Batch','Batch_x_Beadchip'],['Pearson','Spearman']):
        pairs.append(('Technical_Sensitivity',('GSE32863',condition,'Raw',method),('GSE32863',condition,variant,method)))
    for kind,a,b in pairs:
        for strategy,param in settings:
            ka=a+(strategy,param); kb=b+(strategy,param)
            row={'Comparison':kind,'Network_A':'_'.join(a),'Network_B':'_'.join(b),'Strategy':strategy,'Parameter':param,'Feasible':ka in selected and kb in selected}
            if row['Feasible']:
                row.update(compare(selected[ka],selected[kb]))
            comparisons.append(row)
    primary=frame.loc[frame.Primary].copy()
    OUT.mkdir(parents=True,exist_ok=True)
    frame.to_csv(OUT/'Step35_All_Network_Settings.csv',index=False)
    primary.to_csv(OUT/'Step35_Primary_Network_Settings.csv',index=False)
    pd.DataFrame(comparisons).to_csv(OUT/'Step35_Edge_Overlap_Sensitivity.csv',index=False)
    pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in files]).to_csv(OUT/'Step35_Input_SHA256_Manifest.csv',index=False)
    report={'genes':N,'networks':16,'settings_per_network':len(settings),'settings_tested':len(frame),'feasible_settings':int(frame.Feasible.sum()),'baseline_checks':baseline_checks,'comparisons':len(comparisons),'fixed_thresholds':THRESHOLDS,'matched_densities':DENSITIES,'density_rounding':'nearest integer, half up; exact correlation ties broken by canonical matrix index order','threshold_status':'PENDING_REVIEW','limitations':['Positive edges only; negative relationships remain separate in Step34.','Fixed density can force weaker edges; inspect minimum retained correlation and ties.','Neither equal density nor fixed r establishes edge significance.','Overlap is descriptive; edges are dependent and tissues paired.','Discovery technical effects unknown; adjusted validation networks have reduced residual degrees of freedom.','No network construction rule is selected using replication outcomes.']}
    (OUT/'Step35_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print('\n=== FINAL STEP 35 REPORT ===')
    print('Step34 baseline verified:',baseline_checks,'/ 16')
    print('Settings tested:',len(frame),'| feasible:',int(frame.Feasible.sum()))
    for strategy in ['FIXED_R','MATCHED_DENSITY']:
        print('\nPRIMARY RAW PEARSON:',strategy)
        t=primary.loc[primary.Strategy.eq(strategy),['Dataset','Condition','Parameter','Positive_Edges','Isolates','Largest_Component','Min_Retained_R']]
        print(t.to_string(index=False,float_format=lambda x:f'{x:.4f}'))
    print('\nOverlap comparisons:',len(comparisons))
    print('Matched-density ties omitted (all networks/settings):',int(frame.Omitted_Cutoff_Ties.fillna(0).sum()))
    print('Final threshold: PENDING REVIEW | Edge significance: NOT TESTED')
    print('Files saved: 5 | Output:',OUT)
    print('STEP 35 COMPLETED - NEXT: REVIEW NETWORK STRATEGY')

if __name__=='__main__':
    main()
