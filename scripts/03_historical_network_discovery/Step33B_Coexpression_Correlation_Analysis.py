"""Step 33B: raw co-expression and technical-factor sensitivity; no edge inference."""
from pathlib import Path
import hashlib
import json
import itertools
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
IN = PHASE / 'Results' / 'Step32C'
META = PHASE / 'Results' / 'Step33A' / 'Step33A_Aligned_Sample_Metadata.csv'
OUT = PHASE / 'Results' / 'Step33B'
N_GENES = 1000
TOL = 1e-8

def require(ok, message):
    if not ok:
        raise ValueError(message)

def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)

def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def load(path, patients):
    a = read(path)
    genes = a.iloc[:, 0].tolist()
    require(len(genes) == N_GENES and len(set(genes)) == N_GENES and all(genes), f'Invalid genes: {path}')
    require(list(a.columns[1:]) == patients, f'Patient order mismatch: {path}')
    x = a.iloc[:, 1:].apply(pd.to_numeric, errors='raise').to_numpy(float).T
    require(x.shape == (len(patients), N_GENES) and np.isfinite(x).all(), f'Invalid matrix: {path}')
    require(np.all(x.std(axis=0, ddof=1) > TOL), f'Constant gene: {path}')
    return genes, x

def ranks(x):
    return pd.DataFrame(x).rank(method='average', axis=0).to_numpy(float)

def residualize(x, labels):
    # Full categorical fixed-effects model (intercept included): within-group centering.
    codes, groups = pd.factorize(pd.Series(labels, dtype=object), sort=False)
    require(np.all(codes >= 0), 'Missing group')
    z = x.copy()
    for i in range(len(groups)):
        mask = codes == i
        z[mask] -= x[mask].mean(axis=0)
    require(np.isfinite(z).all(), 'Invalid residuals')
    counts = np.bincount(codes)
    return z, len(groups), int(np.sum(counts == 1))

def corr(x, label):
    z = x - x.mean(axis=0)
    norms = np.linalg.norm(z, axis=0)
    require(np.all(norms > TOL), f'{label}: constant residualized gene(s); stop for common-gene review')
    z /= norms
    r = z.T @ z
    r = np.clip((r + r.T) / 2, -1, 1)
    np.fill_diagonal(r, 1.)
    require(np.isfinite(r).all() and np.max(np.abs(r-r.T)) < TOL, f'Invalid correlation: {label}')
    return r

def summarize(r, tri):
    v = r[tri]; a = np.abs(v)
    return {'pairs':len(v), 'mean_r':float(v.mean()), 'median_abs_r':float(np.median(a)),
            'p95_abs_r':float(np.quantile(a,.95)), **{f'abs_r_ge_{int(t*100)}':int((a>=t).sum()) for t in [.5,.6,.7,.8]},
            'positive_r_ge_70':int((v>=.7).sum()), 'negative_r_le_minus_70':int((v<=-.7).sum())}

def agreement(a,b):
    # Descriptive, not an independence-based test; gene-pair values are dependent.
    pa = a - a.mean(); pb = b - b.mean()
    den = np.linalg.norm(pa)*np.linalg.norm(pb)
    return {'edge_vector_pearson':float(pa@pb/den) if den>0 else None,
            'mean_abs_change':float(np.mean(np.abs(a-b))),
            'sign_agreement':float(np.mean(np.sign(a)==np.sign(b))),
            'raw_abs_r_ge_70':int((np.abs(a)>=.7).sum()),
            'both_abs_r_ge_70_same_sign':int(((np.abs(a)>=.7)&(np.abs(b)>=.7)&(np.sign(a)==np.sign(b))).sum())}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print('STEP 33B — CONDITION-SPECIFIC PEARSON AND SPEARMAN CORRELATIONS')
    print('Raw primary; technical adjustment as validation sensitivity only; no edge significance tests')
    meta = read(META)
    require({'Dataset','Patient_ID','GSM','Condition','batch','beadchip'} <= set(meta.columns), 'Unexpected Step33A metadata columns')
    files = [META]; summaries=[]; comparisons=[]; edges={}; gene_order=None
    tri=np.triu_indices(N_GENES,k=1)
    for dataset,n in [('GSE19804',60),('GSE32863',57)]:
        pair_file=IN/f'Step32C_{dataset}_Patient_Map.csv'; files.append(pair_file)
        pairs=read(pair_file)
        require(len(pairs)==n and pairs.Patient_ID.is_unique and pairs.Patient_ID.ne('').all(), f'Invalid pair map: {dataset}')
        patients=pairs.Patient_ID.tolist()
        require(len(set(pairs.Normal.tolist()+pairs.Tumor.tolist()))==2*n, f'Reused sample: {dataset}')
        for condition in ['Normal','Tumor']:
            path=IN/f'Step32C_{dataset}_{condition}_1000.csv'; files.append(path)
            genes,x=load(path,patients)
            if gene_order is None: gene_order=genes
            require(genes==gene_order,'Gene order mismatch')
            m=meta.loc[meta.Dataset.eq(dataset)&meta.Condition.str.strip().str.lower().eq(condition.lower())].copy()
            require(len(m)==n and m.Patient_ID.is_unique and set(m.Patient_ID)==set(patients), f'Metadata mismatch: {dataset} {condition}')
            m=m.set_index('Patient_ID').loc[patients]
            require(m.GSM.tolist()==pairs[condition].tolist(), f'GSM order mismatch: {dataset} {condition}')
            print(f'\n=== {dataset} {condition}: {n} patients ===')
            rank_x=ranks(x)
            variants=[('Raw',None,1,0,x,rank_x)]
            if dataset=='GSE32863':
                b=m.batch.str.strip(); c=m.beadchip.str.strip()
                require(b.ne('').all() and c.ne('').all(),'Missing technical labels')
                for name,labels,expected_rank in [('Batch',b.tolist(),2),('Batch_x_Beadchip',list(zip(b,c)),16)]:
                    # Residualize ranks directly for partial rank correlation, not ranks of residuals.
                    rx,k,s=residualize(x,labels)
                    rr,kr,sr=residualize(rank_x,labels)
                    require(k==kr==expected_rank and s==sr, f'Unexpected technical design: {name}')
                    require(n-k>2, 'Insufficient residual degrees of freedom')
                    variants.append((name,labels,k,s,rx,rr))
            for name,labels,k,s,px,sx in variants:
                p=corr(px,f'{dataset} {condition} {name} Pearson')
                r=corr(sx,f'{dataset} {condition} {name} Spearman')
                key=(dataset,condition,name)
                edges[key]={'Pearson':p[tri], 'Spearman':r[tri]}
                np.savez_compressed(OUT/f'Step33B_{dataset}_{condition}_{name}.npz', genes=np.asarray(genes,dtype=str), pearson=p, spearman=r, design_rank=k, residual_df=n-k)
                for method,mat in [('Pearson',p),('Spearman',r)]:
                    row={'Dataset':dataset,'Condition':condition,'Variant':name,'Method':method,'Samples':n,'Design_Rank':k,'Residual_DF':n-k,'Singleton_Groups':s,**summarize(mat,tri)}
                    summaries.append(row)
                    print(f"{name} / {method}: df={n-k}, median |r|={row['median_abs_r']:.4f}, |r|>=0.70: {row['abs_r_ge_70']:,}")
                comparisons.append({'Dataset':dataset,'Condition':condition,'Comparison':f'{name}: Pearson vs Spearman',**agreement(p[tri],r[tri])})
                if name!='Raw':
                    for method in ['Pearson','Spearman']:
                        result=agreement(edges[(dataset,condition,'Raw')][method],edges[key][method])
                        comparisons.append({'Dataset':dataset,'Condition':condition,'Comparison':f'Raw vs {name}: {method}',**result})
                        print(f"  {method} raw/adjusted edge-vector agreement: {result['edge_vector_pearson']:.4f}")
    for condition,method in itertools.product(['Normal','Tumor'],['Pearson','Spearman']):
        for v in ['Raw','Batch','Batch_x_Beadchip']:
            comparisons.append({'Dataset':'Cross-cohort','Condition':condition,'Comparison':f'GSE19804 Raw vs GSE32863 {v}: {method}',**agreement(edges[('GSE19804',condition,'Raw')][method],edges[('GSE32863',condition,v)][method])})
    require(len(edges)==8 and len(summaries)==16,'Incorrect analysis accounting')
    pd.DataFrame({'Gene_Symbol':gene_order,'Matrix_Index_Zero_Based':range(N_GENES)}).to_csv(OUT/'Step33B_Gene_Order.csv',index=False)
    pd.DataFrame(summaries).to_csv(OUT/'Step33B_Correlation_Summary.csv',index=False)
    pd.DataFrame(comparisons).to_csv(OUT/'Step33B_Edge_Agreement_Descriptive.csv',index=False)
    pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in files]).to_csv(OUT/'Step33B_Input_Manifest.csv',index=False)
    report={'genes':N_GENES,'unique_pairs_per_matrix':len(tri[0]),'matrix_files':8,'correlation_matrices':16,'primary':'Raw Pearson and raw Spearman, both cohorts; separate tissues','sensitivity':'GSE32863 batch and batch-by-beadchip categorical fixed-effect residual correlations; Spearman uses residualized within-tissue ranks (average ties)','summaries':summaries,'comparisons':comparisons,'limitations':['Discovery technical metadata not established; raw correlations can be confounded.','Adjustment can remove biological variation associated with technical groups. Singleton groups contribute zero residuals; adjusted effective information is lower.','Residual df describes the technical design, not independent pairwise tests. No edge p-values or FDR are calculated.','Edge-vector agreement is descriptive; edges are dependent, and paired conditions are not independent.','Correlation is not a physical or causal interaction. Threshold counts are exploratory, not chosen network edges.']}
    (OUT/'Step33B_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print('\n=== FINAL STEP 33B REPORT ===')
    print(f'Genes: {N_GENES}; unique pairs per correlation matrix: {len(tri[0]):,}')
    print('Raw condition matrices: 4 x 2 methods; technical sensitivity: 4 x 2 methods')
    print('Saved 8 NPZ files (16 full correlation matrices) and 5 audit outputs')
    print('Edge threshold: NOT SELECTED; edge statistical significance: NOT TESTED')
    print('Discovery technical effects: UNKNOWN; GSE32863 adjusted variants: sensitivity only')
    print('STEP 33B COMPLETED — NEXT: NETWORK CONSTRUCTION')

if __name__=='__main__':
    main()
