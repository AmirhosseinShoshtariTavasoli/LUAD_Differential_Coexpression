"""Step 33A: condition-specific technical-effect QC, without changing expression values."""
from pathlib import Path
import json
import zipfile
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
IN = PHASE / 'Results' / 'Step32C'
OUT = PHASE / 'Results' / 'Step33A'
ARCHIVE = PROJECT / 'phase 1/download-file/Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip'
META1 = 'GSE19804_Step16/Step16C_Validated_Sample_Metadata.csv'
META2 = PROJECT / 'phase 2/step-19/Step19/Step19B2_Full_GEO_Metadata.csv'

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def read(source):
    return pd.read_csv(source, dtype=str, keep_default_na=False)

def load_matrix(path, ids):
    a = read(path)
    genes = a.iloc[:, 0]
    check(genes.ne('').all() and genes.is_unique, f'Invalid genes: {path.name}')
    a = a.iloc[:, 1:].apply(pd.to_numeric, errors='raise')
    check(a.columns.is_unique and list(a.columns) == list(ids), f'Patient order mismatch: {path.name}')
    x = a.to_numpy(float)
    check(x.shape == (1000, len(ids)) and np.isfinite(x).all(), f'Invalid matrix: {path.name}')
    check((x.std(axis=1, ddof=1) > 1e-8).all(), f'Constant genes: {path.name}')
    return list(genes), x.T

def assess(X, groups):
    # X: samples x genes. Centered categorical design includes the intercept.
    D = pd.get_dummies(pd.Series(groups), dtype=float).to_numpy()
    u, s, _ = np.linalg.svd(D, full_matrices=False)
    rank = int(np.linalg.matrix_rank(D))
    Q = u[:, :rank]
    C = X - X.mean(axis=0)
    R = C - Q @ (Q.T @ C)
    ss = (C*C).sum(axis=0)
    r2 = np.clip(1 - (R*R).sum(axis=0)/ss, 0, 1)
    n = len(X)
    adj = 1 - (1-r2)*(n-1)/(n-rank) if n > rank else np.full(len(r2), np.nan)
    # PCA on gene-standardized expression; diagnostic only.
    Z = C / C.std(axis=0, ddof=1)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pcs = U[:, :5]*S[:5]
    pc_res = pcs-Q@(Q.T@pcs)
    pc_r2 = np.clip(1-(pc_res*pc_res).sum(axis=0)/(pcs*pcs).sum(axis=0),0,1)
    counts = pd.Series(groups).value_counts()
    result = {'samples':n,'groups':len(counts),'min_group_size':int(counts.min()),
              'singleton_groups':int((counts==1).sum()),'design_rank':rank,
              'residual_df':n-rank,'median_gene_R2':float(np.median(r2)),
              'median_gene_adjusted_R2':float(np.median(adj)) if n>rank else None,
              'PC1_R2':float(pc_r2[0]),'PC2_R2':float(pc_r2[1]),
              'PC3_R2':float(pc_r2[2]),'PC4_R2':float(pc_r2[3]),'PC5_R2':float(pc_r2[4]),
              'genes_near_constant_after_projection':int((R.std(axis=0,ddof=1)<=1e-8).sum())}
    return result, counts

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    print('STEP 33A — TECHNICAL EFFECT PREFLIGHT (NO CORRELATIONS YET)')
    print('\n=== 1. VERIFY MATRICES AND SAMPLE METADATA ===')
    with zipfile.ZipFile(ARCHIVE) as z:
        with z.open(META1) as f: m1=read(f)
    m2=read(META2)
    print('GSE19804 metadata columns:', list(m1.columns))
    print('GSE32863 metadata columns:', list(m2.columns))
    check({'Sample','Patient','Condition'}<=set(m1.columns),'Unexpected discovery metadata schema')
    check({'GSM','Patient_ID','Condition','batch','beadchip'}<=set(m2.columns),'Unexpected validation metadata schema')
    m1=m1.rename(columns={'Sample':'GSM','Patient':'Patient_ID'})
    gene_order=None
    rows=[]; group_rows=[]; sample_rows=[]
    for ds, meta, n in [('GSE19804',m1,60),('GSE32863',m2,57)]:
        p=read(IN/f'Step32C_{ds}_Patient_Map.csv')
        check(len(p)==n and p.Patient_ID.is_unique and p.Patient_ID.ne('').all(), f'Invalid pair map: {ds}')
        check(meta.GSM.is_unique and meta.GSM.ne('').all(),f'Invalid sample metadata: {ds}')
        for condition in ['Normal','Tumor']:
            genes,X=load_matrix(IN/f'Step32C_{ds}_{condition}_1000.csv', p.Patient_ID)
            if gene_order is None: gene_order=genes
            check(genes==gene_order,'Gene order mismatch')
            check(set(p[condition])<=set(meta.GSM),'Missing metadata samples')
            aligned=meta.set_index('GSM').loc[p[condition].tolist()].reset_index()
            check(aligned.Patient_ID.tolist()==p.Patient_ID.tolist(),'Metadata patient IDs differ')
            check(aligned.Condition.str.strip().str.lower().eq(condition.lower()).all(),'Metadata condition differs')
            aligned.insert(0,'Dataset',ds)
            sample_rows.append(aligned)
            print(f'PASS: {ds} {condition}: {X.shape[1]} genes x {X.shape[0]} patients')
            if ds=='GSE32863':
                b=aligned.batch.str.strip(); c=aligned.beadchip.str.strip()
                check(b.ne('').all() and c.ne('').all(),'Missing batch or beadchip')
                factors={'Batch':b.tolist(),'Batch_x_Beadchip':list(zip(b,c))}
            else:
                # Only explicitly labeled processing variables in the archived metadata.
                factors={}
                for col in aligned.columns:
                    if col.lower().replace('_','') in {'batch','beadchip','chip','plate','scanbatch','processingbatch'}:
                        v=aligned[col].str.strip()
                        if v.ne('').all(): factors[col]=v.tolist()
                if not factors:
                    print('  No recognized complete technical fields in archived discovery metadata; effects not assessed.')
            for name,groups in factors.items():
                # Factorize tuple-valued batch/chip groups without separator collisions.
                labels=[str(g) for g in groups]
                result,counts=assess(X,labels)
                rows.append({'Dataset':ds,'Condition':condition,'Factor':name,**result})
                for label,count in counts.items():
                    group_rows.append({'Dataset':ds,'Condition':condition,'Factor':name,'Group':label,'Samples':int(count)})
                print(f"  {name}: groups={result['groups']}, singleton={result['singleton_groups']}, residual df={result['residual_df']}, median adjusted R2={result['median_gene_adjusted_R2']}, PC1 R2={result['PC1_R2']:.3f}, PC2 R2={result['PC2_R2']:.3f}")
    print('\n=== 2. SAVE DIAGNOSTICS ===')
    pd.concat(sample_rows,ignore_index=True).to_csv(OUT/'Step33A_Aligned_Sample_Metadata.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'Step33A_Technical_Effect_Summary.csv',index=False)
    pd.DataFrame(group_rows).to_csv(OUT/'Step33A_Technical_Group_Counts.csv',index=False)
    report={'status':'TECHNICAL_PREFLIGHT_COMPLETE','technical_diagnostics':rows,'discovery_metadata_columns':list(m1.columns),'expression_adjusted':False,'limitations':['R2 is descriptive and includes any biological variation associated with technical groups; not causal evidence.','Raw R2 increases with design complexity; adjusted R2 is reported for gene-level fits.','Missing technical metadata does not establish absence of technical effects.','Residualization is not performed; assess degrees of freedom before choosing sensitivity analysis.']}
    (OUT/'Step33A_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print('\n=== FINAL STEP 33A REPORT ===')
    print('Matrices verified: 4; common genes: 1000')
    print('Technical designs assessed:',len(rows))
    for row in rows:
        print(f"{row['Dataset']} {row['Condition']} {row['Factor']}: rank={row['design_rank']}, residual df={row['residual_df']}, median adjusted R2={row['median_gene_adjusted_R2']}, singleton groups={row['singleton_groups']}")
    print('Discovery technical metadata availability:', 'recognized fields present' if any(r['Dataset']=='GSE19804' for r in rows) else 'not established in archived metadata')
    print('Expression adjustment: NOT PERFORMED')
    print('Files saved: 4')
    print('STEP 33A COMPLETED — REVIEW TECHNICAL EFFECTS BEFORE CORRELATIONS')

if __name__=='__main__':
    main()
