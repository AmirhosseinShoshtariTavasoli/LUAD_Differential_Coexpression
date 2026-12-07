"""Phase 4, Step 32C. Read-only source data; no DE-based selection."""
from pathlib import Path
from collections import defaultdict, Counter
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
P2 = PROJECT / 'phase 2' / 'step-19'
ARCHIVE = PROJECT / 'phase 1' / 'download-file' / 'Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip'
EXPR1 = 'GSE19804_gene_expression_median_preliminary.csv'
PAIR1 = 'GSE19804_paired_sample_map.csv'
DIFF1 = 'GSE19804_35F/median_paired_differences.csv'
EXPR2 = P2 / 'Step19/Step19B5_GSE32863_Gene_Expression.csv.gz'
PAIR2 = P2 / 'Step19/Step19B_GSE32863_Validated_Pairs.csv'
PROBES = P2 / 'Step19/Step19B5_Final_Probe_Mapping_Decisions.csv'
HGNC = P2 / 'Step20/Reference/hgnc_complete_set.txt'
OUT = PHASE / 'Results' / 'Step32C'
N_SELECT = 1000
TOL = 1e-8

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def matrix(source):
    # Read labels literally, including strings such as NA; numeric cells must parse.
    raw = pd.read_csv(source, dtype=str, keep_default_na=False)
    labels = raw.iloc[:, 0].str.strip()
    require(labels.ne('').all() and labels.is_unique, 'Blank/duplicate gene labels in expression matrix')
    values = raw.iloc[:, 1:].apply(pd.to_numeric, errors='raise')
    values.index = labels.to_numpy()
    values.index.name = 'Gene_Symbol'
    require(values.columns.is_unique and np.isfinite(values.to_numpy(dtype=float)).all(), 'Invalid expression values or columns')
    return values.astype(float)

def pair_map(source, id_col, n):
    p = pd.read_csv(source, dtype=str, keep_default_na=False).rename(columns={id_col: 'Patient_ID'})
    p = p[['Patient_ID', 'Normal', 'Tumor']].apply(lambda x: x.str.strip())
    require(len(p) == n and p['Patient_ID'].is_unique and p.ne('').all().all(), 'Invalid patient map')
    samples = p[['Normal', 'Tumor']].to_numpy().ravel()
    require(len(set(samples)) == 2*n, 'Repeated sample IDs in pairing')
    return p

def split(E, p):
    require(set(p['Normal']) | set(p['Tumor']) <= set(E.columns), 'Pair map refers to missing sample')
    normal = E.loc[:, p['Normal'].tolist()].copy()
    tumor = E.loc[:, p['Tumor'].tolist()].copy()
    normal.columns = tumor.columns = p['Patient_ID'].tolist()
    return normal, tumor

def lookup_hgnc():
    h = pd.read_csv(HGNC, sep='\t', dtype=str, keep_default_na=False)
    h = h[h['status'].eq('Approved')].copy()
    require(h['symbol'].is_unique and h['hgnc_id'].is_unique, 'Nonunique HGNC approved entries')
    approved = dict(zip(h['symbol'], h['hgnc_id']))
    previous = defaultdict(set)
    for row in h[['hgnc_id','prev_symbol']].itertuples(index=False):
        for s in row.prev_symbol.split('|'):
            if s.strip():
                previous[s.strip()].add(row.hgnc_id)
    by_id = h.set_index('hgnc_id')[['symbol','entrez_id']].to_dict('index')
    return approved, previous, by_id

def map_symbols(labels, approved, previous, by_id, probe_ids=None):
    rows = []
    case_counts = Counter(s.upper() for s in labels)
    for s in labels:
        hid = ''
        if s in approved:
            hid, status = approved[s], 'APPROVED_EXACT'
        elif len(previous.get(s, set())) == 1:
            hid, status = next(iter(previous[s])), 'UNIQUE_PREVIOUS'
        elif len(previous.get(s, set())) > 1:
            status = 'AMBIGUOUS_PREVIOUS'
        else:
            status = 'NO_FORMAL_HGNC_MATCH'
        info = by_id.get(hid, {})
        ent = info.get('entrez_id', '')
        rows.append({'Original_Symbol':s,'HGNC_ID':hid,'Approved_Symbol':info.get('symbol',''), 'HGNC_Entrez_ID':ent,'Mapping_Status':status})
    a = pd.DataFrame(rows)
    # Exclude all members of canonical collisions, not just later duplicates.
    cnt = Counter(a.loc[a.HGNC_ID.ne(''), 'HGNC_ID'])
    eligible = a.HGNC_ID.ne('')
    a.loc[eligible & a.HGNC_ID.map(cnt).gt(1), 'Mapping_Status'] = 'CANONICAL_COLLISION_EXCLUDED'
    a.loc[a.Original_Symbol.map(lambda x: case_counts[x.upper()] > 1), 'Mapping_Status'] = 'CASE_COLLISION_EXCLUDED'
    eligible = a.Mapping_Status.isin(['APPROVED_EXACT','UNIQUE_PREVIOUS'])
    if probe_ids is not None:
        # Every accepted probe for that historical label must have the same Entrez ID as HGNC.
        ok = [bool(e) and probe_ids.get(s, set()) == {e} for s,e in zip(a.Original_Symbol,a.HGNC_Entrez_ID)]
        a.loc[eligible & ~np.array(ok), 'Mapping_Status'] = 'ENTREZ_EVIDENCE_INSUFFICIENT_OR_CONFLICT'
    a['Eligible'] = a.Mapping_Status.isin(['APPROVED_EXACT','UNIQUE_PREVIOUS'])
    return a

def canonicalize(E, audit):
    m = audit.loc[audit.Eligible].set_index('Original_Symbol')['Approved_Symbol']
    result = E.loc[m.index].copy()
    result.index = m.to_numpy()
    result.index.name = 'Gene_Symbol'
    require(result.index.is_unique, 'Canonical mapping is not one-to-one')
    return result

def main():
    print('STEP 32C — VERIFY AND PREPARE CONDITION-SPECIFIC MATRICES')
    print('\n=== 1. VERIFY SOURCE MATRICES AND PAIRING ===')
    for p in [ARCHIVE,EXPR2,PAIR2,PROBES,HGNC]:
        require(p.is_file(), f'Missing file: {p}')
    with zipfile.ZipFile(ARCHIVE) as z:
        with z.open(EXPR1) as f: e1 = matrix(f)
        with z.open(PAIR1) as f: p1 = pair_map(f, 'patient_id', 60)
        with z.open(DIFF1) as f: d1 = matrix(f)
    e2 = matrix(EXPR2)
    p2 = pair_map(PAIR2, 'Patient_ID', 57)
    require(e1.shape == (21655,120) and e2.shape == (24868,116), 'Unexpected source matrix dimensions')
    n1,t1 = split(e1,p1)
    n2,t2 = split(e2,p2)
    require(set(d1.index)==set(e1.index) and set(d1.columns)==set(p1.Patient_ID), 'Archived paired differences do not align with preliminary matrix')
    d1 = d1.loc[e1.index,p1.Patient_ID.tolist()]
    error = float(np.max(np.abs((t1-n1).to_numpy()-d1.to_numpy())))
    print(f'GSE19804: {e1.shape}; matched pairs: {len(p1)}')
    print(f'GSE32863: {e2.shape}; matched pairs: {len(p2)}; unused samples: {len(e2.columns)-2*len(p2)}')
    print(f'Maximum archived paired-difference disagreement: {error:.12g}')
    require(error <= TOL, 'Preliminary GSE19804 matrix does not reproduce final paired differences; STOP and review archive')
    print('PASS: archived paired differences reproduced (not an independent raw-data reconstruction)')
    print('\n=== 2. HARMONIZE COMMON GENES ===')
    approved, previous, by_id = lookup_hgnc()
    probes = pd.read_csv(PROBES, dtype=str, keep_default_na=False)
    kept = probes[probes.Mapping_Decision.eq('ACCEPTED')]
    require(len(kept)==35206, 'Accepted-probe count differs from Step19')
    probe_ids = kept.groupby('Gene_Symbol')['Entrez_Gene_ID'].agg(lambda s: set(x.strip() for x in s)).to_dict()
    a1 = map_symbols(e1.index, approved, previous, by_id)
    a2 = map_symbols(e2.index, approved, previous, by_id, probe_ids)
    print('GSE19804 mapping:', a1.Mapping_Status.value_counts().to_dict())
    print('GSE32863 mapping:', a2.Mapping_Status.value_counts().to_dict())
    n1,t1 = canonicalize(n1,a1),canonicalize(t1,a1)
    n2,t2 = canonicalize(n2,a2),canonicalize(t2,a2)
    common = sorted(set(n1.index)&set(n2.index))
    print('Common canonical genes:', len(common))
    print('\n=== 3. SELECT GENES BY DISCOVERY WITHIN-CONDITION VARIABILITY ===')
    sd = pd.DataFrame({'Discovery_Normal_SD':n1.loc[common].std(axis=1,ddof=1),
                       'Discovery_Tumor_SD':t1.loc[common].std(axis=1,ddof=1),
                       'Validation_Normal_SD':n2.loc[common].std(axis=1,ddof=1),
                       'Validation_Tumor_SD':t2.loc[common].std(axis=1,ddof=1)})
    sd.index.name='Gene_Symbol'
    sd['Pass_Nonconstant_All_4'] = sd.min(axis=1)>TOL
    sd['Discovery_Within_Condition_SD'] = np.sqrt((sd.Discovery_Normal_SD**2 + sd.Discovery_Tumor_SD**2)/2)
    sd = sd.reset_index().sort_values(['Pass_Nonconstant_All_4','Discovery_Within_Condition_SD','Gene_Symbol'],ascending=[False,False,True]).reset_index(drop=True)
    sd['Discovery_Rank'] = pd.Series(pd.NA,index=sd.index,dtype='Int64')
    valid = sd.Pass_Nonconstant_All_4
    sd.loc[valid,'Discovery_Rank'] = np.arange(1,int(valid.sum())+1)
    require(valid.sum()>=N_SELECT,'Not enough common nonconstant genes')
    sd['Selected_1000'] = valid & sd.Discovery_Rank.le(N_SELECT).fillna(False)
    genes = sd.loc[sd.Selected_1000,'Gene_Symbol'].tolist()
    require(len(genes)==N_SELECT,'Incorrect selected gene count')
    print('Common nonconstant genes:',int(valid.sum()))
    print('Selected genes:',len(genes))
    print('Top 10:',', '.join(genes[:10]))
    print('\n=== 4. SAVE MATRICES AND AUDIT ===')
    OUT.mkdir(parents=True,exist_ok=True)
    for name,m in [('GSE19804_Normal',n1),('GSE19804_Tumor',t1),('GSE32863_Normal',n2),('GSE32863_Tumor',t2)]:
        # Keep patient order identical within each paired cohort.
        f=OUT/f'Step32C_{name}_1000.csv'
        m.loc[genes].to_csv(f)
        print(f'{f.name}: {m.loc[genes].shape}')
    a1.to_csv(OUT/'Step32C_GSE19804_Mapping_Audit.csv',index=False)
    a2.to_csv(OUT/'Step32C_GSE32863_Mapping_Audit.csv',index=False)
    sd.to_csv(OUT/'Step32C_Common_Gene_Variability_Ranking.csv',index=False)
    sd.loc[sd.Selected_1000].to_csv(OUT/'Step32C_Selected_1000_Genes.csv',index=False)
    p1.to_csv(OUT/'Step32C_GSE19804_Patient_Map.csv',index=False)
    p2.to_csv(OUT/'Step32C_GSE32863_Patient_Map.csv',index=False)
    report={'source_sha256':{str(p.relative_to(PROJECT)):sha256(p) for p in [ARCHIVE,EXPR2,PAIR2,PROBES,HGNC]},
            'archive_members':[EXPR1,PAIR1,DIFF1],'max_paired_difference_error':error,'common_genes':len(common),
            'common_nonconstant_genes':int(valid.sum()),'selected':len(genes),'discovery_pairs':len(p1),'validation_pairs':len(p2),
            'selection':'Top discovery pooled within-condition SD; validation only measured/nonconstant QC; no DE filter',
            'mapping':'Exact approved or unique previous HGNC symbols; collisions excluded; validation accepted probe Entrez agreement required',
            'limitations':['Discovery symbol identity and probe sequence specificity not independently verified','Paired difference check does not verify condition-invariant expression offsets','No batch correction, correlation analysis or network construction performed','Validation availability constrains shared gene universe']}
    (OUT/'Step32C_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 32C REPORT ===')
    print('Maximum paired-difference error:',error)
    print('Common canonical genes:',len(common))
    print('Common nonconstant genes:',int(valid.sum()))
    print('Selected:',len(genes))
    print('Matrix dimensions: discovery 1000 x 60 each; validation 1000 x 57 each')
    print('Batch/chip effects: NOT adjusted; assess before correlations')
    print('Saved files: 11')
    print('STEP 32C COMPLETED')

if __name__=='__main__':
    main()
