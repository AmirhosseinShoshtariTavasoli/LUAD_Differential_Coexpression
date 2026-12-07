"""Step 37B: signed WGCNA soft-threshold diagnostics using cached Pearson matrices."""
from pathlib import Path
import hashlib
import json
import subprocess
import tempfile
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
SOURCE = PHASE / 'Results' / 'Step33B'
OUT = PHASE / 'Results' / 'Step37B'
RSCRIPT = Path(r'C:\Program Files\R\R-4.6.2\bin\Rscript.exe')
POWERS = list(range(1, 31))
R_CODE = r'''
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
suppressPackageStartupMessages(library(WGCNA))
n <- as.integer(args[3])
con <- file(args[1], 'rb')
values <- readBin(con, what='double', n=n*n, size=8L, endian='little')
close(con)
stopifnot(length(values)==n*n)
sim <- matrix(values, nrow=n, ncol=n, byrow=TRUE)
stopifnot(all(is.finite(sim)), max(abs(sim-t(sim)))<1e-8,
          max(abs(diag(sim)-1))<1e-8, min(sim)>=0, max(sim)<=1)
fit <- WGCNA::pickSoftThreshold.fromSimilarity(
    sim, powerVector=1:30, RsquaredCut=0.85,
    blockSize=n, verbose=0)
f <- fit$fitIndices
stopifnot(nrow(f)==30, all(f$Power==1:30))
write.csv(f, args[2], row.names=FALSE)
cat('WGCNA version:', as.character(packageVersion('WGCNA')), '\n')
'''


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load_similarity(path, expected_genes):
    with np.load(path, allow_pickle=False) as data:
        genes = data['genes'].astype(str).tolist()
        r = np.asarray(data['pearson'], dtype=np.float64)
    n = len(expected_genes)
    require(genes == expected_genes, f'Gene order mismatch: {path.name}')
    require(r.shape == (n, n) and np.isfinite(r).all(), f'Invalid matrix: {path.name}')
    require(np.max(np.abs(r-r.T)) < 1e-8 and np.max(np.abs(np.diag(r)-1)) < 1e-8,
            f'Invalid symmetry/diagonal: {path.name}')
    require(r.min() >= -1-1e-8 and r.max() <= 1+1e-8, f'Correlation outside range: {path.name}')
    sim = (np.clip(r, -1, 1) + 1)/2
    np.fill_diagonal(sim, 1)
    return sim


def main():
    print('STEP 37B - SIGNED WGCNA SOFT-THRESHOLD DIAGNOSTICS', flush=True)
    print('Cached Pearson correlations only; no correlation recalculation.', flush=True)
    if not RSCRIPT.is_file():
        raise FileNotFoundError(RSCRIPT)
    order = SOURCE / 'Step33B_Gene_Order.csv'
    genes = pd.read_csv(order, dtype=str, keep_default_na=False)['Gene_Symbol'].tolist()
    require(len(genes)==1000 and len(set(genes))==1000 and all(genes), 'Invalid gene order')
    OUT.mkdir(parents=True, exist_ok=True)
    rpath = OUT / 'Step37B_WGCNA_Fit_Engine.R'
    rpath.write_text(R_CODE, encoding='utf-8')
    frames = []
    manifest = [{'File': str(order.relative_to(PHASE)), 'SHA256': sha(order)}]
    configs = [(d,c,v) for d in ['GSE19804','GSE32863'] for c in ['Normal','Tumor']
               for v in (['Raw'] if d=='GSE19804' else ['Raw','Batch','Batch_x_Beadchip'])]
    with tempfile.TemporaryDirectory(prefix='wgcna37b_') as temp:
        temp = Path(temp)
        for dataset, condition, variant in configs:
            tag = f'{dataset}_{condition}_{variant}'
            path = SOURCE / f'Step33B_{tag}.npz'
            sim = load_similarity(path, genes)
            manifest.append({'File':str(path.relative_to(PHASE)), 'SHA256':sha(path)})
            raw = temp / 'similarity.bin'
            sim.astype('<f8').tofile(raw)
            table = temp / 'fit.csv'
            table.unlink(missing_ok=True)
            print(f'\n=== {tag} ===', flush=True)
            subprocess.run([str(RSCRIPT), '--vanilla', str(rpath), str(raw), str(table), str(len(genes))], check=True)
            f = pd.read_csv(table)
            needed = {'Power','SFT.R.sq','slope','mean.k.'}
            require(needed <= set(f.columns), f'Unexpected WGCNA fit columns: {list(f.columns)}')
            require(f.Power.tolist()==POWERS, 'Unexpected power grid')
            # Diagnostic only: a negative slope and R2 >= .85 with mean k >= 5.
            # Mean k floor is an exploratory choice, not a significance threshold.
            f['Meets_Exploratory_Criteria'] = ((f['SFT.R.sq']>=.85)&(f['slope']<0)&(f['mean.k.']>=5))
            # Independently check the signed adjacency mean connectivity.
            for row in f.itertuples(index=False, name=None):
                b = int(row[f.columns.get_loc('Power')])
                observed = float(row[f.columns.get_loc('mean.k.')])
                expected = float((np.power(sim,b).sum()-len(genes))/len(genes))
                require(np.isclose(observed, expected, rtol=1e-6, atol=1e-7),
                        f'Signed connectivity mismatch at power {b}: {observed} vs {expected}')
            f.insert(0,'Variant',variant); f.insert(0,'Condition',condition); f.insert(0,'Dataset',dataset)
            frames.append(f)
            candidates = f.loc[f.Meets_Exploratory_Criteria,'Power'].tolist()
            print('Powers meeting diagnostic criteria:', candidates or 'None', flush=True)
            print(f.loc[f.Power.isin([2,4,6,8,10,12,16,20,24,30]), ['Power','SFT.R.sq','slope','mean.k.']].round(4).to_string(index=False), flush=True)
    all_fits = pd.concat(frames,ignore_index=True)
    require(len(all_fits)==240, 'Unexpected number of fit rows')
    all_fits.to_csv(OUT/'Step37B_All_Power_Diagnostics.csv',index=False)
    discovery = all_fits[(all_fits.Dataset=='GSE19804')&(all_fits.Variant=='Raw')]
    eligible = discovery.groupby('Power')['Meets_Exploratory_Criteria'].all()
    shared = [int(x) for x in eligible.index[eligible]]
    report = {'genes':1000,'correlation_matrices_reused':8,'powers':POWERS,'fit_rows':len(all_fits),
              'signed_similarity':'(1 + Pearson r) / 2','diagnostic_R2_cutoff':0.85,
              'mean_connectivity_floor_exploratory':5,'negative_slope_required':True,
              'common_discovery_candidate_powers':shared,'selected_power':None,
              'selection_policy':'Choose common power using discovery diagnostics only; validation and technical variants are descriptive sensitivity checks.',
              'limitations':['Scale-free fit is a heuristic, not a hypothesis test.','No automatic power selection; if criteria fail, examine fit and connectivity tradeoff.','Raw discovery technical effects unknown.']}
    (OUT/'Step37B_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    pd.DataFrame(manifest).to_csv(OUT/'Step37B_Input_SHA256_Manifest.csv',index=False)
    print('\n=== FINAL STEP 37B REPORT ===')
    print('Cached Pearson matrices reused: 8 (4 raw, 4 adjusted sensitivity)')
    print('Powers per matrix: 30 | Total fit rows:', len(all_fits))
    print('Common discovery powers meeting exploratory criteria:',shared or 'None')
    print('Selected power: PENDING REVIEW')
    print('Output:', OUT)
    print('STEP 37B COMPLETED - NEXT: MODULE DETECTION AFTER POWER REVIEW')

if __name__=='__main__':
    main()
