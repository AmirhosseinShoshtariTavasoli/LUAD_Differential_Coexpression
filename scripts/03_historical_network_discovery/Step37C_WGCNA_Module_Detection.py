"""Step 37C: signed WGCNA modules from cached Pearson correlations.
Primary beta=10; raw sensitivity beta=8,13; technical sensitivity beta=10.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import tempfile
import numpy as np
import pandas as pd

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE / 'Results' / 'Step33B'
PREP = PHASE / 'Results' / 'Step32C'
DIAG = PHASE / 'Results' / 'Step37B'
OUT = PHASE / 'Results' / 'Step37C'
RSCRIPT = Path(r'C:\Program Files\R\R-4.6.2\bin\Rscript.exe')
R_CODE = r'''
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
suppressPackageStartupMessages(library(WGCNA))
set.seed(2026)
expr <- read.csv(args[2], check.names=FALSE, colClasses=c('character', rep('numeric',1000)), na.strings=NULL)
patients <- expr[[1]]
x <- as.data.frame(expr[,-1,drop=FALSE], check.names=FALSE)
rownames(x) <- patients
n <- ncol(x)
stopifnot(n==1000L, all(is.finite(as.matrix(x))), !anyDuplicated(colnames(x)))
beta <- as.integer(args[3])
con <- file(args[1], 'rb')
v <- readBin(con, what='double', n=n*n, size=8L, endian='little')
close(con)
stopifnot(length(v)==n*n)
a <- matrix(v, nrow=n, byrow=TRUE)
stopifnot(all(is.finite(a)), max(abs(a-t(a)))<1e-8, min(a)>=0, max(a)<=1)
diag(a) <- 1
TOM <- WGCNA::TOMsimilarity(a, TOMType='signed', TOMDenom='min', verbose=0)
stopifnot(all(is.finite(TOM)), max(abs(TOM-t(TOM)))<1e-8, min(TOM)> -1e-8, max(TOM)<1+1e-8)
diss <- 1-TOM
diss[diss<0] <- 0
diag(diss) <- 0
tree <- stats::hclust(as.dist(diss), method='average')
labels <- dynamicTreeCut::cutreeDynamic(dendro=tree, distM=diss,
    method='hybrid', deepSplit=2, pamRespectsDendro=TRUE,
    minClusterSize=30, verbose=0)
initial <- WGCNA::labels2colors(labels)
colors <- initial
if (length(setdiff(unique(colors),'grey'))>=2L) {
    merged <- WGCNA::mergeCloseModules(x, colors, cutHeight=0.25,
        useAbs=FALSE, impute=FALSE, trapErrors=FALSE, verbose=0)
    colors <- as.character(merged$colors)
}
stopifnot(length(colors)==n, !anyNA(colors), all((initial=='grey')==(colors=='grey')))
mods <- sort(setdiff(unique(colors),'grey'))
kME <- rep(NA_real_, n)
kWithin <- rep(NA_real_, n)
diag(a) <- 0
ME <- data.frame(Patient_ID=patients, check.names=FALSE)
if (length(mods)>0L) {
    eig <- WGCNA::moduleEigengenes(x, colors, excludeGrey=TRUE,
        impute=FALSE, trapErrors=FALSE)
    stopifnot(isTRUE(eig$allOK))
    E <- eig$eigengenes
    stopifnot(nrow(E)==nrow(x), setequal(colnames(E),paste0('ME',mods)), all(is.finite(as.matrix(E))))
    ME <- cbind(ME, E)
    for (m in mods) {
        i <- which(colors==m)
        kME[i] <- as.numeric(stats::cor(x[,i,drop=FALSE], E[[paste0('ME',m)]]))
        kWithin[i] <- rowSums(a[i,i,drop=FALSE])
    }
}
stopifnot(all(is.finite(kME[colors!='grey'])), all(is.finite(kWithin[colors!='grey'])))
result <- data.frame(Gene_Symbol=colnames(x), Initial_Module=initial,
                     Module=colors, kME=kME, kWithin=kWithin,
                     Total_Weighted_Connectivity=rowSums(a), check.names=FALSE)
write.csv(result, paste0(args[4], '_Membership.csv'), row.names=FALSE, na='')
write.csv(ME, paste0(args[4], '_Eigengenes.csv'), row.names=FALSE, na='')
saveRDS(list(tree=tree, initial=initial, colors=colors, genes=colnames(x), beta=beta),
        paste0(args[4], '_Dendrogram.rds'))
writeLines(capture.output(sessionInfo()), args[5])
'''


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def residualize(x, groups):
    z = x.copy()
    codes, levels = pd.factorize(pd.Series(groups, dtype=object), sort=False)
    require((codes >= 0).all(), 'Missing technical group')
    for i in range(len(levels)):
        mask = codes == i
        z[mask] -= x[mask].mean(axis=0)
    return z, len(levels)


def expression(dataset, condition, variant, genes, meta):
    f = PREP / f'Step32C_{dataset}_{condition}_1000.csv'
    p = read(PREP / f'Step32C_{dataset}_Patient_Map.csv')
    patients = p.Patient_ID.tolist()
    require(len(patients)==(60 if dataset=='GSE19804' else 57) and len(set(patients))==len(patients), 'Invalid patients')
    a = read(f)
    require(a.iloc[:,0].tolist()==genes and a.columns[1:].tolist()==patients, f'Expression alignment mismatch: {f}')
    x = a.iloc[:,1:].apply(pd.to_numeric,errors='raise').to_numpy(float).T
    m = meta[meta.Dataset.eq(dataset)&meta.Condition.str.strip().str.lower().eq(condition.lower())].copy()
    require(m.Patient_ID.is_unique and set(m.Patient_ID)==set(patients), 'Metadata patient mismatch')
    m=m.set_index('Patient_ID').loc[patients]
    require(m.GSM.tolist()==p[condition].tolist(), 'Metadata sample mismatch')
    rank=1
    if variant!='Raw':
        b,c=m.batch.str.strip(),m.beadchip.str.strip()
        require(b.ne('').all() and c.ne('').all(),'Missing technical labels')
        groups=b.tolist() if variant=='Batch' else list(zip(b,c))
        x,rank=residualize(x,groups)
        require(rank==(2 if variant=='Batch' else 16),'Unexpected design rank')
    require(np.isfinite(x).all() and (x.std(axis=0,ddof=1)>1e-8).all(),'Invalid expression values')
    frame=pd.DataFrame(x,columns=genes)
    frame.insert(0,'Patient_ID',patients)
    return frame, len(patients)-rank


def main():
    print('STEP 37C - SIGNED WGCNA MODULE DETECTION',flush=True)
    print('Cached Pearson; beta=10 primary, beta=8/13 raw sensitivity; min module size=30',flush=True)
    require(RSCRIPT.is_file(), f'Rscript not found: {RSCRIPT}')
    OUT.mkdir(parents=True,exist_ok=True)
    manifest=[]
    # Verify original expression inputs and cached correlations against previous steps.
    for folder,name,path_col in [(SRC,'Step33B_Input_Manifest.csv','Path'),(DIAG,'Step37B_Input_SHA256_Manifest.csv','File')]:
        manifest_path=folder/name
        manifest.append({'File':str(manifest_path.relative_to(PHASE)),'SHA256':sha(manifest_path)})
        for row in read(manifest_path).to_dict('records'):
            path=PHASE/row[path_col]
            require(sha(path)==row['SHA256'],f'Changed input: {path}')
            manifest.append({'File':str(path.relative_to(PHASE)),'SHA256':row['SHA256']})
    genes=read(SRC/'Step33B_Gene_Order.csv').Gene_Symbol.tolist()
    require(len(genes)==1000 and len(set(genes))==1000 and all(genes),'Invalid gene order')
    meta=read(PHASE/'Results'/'Step33A'/'Step33A_Aligned_Sample_Metadata.csv')
    fit_path=DIAG/'Step37B_All_Power_Diagnostics.csv'
    fits=pd.read_csv(fit_path)
    require(len(fits)==240,'Unexpected soft-threshold diagnostic rows')
    manifest.append({'File':str(fit_path.relative_to(PHASE)),'SHA256':sha(fit_path)})
    configs=[(d,c,v,b) for d in ['GSE19804','GSE32863'] for c in ['Normal','Tumor']
             for v in (['Raw'] if d=='GSE19804' else ['Raw','Batch','Batch_x_Beadchip'])
             for b in ([10,8,13] if v=='Raw' else [10])]
    require(len(configs)==16,'Unexpected run count')
    engine=OUT/'Step37C_WGCNA_Engine.R'
    engine.write_text(R_CODE,encoding='utf-8')
    summary=[]; sizes=[]; membership=[]
    with tempfile.TemporaryDirectory(prefix='wgcna37c_') as t:
        tmp=Path(t)
        for d,c,v,b in configs:
            tag=f'{d}_{c}_{v}_Beta{b}'
            print(f'\n=== {tag} ===',flush=True)
            with np.load(SRC/f'Step33B_{d}_{c}_{v}.npz',allow_pickle=False) as data:
                require(data['genes'].astype(str).tolist()==genes,'Cached gene order differs')
                r=np.asarray(data['pearson'],float)
                cached_df=int(data['residual_df'])
            require(r.shape==(1000,1000) and np.isfinite(r).all() and np.max(np.abs(r-r.T))<1e-8 and np.max(np.abs(np.diag(r)-1))<1e-8 and r.min()>=-1-1e-8 and r.max()<=1+1e-8,'Invalid correlation matrix')
            a=((np.clip(r,-1,1)+1)/2)**b
            np.fill_diagonal(a,1)
            mean_k=(a.sum()-len(genes))/len(genes)
            fit=fits.loc[fits.Dataset.eq(d)&fits.Condition.eq(c)&fits.Variant.eq(v)&fits.Power.eq(b)]
            require(len(fit)==1 and np.isclose(mean_k,fit['mean.k.'].iloc[0],rtol=1e-6),'Connectivity differs from Step37B')
            frame,df=expression(d,c,v,genes,meta)
            require(df==cached_df,'Residual df mismatch')
            a.astype('<f8').tofile(tmp/'adjacency.bin')
            frame.to_csv(tmp/'expression.csv',index=False)
            prefix=OUT/f'Step37C_{tag}'
            subprocess.run([str(RSCRIPT),'--vanilla',str(engine),str(tmp/'adjacency.bin'),str(tmp/'expression.csv'),str(b),str(prefix),str(OUT/'Step37C_R_Session_Info.txt')],check=True)
            m=read(Path(str(prefix)+'_Membership.csv'))
            e=read(Path(str(prefix)+'_Eigengenes.csv'))
            require(m.Gene_Symbol.tolist()==genes and m.Module.ne('').all(),'Module output mismatch')
            require(e.Patient_ID.tolist()==frame.Patient_ID.tolist(),'Eigengene patient mismatch')
            cnt=m.Module.value_counts(); assigned=m.Module.ne('grey'); modules=cnt.drop('grey',errors='ignore')
            require(set(e.columns[1:])=={'ME'+k for k in modules.index},'Eigengene columns mismatch')
            require(modules.empty or modules.min()>=30,'Unexpected small module')
            k=pd.to_numeric(m.Total_Weighted_Connectivity,errors='raise').to_numpy()
            require(np.allclose(k,a.sum(axis=1)-1,rtol=1e-6,atol=1e-8),'Connectivity output mismatch')
            for col in ['kME','kWithin']:
                require(m.loc[~assigned,col].eq('').all() and np.isfinite(pd.to_numeric(m.loc[assigned,col],errors='raise')).all(),f'Invalid {col}')
            row={'Dataset':d,'Condition':c,'Variant':v,'Power':b,'Samples':len(frame),'Residual_DF':df,'Initial_Modules':int(m.Initial_Module.ne('grey').groupby(m.Initial_Module).any().sum()),'Final_Modules':len(modules),'Assigned_Genes':int(assigned.sum()),'Grey_Genes':int((~assigned).sum()),'Largest_Module':int(modules.max()) if len(modules) else 0,'Mean_Connectivity':float(mean_k),'Scale_Free_R2':float(fit['SFT.R.sq'].iloc[0])}
            summary.append(row)
            for mod,count in cnt.items():
                sizes.append({'Dataset':d,'Condition':c,'Variant':v,'Power':b,'Module':mod,'Genes':int(count),'Assigned_Module':mod!='grey'})
            m.insert(0,'Power',b);m.insert(0,'Variant',v);m.insert(0,'Condition',c);m.insert(0,'Dataset',d);membership.append(m)
            print(f"Modules: {row['Final_Modules']} | assigned: {row['Assigned_Genes']} | grey: {row['Grey_Genes']} | largest: {row['Largest_Module']}",flush=True)
    s=pd.DataFrame(summary)
    s.to_csv(OUT/'Step37C_Module_Summary.csv',index=False)
    pd.DataFrame(sizes).to_csv(OUT/'Step37C_Module_Sizes.csv',index=False)
    pd.concat(membership,ignore_index=True).to_csv(OUT/'Step37C_All_Module_Membership.csv',index=False)
    pd.DataFrame(manifest).drop_duplicates().to_csv(OUT/'Step37C_Input_SHA256_Manifest.csv',index=False)
    report={'primary_power':10,'raw_sensitivity_powers':[8,13],'technical_sensitivity_power':10,'power_choice':'Discovery compromise: beta10 retains mean connectivity >=5 in both discovery conditions but tumor R2 is below .85. No common eligible power.','network':'signed adjacency from cached Pearson; signed TOM min denominator; average linkage; hybrid dynamic tree cut; min cluster 30; deepSplit 2; merge cut height .25; no KME reassignment','runs':len(s),'limitations':['Exploratory modules; no preservation or significance tests yet.','Grey means unassigned, not a biological module. Module colors are local to each run.','Technical effects in discovery unknown; adjusted validation is sensitivity only.','WGCNA manual workflow, not blockwiseModules with default reassignment.','Variance-selected 1000-gene universe.'], 'summary':summary}
    (OUT/'Step37C_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print('\n=== FINAL STEP 37C REPORT ===')
    print('Runs:',len(s),'| primary 4 | raw power sensitivity 8 | technical sensitivity 4')
    print(s.loc[s.Variant.eq('Raw')&s.Power.eq(10)].round(4).to_string(index=False))
    print('Module preservation and significance: NOT TESTED')
    print('Output:',OUT)
    print('STEP 37C COMPLETED - NEXT: COMMUNITY DETECTION')


if __name__=='__main__':
    main()
