"""Step36: topology of fixed-r=.5 and density=.02 positive networks.
Reuses Step35 exact selection rules; no new correlations or inferential tests.
"""
from pathlib import Path
import hashlib, json
from itertools import product
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr

PHASE = Path(__file__).resolve().parent.parent
SRC = PHASE/'Results'/'Step33B'
PREV = PHASE/'Results'/'Step35'
OUT = PHASE/'Results'/'Step36'
N = 1000
SETTINGS = [('FIXED_R',.5),('MATCHED_DENSITY',.02)]

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def corr(a,b):
    if len(a)<2 or np.ptp(a)==0 or np.ptp(b)==0: return np.nan
    return float(spearmanr(a,b).statistic)

def topology(v,i,j,idx,n):
    a,b,w=i[idx],j[idx],v[idx]
    A=coo_matrix((np.ones(2*len(idx),dtype=np.float64),(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr()
    W=coo_matrix((np.r_[w,w],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr()
    d=np.asarray(A.sum(axis=1)).ravel().astype(int)
    s=np.asarray(W.sum(axis=1)).ravel()
    nc,lab=connected_components(A,directed=False)
    sizes=np.bincount(lab,minlength=nc)
    # Each triangle contributes two oriented neighbor pairs to a node.
    tri2=np.asarray((A@A).multiply(A).sum(axis=1)).ravel()
    denom=d*(d-1)
    cl=np.divide(tri2,denom,out=np.zeros(n),where=denom>0)
    # Undirected assortativity: both orientations equally represented.
    x=np.r_[d[a],d[b]].astype(float); y=np.r_[d[b],d[a]].astype(float)
    assort=float(np.corrcoef(x,y)[0,1]) if len(x)>1 and np.ptp(x)>0 else np.nan
    trans=float(tri2.sum()/denom.sum()) if denom.sum() else np.nan
    check(d.sum()==2*len(idx) and sizes.sum()==n and np.all(cl<=1+1e-10),'Topology accounting error')
    check(np.isclose(s.sum(),2*w.sum()),'Strength accounting error')
    return dict(Nodes=n,Edges=len(idx),Density=len(idx)/len(v),Mean_Degree=float(d.mean()),Median_Degree=float(np.median(d)),Mean_Strength=float(s.mean()),Isolates=int((d==0).sum()),Components=nc,Largest_Component=int(sizes.max()),Mean_Local_Clustering_All_Nodes=float(cl.mean()),Mean_Local_Clustering_Degree_GE2=float(cl[d>=2].mean()) if (d>=2).any() else np.nan,Transitivity=trans,Degree_Assortativity=assort,Min_Retained_R=float(w.min()) if len(w) else np.nan,Mean_Retained_R=float(w.mean()) if len(w) else np.nan),d,s,cl,lab,sizes

def main():
    print('STEP 36 - NETWORK TOPOLOGY AND DESCRIPTIVE COMPARISON')
    manifest=PREV/'Step35_Input_SHA256_Manifest.csv'
    mf=pd.read_csv(manifest,dtype=str,keep_default_na=False)
    for r in mf.itertuples(index=False):
        p=PHASE/r.Path
        check(p.is_file() and sha(p)==r.SHA256,f'Prior input hash mismatch: {p}')
    settings_path=PREV/'Step35_All_Network_Settings.csv'
    overlap_path=PREV/'Step35_Edge_Overlap_Sensitivity.csv'
    old=pd.read_csv(settings_path); oldover=pd.read_csv(overlap_path)
    order=SRC/'Step33B_Gene_Order.csv'
    genes=pd.read_csv(order,dtype=str,keep_default_na=False).Gene_Symbol.to_numpy(dtype=str)
    check(len(genes)==N and len(set(genes))==N and all(genes),'Invalid gene order')
    OUT.mkdir(parents=True,exist_ok=True)
    edge_dir=OUT/'Networks'; edge_dir.mkdir(exist_ok=True)
    i,j=np.triu_indices(N,1); summaries=[]; node_tables=[]; graphs={}; paths=[manifest,settings_path,overlap_path,order]; files=[]
    for dataset,condition in product(['GSE19804','GSE32863'],['Normal','Tumor']):
        for variant in (['Raw'] if dataset=='GSE19804' else ['Raw','Batch','Batch_x_Beadchip']):
            p=SRC/f'Step33B_{dataset}_{condition}_{variant}.npz'; paths.append(p)
            with np.load(p,allow_pickle=False) as z:
                check(np.array_equal(z['genes'],genes),f'Gene order mismatch {p}')
                for method in ['Pearson','Spearman']:
                    r=z[method.lower()]; check(r.shape==(N,N) and np.isfinite(r).all() and np.max(np.abs(r-r.T))<1e-8 and np.max(np.abs(np.diag(r)-1))<1e-8 and np.max(np.abs(r))<=1+1e-8,'Invalid correlation matrix')
                    v=r[i,j]; pos=np.flatnonzero(v>0); ranked=pos[np.argsort(-v[pos],kind='stable')]
                    name='_'.join([dataset,condition,variant,method]); primary=variant=='Raw' and method=='Pearson'
                    for strategy,param in SETTINGS:
                        if strategy=='FIXED_R': idx=np.flatnonzero(v>=param)
                        else:
                            k=int(np.floor(len(v)*param+.5)); check(len(ranked)>=k,'Insufficient positive pairs'); idx=np.sort(ranked[:k])
                        stats,d,s,cl,lab,sizes=topology(v,i,j,idx,N)
                        b=old.loc[(old.Dataset==dataset)&(old.Condition==condition)&(old.Variant==variant)&(old.Method==method)&(old.Strategy==strategy)&np.isclose(old.Parameter,param)]
                        check(len(b)==1,f'Missing Step35 setting {name} {strategy}')
                        b=b.iloc[0]
                        for current,prior in [('Edges','Positive_Edges'),('Isolates','Isolates'),('Largest_Component','Largest_Component'),('Components','Components')]:
                            check(stats[current]==int(b[prior]),f'Step35 {prior} mismatch {name} {strategy}')
                        key=(name,strategy); graphs[key]=(idx,d,s)
                        base=dict(Network=name,Dataset=dataset,Condition=condition,Variant=variant,Method=method,Strategy=strategy,Parameter=param,Primary=primary)
                        summaries.append({**base,**stats})
                        node_tables.append(pd.DataFrame({**base,'Gene_Symbol':genes,'Degree':d,'Strength':s,'Local_Clustering':cl,'Component_ID':lab,'Component_Size':sizes[lab]}))
                        # Materialize all selected networks for later module analyses.
                        f=edge_dir/f'{name}_{strategy}_Edges.csv.gz'
                        pd.DataFrame({'Gene_A':genes[i[idx]],'Gene_B':genes[j[idx]],'Weight':v[idx]}).to_csv(f,index=False,compression={'method':'gzip','mtime':0}); files.append(f)
                    print('Verified and processed:',name)
    check(len(summaries)==32,'Wrong setting count')
    summaries=pd.DataFrame(summaries); nodes=pd.concat(node_tables,ignore_index=True)
    comparisons=[]
    for row in oldover.itertuples(index=False):
        if not any(row.Strategy==s and np.isclose(row.Parameter,p) for s,p in SETTINGS): continue
        a,da,sa=graphs[(row.Network_A,row.Strategy)]; b,db,sb=graphs[(row.Network_B,row.Strategy)]
        shared=len(np.intersect1d(a,b,assume_unique=True)); union=len(a)+len(b)-shared
        check(shared==int(row.Shared_Edges) and len(a)==int(row.Edges_A) and len(b)==int(row.Edges_B),'Step35 overlap mismatch')
        jac=shared/union if union else np.nan
        check(np.isclose(jac,row.Jaccard,equal_nan=True),'Step35 Jaccard mismatch')
        comparisons.append(dict(Comparison=row.Comparison,Network_A=row.Network_A,Network_B=row.Network_B,Strategy=row.Strategy,Parameter=row.Parameter,Edges_A=len(a),Edges_B=len(b),Shared_Edges=shared,Jaccard=jac,Spearman_Degree=corr(da,db),Spearman_Strength=corr(sa,sb)))
    check(len(comparisons)==72,'Wrong overlap comparison count')
    def save(df,name):
        p=OUT/name; df.to_csv(p,index=False); files.append(p)
    save(summaries,'Step36_All_Topology_Summary.csv')
    primary=summaries[summaries.Primary].copy(); save(primary,'Step36_Primary_Topology_Summary.csv')
    save(nodes,'Step36_All_Node_Metrics.csv')
    save(pd.DataFrame(comparisons),'Step36_Network_Comparisons.csv')
    save(pd.DataFrame({'Matrix_Index_Zero_Based':np.arange(N),'Gene_Symbol':genes}),'Step36_Gene_Order.csv')
    save(pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in paths]),'Step36_Input_SHA256_Manifest.csv')
    save(pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in files.copy()]),'Step36_Output_SHA256_Manifest.csv')
    report={'genes':N,'networks':16,'settings':dict(SETTINGS),'topology_rows':len(summaries),'comparisons':len(comparisons),'edge_files':32,'limitations':['Descriptive topology only; no significance tests.','Positive edges only; all 1000 nodes retained via gene order table.','Fixed density forces equal edge counts and may include weaker edges.','Fixed threshold and density exploratory choices; no optimized threshold claimed.','Discovery technical effects unknown; adjusted validation variants are sensitivity only.','Local clustering is unweighted; isolates and degree-one nodes have clustering zero.','Degree assortativity is unweighted.']}
    (OUT/'Step36_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 36 REPORT ===')
    print('Step35 settings verified: 32 / 32; overlaps verified: 72 / 72')
    print(primary[['Dataset','Condition','Strategy','Edges','Isolates','Largest_Component','Mean_Strength','Mean_Local_Clustering_All_Nodes','Degree_Assortativity']].to_string(index=False,float_format=lambda x:f'{x:.4f}'))
    c=pd.DataFrame(comparisons); raw=c.Network_A.str.endswith('Raw_Pearson')&c.Network_B.str.endswith('Raw_Pearson')
    print('\nPRIMARY NETWORK COMPARISONS:'); print(c.loc[raw,['Comparison','Network_A','Network_B','Strategy','Shared_Edges','Jaccard','Spearman_Degree']].to_string(index=False,float_format=lambda x:f'{x:.4f}'))
    print('32 edge files + 7 CSV tables + JSON report | Output:',OUT)
    print('STEP 36 COMPLETED - NEXT: WGCNA')

if __name__=='__main__': main()
