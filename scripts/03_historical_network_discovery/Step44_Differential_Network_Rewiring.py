"""Step44: differential coexpression, topology rewiring, paired validation bootstrap.
No reclustering, enrichment, DE or edge-wise significance tests.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PHASE=Path(__file__).resolve().parent.parent
PROJECT=PHASE.parent
R=PHASE/'Results'; OUT=R/'Step44'
DS=['GSE19804','GSE32863']; COND=['Normal','Tumor']; VAR=['Raw','Batch','Batch_x_Beadchip']
KEY=['Method','Condition','Discovery_Module']
B=1000; SEED=4401; TOP=200

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def flag(s):
    s=s.astype(str).str.lower().str.strip();check(s.isin(['true','false','1','0']).all(),'Invalid Boolean');return s.isin(['true','1'])

def unit(x):
    z=x-x.mean(axis=0);norm=np.linalg.norm(z,axis=0)
    if np.any(norm<=1e-8): return None
    return z/norm

def module_values(z,M):
    # z: patients x genes, centered and unit L2 norm columns.
    # Sum of distinct pair correlations = (squared norm of summed columns - size)/2.
    size=M.sum(axis=0);u=z@M;total=z.sum(axis=1,keepdims=True)
    within=((u*u).sum(axis=0)-size)/(size*(size-1))
    between=(u*(total-u)).sum(axis=0)/(size*(z.shape[1]-size))
    return within,within-between

def edge_values(z,i,j): return (z[:,i]*z[:,j]).sum(axis=0)

def paired_bootstrap(xn,xt,M,i,j,B=1000,seed=4401):
    rng=np.random.default_rng(seed);n=len(xn);w=[];c=[];e=[];failed=0
    for _ in range(B):
        idx=rng.integers(0,n,size=n);a=unit(xn[idx]);b=unit(xt[idx])
        if a is None or b is None: failed+=1;continue
        aw,ac=module_values(a,M);bw,bc=module_values(b,M)
        w.append(bw-aw);c.append(bc-ac);e.append(edge_values(b,i,j)-edge_values(a,i,j))
    check(len(w)>=.95*B,'Too many constant-gene bootstrap draws; review data')
    return np.asarray(w),np.asarray(c),np.asarray(e),failed

def rho(x,y):
    return float(spearmanr(x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else np.nan

def matrix_module(a,idx):
    sub=a[np.ix_(idx,idx)];outside=np.setdiff1d(np.arange(len(a)),idx)
    within=float(sub[np.triu_indices(len(idx),1)].mean())
    return within,within-float(a[np.ix_(idx,outside)].mean())

def bounds(x): return np.quantile(x,[.025,.975],axis=0)

def main():
    print('STEP 44 - DIFFERENTIAL NETWORK REWIRING AND PAIRED VALIDATION BOOTSTRAP',flush=True)
    inputs=set()
    def read(p,**kw): inputs.add(p);return pd.read_csv(p,keep_default_na=False,**kw)
    def report(step):
        p=R/step/f'{step}_Report.json';inputs.add(p);return json.loads(p.read_text(encoding='utf-8'))
    q=report('Step43');check(q['focus_modules']==34 and q['unique_robust_gene_symbols']==91,'Step43 incomplete')
    for p,root in [(R/'Step43'/'Step43_Input_SHA256_Manifest.csv',PROJECT),(R/'Step33B'/'Step33B_Input_Manifest.csv',PHASE)]:
        for row in read(p,dtype=str).itertuples(index=False):
            f=root/row.Path;check(f.is_file() and sha(f)==row.SHA256,f'Input hash mismatch: {f}');inputs.add(f)
    genes=read(R/'Step36'/'Step36_Gene_Order.csv',dtype=str).Gene_Symbol.tolist();n=len(genes);check(n==len(set(genes))==1000,'Gene order mismatch')
    pos={g:i for i,g in enumerate(genes)};i,j=np.triu_indices(n,1);pairs=len(i)
    mem=read(R/'Step41'/'Step41_Discovery_Module_Memberships.csv',dtype=str);mem=mem[flag(mem.Focus)]
    groups=[]
    for key,g in mem.groupby(KEY,sort=True):
        idx=np.array(sorted(pos[x] for x in g.Gene_Symbol),dtype=int);check(len(idx)==len(set(idx)) and 30<=len(idx)<n,'Invalid module');groups.append((key,idx))
    check(len(groups)==34,'Focus module mismatch');M=np.zeros((n,len(groups)))
    for k,(_,idx) in enumerate(groups):M[idx,k]=1
    hubs=read(R/'Step43'/'Step43_Unique_Robust_Hubs_By_Condition.csv',dtype=str)
    check(len(hubs)==102 and hubs.Gene_Symbol.nunique()==91,'Hub count mismatch');hubset=set(hubs[['Condition','Gene_Symbol']].itertuples(index=False,name=None))
    mats={}; deltas={}; graphs={}; summaries=[]; gene_rows=[]; edge_rows=[]; module_rows=[]
    for ds in DS:
        for v in (['Raw'] if ds==DS[0] else VAR):
            for c in COND:
                p=R/'Step33B'/f'Step33B_{ds}_{c}_{v}.npz';inputs.add(p)
                with np.load(p,allow_pickle=False) as z:
                    check(z['genes'].tolist()==genes,'Cached gene order mismatch');a=z['pearson'].astype(float)
                check(a.shape==(n,n) and np.isfinite(a).all() and np.allclose(a,a.T,atol=1e-8) and np.allclose(np.diag(a),1,atol=1e-8),'Invalid correlation matrix');mats[ds,v,c]=a
                for s in ['FIXED_R','MATCHED_DENSITY']:
                    p=R/'Step36'/'Networks'/f'{ds}_{c}_{v}_Pearson_{s}_Edges.csv.gz';g=read(p,dtype={'Gene_A':str,'Gene_B':str})
                    ii=g.Gene_A.map(pos).to_numpy(int);jj=g.Gene_B.map(pos).to_numpy(int);w=g.Weight.to_numpy(float)
                    check(np.all(ii<jj) and len(set(zip(ii,jj)))==len(g) and np.allclose(w,a[ii,jj],atol=1e-8,rtol=1e-7),'Edge audit failed')
                    z=np.zeros((n,n),dtype=bool);z[ii,jj]=True;z[jj,ii]=True
                    if s=='FIXED_R':check(np.array_equal(z[i,j],a[i,j]>=.5),'Fixed threshold mismatch')
                    else:check(len(g)==9990,'Matched density mismatch')
                    graphs[ds,v,c,s]=z
            d=mats[ds,v,'Tumor']-mats[ds,v,'Normal'];deltas[ds,v]=d[i,j]
            for s in ['FIXED_R','MATCHED_DENSITY']:
                a=graphs[ds,v,'Normal',s];b=graphs[ds,v,'Tumor',s];lost=a&~b;gained=b&~a;shared=a&b
                summaries.append(dict(Dataset=ds,Variant=v,Strategy=s,Normal_Edges=int(a[i,j].sum()),Tumor_Edges=int(b[i,j].sum()),Lost=int(lost[i,j].sum()),Gained=int(gained[i,j].sum()),Shared=int(shared[i,j].sum()),Jaccard=float(shared[i,j].sum()/(a|b)[i,j].sum()),Mean_Delta_R=float(d[i,j].mean()),Mean_Abs_Delta_R=float(np.abs(d[i,j]).mean())))
                for k,g in enumerate(genes):gene_rows.append(dict(Dataset=ds,Variant=v,Strategy=s,Gene_Symbol=g,Normal_Degree=int(a[k].sum()),Tumor_Degree=int(b[k].sum()),Lost=int(lost[k].sum()),Gained=int(gained[k].sum()),Shared=int(shared[k].sum()),Mean_Delta_R=float(d[k].sum()/(n-1)),Mean_Abs_Delta_R=float(np.abs(d[k]).sum()/(n-1)),Robust_Normal_Hub=('Normal',g) in hubset,Robust_Tumor_Hub=('Tumor',g) in hubset))
            print(f'Processed {ds} / {v}',flush=True)
    # Select strongest absolute differences using discovery ONLY, deterministic tie break.
    dd=deltas[DS[0],'Raw'];sel=np.lexsort((np.arange(pairs),-np.abs(dd)))[:TOP];ei=i[sel];ej=j[sel]
    # Validation patient pairing, verify column order against frozen map.
    p=R/'Step32C'/f'Step32C_{DS[1]}_Patient_Map.csv';patient=read(p,dtype=str)
    check(len(patient)==57 and patient.Patient_ID.is_unique and patient.Patient_ID.ne('').all(),'Pair map mismatch');ids=patient.Patient_ID.tolist();x=[]
    for c in COND:
        t=read(R/'Step32C'/f'Step32C_{DS[1]}_{c}_1000.csv',dtype=str)
        check(t.iloc[:,0].tolist()==genes and t.columns[1:].tolist()==ids,'Expression alignment mismatch');v=t.iloc[:,1:].apply(pd.to_numeric,errors='raise').to_numpy(float).T
        check(v.shape==(57,n) and np.isfinite(v).all(),'Invalid expression');x.append(v)
    a,b=map(unit,x);check(a is not None and b is not None,'Constant gene')
    aw,ac=module_values(a,M);bw,bc=module_values(b,M);ev=edge_values(b,ei,ej)-edge_values(a,ei,ej)
    check(np.allclose(ev,deltas[DS[1],'Raw'][sel],atol=1e-8),'Cached edge point estimate mismatch')
    for k,(_,idx) in enumerate(groups):
        p1=matrix_module(mats[DS[1],'Raw','Normal'],idx);p2=matrix_module(mats[DS[1],'Raw','Tumor'],idx)
        check(np.allclose([bw[k]-aw[k],bc[k]-ac[k]],np.subtract(p2,p1),atol=1e-8),'Cached module point estimate mismatch')
    print(f'Paired bootstrap: {B} draws, {len(ids)} matched validation patients',flush=True)
    wb,cb,eb,fail=paired_bootstrap(*x,M,ei,ej,B,SEED);wl,wh=bounds(wb);cl,ch=bounds(cb);el,eh=bounds(eb)
    for k,(key,idx) in enumerate(groups):
        row=dict(zip(KEY,key));row['Module_Size']=len(idx)
        for ds,v in deltas:
            a1=matrix_module(mats[ds,v,'Normal'],idx);b1=matrix_module(mats[ds,v,'Tumor'],idx);prefix=f'{ds}_{v}'
            row.update({f'{prefix}_Normal_Within_R':a1[0],f'{prefix}_Tumor_Within_R':b1[0],f'{prefix}_Delta_Within_R':b1[0]-a1[0],f'{prefix}_Delta_Within_Minus_Between':b1[1]-a1[1]})
        row.update(Validation_Delta_Within_CI_Low=wl[k],Validation_Delta_Within_CI_High=wh[k],Validation_Delta_Contrast_CI_Low=cl[k],Validation_Delta_Contrast_CI_High=ch[k]);
        d0=row[f'{DS[0]}_Raw_Delta_Within_R'];vs=[row[f'{DS[1]}_{v}_Delta_Within_R'] for v in VAR]
        row['Direction_Agrees_All_Validation_Variants']=bool(d0!=0 and all(np.sign(z)==np.sign(d0) for z in vs));row['Validation_Pointwise_CI_Excludes_Zero_Same_Direction']=bool((d0>0 and wl[k]>0) or (d0<0 and wh[k]<0));module_rows.append(row)
    for k,t in enumerate(sel):
        row=dict(Discovery_Rank=k+1,Gene_A=genes[ei[k]],Gene_B=genes[ej[k]],Discovery_Delta_R=dd[t],Validation_Raw_CI_Low=el[k],Validation_Raw_CI_High=eh[k])
        for v in VAR:row[f'Validation_{v}_Delta_R']=deltas[DS[1],v][t]
        row['Direction_Agrees_All_Validation_Variants']=bool(dd[t]!=0 and all(np.sign(row[f'Validation_{v}_Delta_R'])==np.sign(dd[t]) for v in VAR));row['Validation_Pointwise_CI_Excludes_Zero_Same_Direction']=bool((dd[t]>0 and el[k]>0) or (dd[t]<0 and eh[k]<0));edge_rows.append(row)
    cross=[]
    for v in VAR:
        for s in ['FIXED_R','MATCHED_DENSITY']:
            a,b=[graphs[DS[0],'Raw',c,s][i,j] for c in COND];c,d=[graphs[DS[1],v,c,s][i,j] for c in COND]
            lost1=a&~b;lost2=c&~d;gain1=b&~a;gain2=d&~c
            cross.append(dict(Validation_Variant=v,Strategy=s,Shared_Lost=int((lost1&lost2).sum()),Shared_Gained=int((gain1&gain2).sum()),Opposite_Changes=int(((lost1&gain2)|(gain1&lost2)).sum()),Delta_R_Spearman=rho(dd,deltas[DS[1],v]),Delta_R_Sign_Agreement=float((np.sign(dd)==np.sign(deltas[DS[1],v])).mean())))
    sm=pd.DataFrame(summaries);mo=pd.DataFrame(module_rows);ed=pd.DataFrame(edge_rows);cr=pd.DataFrame(cross)
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'Network_Rewiring_Summary':sm,'Gene_Rewiring':pd.DataFrame(gene_rows),'Cross_Cohort_Rewiring':cr,'Fixed_Module_Differential_Coexpression':mo,'Top200_Discovery_Differential_Edges':ed,'Input_SHA256_Manifest':pd.DataFrame([dict(Path=str(p.relative_to(PROJECT)),SHA256=sha(p)) for p in sorted(inputs)])}
    for k,t in tables.items():t.to_csv(OUT/f'Step44_{k}.csv',index=False)
    np.savez_compressed(OUT/'Step44_All_Pair_Delta_R.npz',genes=np.asarray(genes,dtype=str),i=i,j=j,**{f'{ds}_{v}':d for (ds,v),d in deltas.items()})
    result=dict(genes=n,pairs=pairs,focus_modules=len(mo),top_discovery_edges=len(ed),bootstrap_attempted=B,bootstrap_valid=B-fail,bootstrap_seed=SEED,modules_all_variant_direction=int(mo.Direction_Agrees_All_Validation_Variants.sum()),modules_pointwise_ci_direction=int(mo.Validation_Pointwise_CI_Excludes_Zero_Same_Direction.sum()),edges_all_variant_direction=int(ed.Direction_Agrees_All_Validation_Variants.sum()),edges_pointwise_ci_direction=int(ed.Validation_Pointwise_CI_Excludes_Zero_Same_Direction.sum()),limitations=['Raw validation paired patient bootstrap, identical resampled patient indices for normal and tumor; technical variants point estimates only. Assumes independent patient pairs, does not account for clustering by chip/batch.','Frozen discovery memberships and top 200 absolute discovery delta-R pairs; discovery estimates subject to selection bias.','95% percentile bootstrap intervals are pointwise exploratory uncertainty, not multiplicity-controlled significance or formal preservation.','Threshold gains/losses depend on threshold, sample variability and cohort differences; matched density fixes edge count.','No causal interpretation or new community detection.'])
    (OUT/'Step44_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 44 REPORT ===');print(sm[sm.Variant=='Raw'][['Dataset','Strategy','Lost','Gained','Shared','Jaccard','Mean_Abs_Delta_R']].round(4).to_string(index=False));print(cr.round(4).to_string(index=False));print(f'Paired bootstrap valid: {B-fail}/{B} | focus modules: {len(mo)} | top discovery edges: {len(ed)}');print(f'Module direction agreement all variants: {result["modules_all_variant_direction"]}/{len(mo)} | raw pointwise CI same direction: {result["modules_pointwise_ci_direction"]}/{len(mo)}');print(f'Edge direction agreement all variants: {result["edges_all_variant_direction"]}/{len(ed)} | raw pointwise CI same direction: {result["edges_pointwise_ci_direction"]}/{len(ed)}');print('Multiplicity-controlled differential correlation significance: NOT TESTED');print(f'Output: {OUT}\nSTEP 44 COMPLETED - NEXT: FIGURES AND INTERPRETATION')

if __name__=='__main__':main()
