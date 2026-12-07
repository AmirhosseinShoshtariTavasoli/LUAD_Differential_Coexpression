"""Step42: ORA of frozen discovery modules, using Phase3 cached GMTs.
No expression, correlations, modules, or reference libraries are regenerated.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
R = PHASE/'Results'
OUT = R/'Step42'
REF = PROJECT/'phase 3'/'Results'/'Step26A'
LIBS = {'GO_Biological_Process_2025':5343,'Reactome_Pathways_2024':2105,'KEGG_2021_Human':320}
MIN_SET, MAX_SET, MIN_OVERLAP = 5, 500, 3


def require(ok,msg):
    if not ok: raise ValueError(msg)


def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def read(p,**kwargs):
    return pd.read_csv(p,keep_default_na=False,**kwargs)


def bh(p):
    p=np.asarray(p,dtype=float); n=len(p)
    if not n: return p
    require(np.isfinite(p).all() and ((p>=0)&(p<=1)).all(),'Invalid p values')
    order=np.argsort(p,kind='stable'); out=np.empty(n)
    out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out


def gmt(path):
    terms={}
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        if not line or line.lstrip().startswith('#'): continue
        parts=line.split('\t')
        if len(parts)<3: continue
        term=parts[0].strip().strip('"')
        if not term: continue
        gs={x.strip().strip('"').split(',',1)[0].strip().upper() for x in parts[2:]}
        gs-= {'','NA','N/A','NULL','NAN'}
        if gs: terms.setdefault(term,set()).update(gs)
    return terms


def prepare_library(terms,universe):
    covered=set().union(*terms.values()) & universe
    tested={k:v&covered for k,v in terms.items() if MIN_SET<=len(v&covered)<=MAX_SET}
    return covered,tested


def ora(module,background,terms):
    M=len(background); query=module&background; n=len(query)
    if not n or not M: return []
    names=list(terms); sizes=np.array([len(terms[k]) for k in names]); overlaps=[query&terms[k] for k in names]
    counts=np.array([len(g) for g in overlaps]); expected=n*sizes/M
    p=hypergeom.sf(counts-1,M,sizes,n)
    return [dict(Pathway=k,Background_Size=M,Module_Covered_Size=n,Pathway_Size=int(K),Overlap=int(x),Expected_Overlap=float(e),Fold_Enrichment=float(x/e),P_Value=float(pv),Overlap_Genes=';'.join(sorted(g))) for k,K,x,e,pv,g in zip(names,sizes,counts,expected,p,overlaps)]


def main():
    print('STEP 42 - FUNCTIONAL ENRICHMENT OF FROZEN DISCOVERY MODULES',flush=True)
    print('Network-restricted background; no library downloads; all eligible terms tested including zero overlaps.')
    inputs=set()
    def load(p,**kw):
        inputs.add(p); return read(p,**kw)
    p=R/'Step41'/'Step41_Report.json'; inputs.add(p)
    report=json.loads(p.read_text(encoding='utf-8'))
    require(report['gene_universe']==1000 and report['focus_modules']==34 and report['discovery_modules']==70,'Unexpected Step41 report')
    # Verify the exact upstream membership and gene-order inputs recorded by Step41.
    old=load(R/'Step41'/'Step41_Input_SHA256_Manifest.csv',dtype=str)
    for row in old.itertuples(index=False):
        pp=PHASE/row.Path
        require(pp.is_file() and sha(pp)==row.SHA256,f'Step41 input hash mismatch: {pp}')
        inputs.add(pp)
    genes=load(R/'Step36'/'Step36_Gene_Order.csv',dtype=str).Gene_Symbol.tolist()
    require(len(genes)==len(set(genes))==len(set(g.upper() for g in genes))==1000,'Gene universe collision')
    universe={g.upper() for g in genes}; original={g.upper():g for g in genes}
    members=load(R/'Step41'/'Step41_Discovery_Module_Memberships.csv',dtype={'Gene_Symbol':str,'Discovery_Module':str})
    evidence=load(R/'Step41'/'Step41_Integrated_Module_Evidence.csv',dtype={'Discovery_Module':str})
    require(len(evidence)==70,'Unexpected Step41 evidence size')
    require(not members.duplicated(['Method','Condition','Gene_Symbol']).any(),'Duplicate membership within partition')
    require(set(members.Gene_Symbol)<=set(genes),'Unknown module genes')
    keys=['Method','Condition','Discovery_Module']
    require(not evidence.duplicated(keys).any(),'Duplicate evidence module')
    idx=evidence.set_index(keys)
    groups={}
    for key,g in members.groupby(keys,sort=True):
        require(key in idx.index and len(g)==int(idx.loc[key,'Discovery_Size']) and set(g.Module_Size)=={len(g)},f'Membership/evidence disagreement: {key}')
        if len(g)>=30: groups[key]={v.upper() for v in g.Gene_Symbol}
    require(len(groups)==34 and len(members.groupby(keys))==70,'Focus module count mismatch')
    require(set(groups)==set(evidence.loc[evidence.Discovery_Size>=30,keys].itertuples(index=False,name=None)),'Focus keys mismatch')
    # Validate that the exported discovery memberships exactly match original saved partitions.
    lm=load(R/'Step38'/'Step38_Best_Partition_Memberships.csv',dtype={'Gene_Symbol':str})
    wm=load(R/'Step37C'/'Step37C_All_Module_Membership.csv',dtype={'Gene_Symbol':str,'Module':str})
    for (method,cond,module),gs in groups.items():
        if method=='Weighted_Leiden_2pct':
            v=lm[(lm.Network==f'GSE19804_{cond}_Raw_Pearson')&(lm.Strategy=='MATCHED_DENSITY')&(lm.Algorithm=='Leiden')&(lm.Community_ID.astype(str)==module)]
        elif method=='WGCNA_Beta10':
            v=wm[(wm.Dataset=='GSE19804')&(wm.Condition==cond)&(wm.Variant=='Raw')&(wm.Power==10)&(wm.Module==module)]
        else: raise ValueError(f'Unexpected method: {method}')
        require(len(v)==len(gs) and {x.upper() for x in v.Gene_Symbol}==gs,f'Frozen partition mismatch: {method}/{cond}/{module}')
    print('PASS: 34 focus modules verified against original partitions')
    manifest=load(REF/'Step26A_Gene_Set_Manifest.csv',dtype=str)
    require(set(manifest.Library)==set(LIBS) and len(manifest)==3,'Phase3 library manifest mismatch')
    allrows=[]; librows=[]; coverage=[]
    for lib,expected_terms in LIBS.items():
        row=manifest[manifest.Library==lib].iloc[0]
        p=REF/'GeneSet_Libraries'/f'{lib}.gmt'; inputs.add(p)
        require(p.is_file(),f'Missing cached GMT: {p}. Restore Phase3 files; no download attempted.')
        require(sha(p)==row.SHA256.lower(),f'Cached library hash mismatch: {p}')
        terms=gmt(p)
        require(len(terms)==expected_terms==int(row.Original_Terms),f'Library term count mismatch: {lib}')
        background,tested=prepare_library(terms,universe)
        require(len(background)>0 and len(tested)>0,f'Empty eligible library: {lib}')
        librows.append(dict(Library=lib,SHA256=sha(p),Original_Terms=len(terms),Network_Covered_Genes=len(background),Tested_Terms_Per_Module=len(tested),Min_Restricted_Set_Size=MIN_SET,Max_Restricted_Set_Size=MAX_SET))
        for (method,cond,module),gs in groups.items():
            base=dict(Method=method,Condition=cond,Discovery_Module=module,Module_Size=len(gs),Library=lib)
            result=ora(gs,background,tested)
            coverage.append(dict(**base,Module_Covered_Size=len(gs&background),Module_Coverage_Fraction=len(gs&background)/len(gs),Background_Size=len(background),Tested_Terms=len(result)))
            for rr in result:
                rr['Overlap_Genes']=';'.join(original[g] for g in rr['Overlap_Genes'].split(';') if g)
                allrows.append(dict(**base,**rr))
        print(f'{lib}: covered {len(background)}/1000 | eligible terms {len(tested)} | hash PASS',flush=True)
    d=pd.DataFrame(allrows); require(len(d)>0,'No tests')
    d['FDR_Module_Library']=d.groupby(keys+['Library'])['P_Value'].transform(lambda x: bh(x.to_numpy()))
    d['FDR_Global']=bh(d.P_Value)
    d['Significant_Local']=(d.FDR_Module_Library<.05)&(d.Overlap>=MIN_OVERLAP)
    d['Significant_Global']=(d.FDR_Global<.05)&(d.Overlap>=MIN_OVERLAP)
    d=d.sort_values(keys+['Library','FDR_Global','P_Value','Pathway']).reset_index(drop=True)
    c=pd.DataFrame(coverage)
    require(len(c)==102 and len(d)==c.Tested_Terms.sum(),'Test count mismatch')
    summary=c.merge(d.groupby(keys+['Library']).agg(Local_Significant=('Significant_Local','sum'),Global_Significant=('Significant_Global','sum')).reset_index(),on=keys+['Library'],how='left',validate='one_to_one')
    for col in ['Local_Significant','Global_Significant']: summary[col]=summary[col].fillna(0).astype(int)
    mod=summary.groupby(keys).agg(Module_Size=('Module_Size','first'),Total_Tests=('Tested_Terms','sum'),Local_Significant=('Local_Significant','sum'),Global_Significant=('Global_Significant','sum')).reset_index()
    keep=keys+['Any_Global_FDR_Significant','Positive_Validation_Coherence','Jaccard','Validation_Within_Minus_Between']
    mod=mod.merge(evidence[keep],on=keys,validate='one_to_one').rename(columns={'Any_Global_FDR_Significant':'Step41_Significant_Overlap','Jaccard':'Step41_Best_Jaccard'})
    OUT.mkdir(parents=True,exist_ok=True)
    tables={'All_ORA_Tests':d,'Global_Significant_Pathways':d[d.Significant_Global], 'Local_Significant_Pathways':d[d.Significant_Local], 'Top10_Per_Module_Library':d.groupby(keys+['Library'],sort=False).head(10),'Module_Library_Summary':summary,'Module_Integrated_Summary':mod,'Library_Manifest':pd.DataFrame(librows),'Input_SHA256_Manifest':pd.DataFrame([dict(Path=str(p.relative_to(PROJECT)),SHA256=sha(p)) for p in sorted(inputs)])}
    for k,t in tables.items(): t.to_csv(OUT/f'Step42_{k}.csv',index=False)
    result=dict(focus_modules=len(groups),libraries=len(LIBS),module_library_combinations=len(c),tests=len(d),global_significant_tests=int(d.Significant_Global.sum()),local_significant_tests=int(d.Significant_Local.sum()),modules_global_significant=int((mod.Global_Significant>0).sum()),min_restricted_set_size=MIN_SET,max_restricted_set_size=MAX_SET,min_reported_overlap=MIN_OVERLAP,limitations=['Background is the library-covered subset of 1000 variability-selected network genes, not the whole transcriptome.','Restricted pathway size 5–500 is exploratory; all eligible terms including zero overlaps enter BH.','Global BH covers all module/library tests; local BH is secondary. Dependent modules and pathways make results exploratory.','Enrichment is not directional pathway activity, causal evidence, or independent functional replication. Step41 overlap/coherence is separate descriptive evidence.','Terms counted are module–pathway tests, not distinct biological mechanisms.'])
    (OUT/'Step42_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 42 REPORT ===')
    print(f'Focus modules: {len(groups)} | libraries: {len(LIBS)} | combinations: {len(c)} | tests: {len(d):,}')
    print(f'Global FDR<0.05 and overlap>=3: {d.Significant_Global.sum()} | local FDR<0.05 and overlap>=3: {d.Significant_Local.sum()}')
    for (method,cond),g in mod.groupby(['Method','Condition']):
        print(f'{method} / {cond}: modules={len(g)} | global enriched modules={(g.Global_Significant>0).sum()} | global significant module-pathway tests={g.Global_Significant.sum()}')
    print('Pathway direction/activity and independent functional replication: NOT TESTED')
    print(f'Files saved: {len(tables)+1} | Output: {OUT}')
    print('STEP 42 COMPLETED - NEXT: HUB GENE PRIORITIZATION')

if __name__=='__main__': main()
