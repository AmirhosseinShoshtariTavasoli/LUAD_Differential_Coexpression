"""Step 45: summarize cached Phase 4 results; no new tests or clustering.
Run from phase 4/Scripts. Requires pandas, numpy, matplotlib.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PHASE = Path(__file__).resolve().parents[1]
R = PHASE / 'Results'
OUT = R / 'Step45'
DS = ['GSE19804','GSE32863']
CONDS = ['Normal','Tumor']
METHODS = ['Weighted_Leiden_2pct','WGCNA_Beta10']
KEY = ['Method','Condition','Discovery_Module']
GROUPS = [(m,c) for m in METHODS for c in CONDS]
COLORS = {'Normal':'#21618c','Tumor':'#c36b36'}

def check(x,msg):
    if not x: raise ValueError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def flag(s):
    t=s.astype(str).str.strip().str.lower()
    check(t.isin(['true','false','1','0']).all(),f'Bad boolean: {s.name}')
    return t.isin(['true','1'])

def name(m): return 'Leiden' if m==METHODS[0] else 'WGCNA'

def group_labels(): return [f'{name(m)}\n{c}' for m,c in GROUPS]

def grouped(df,field):
    return np.array([df.loc[(df.Method==m)&(df.Condition==c),field].sum() for m,c in GROUPS])

def bars(ax,values,labels, ylabel):
    x=np.arange(len(values)); b=ax.bar(x,values,color=[COLORS[c] for _,c in GROUPS]); ax.set_xticks(x,labels); ax.set_ylabel(ylabel); ax.bar_label(b,padding=3,fontsize=9); ax.set_ylim(0,max(values)*1.25+0.1)

def panels(): return plt.subplots(1,2,figsize=(11,4.6),layout='constrained')

def figures(d, save):
    # 1. Fixed threshold edge counts and matched density minimum retained r.
    s=d['threshold']; fig,axs=panels()
    for ds in DS:
        for c in CONDS:
            label=f'{ds} {c}'; color=COLORS[c]; ls='-' if ds==DS[0] else '--'
            x=s[(s.Dataset==ds)&(s.Condition==c)&(s.Strategy=='FIXED_R')].sort_values('Parameter')
            axs[0].plot(x.Parameter,x.Positive_Edges,'o',ls=ls,color=color,label=label)
            x=s[(s.Dataset==ds)&(s.Condition==c)&(s.Strategy=='MATCHED_DENSITY')].sort_values('Parameter')
            axs[1].plot(100*x.Parameter,x.Min_Retained_R,'o',ls=ls,color=color)
    axs[0].set(xlabel='Pearson cutoff',ylabel='Retained positive edges',title='A. Fixed correlation'); axs[0].legend(fontsize=8,frameon=False)
    axs[1].set(xlabel='Matched density (%)',ylabel='Minimum retained correlation',title='B. Matched density')
    save(fig,'Figure1_Threshold_Sensitivity','Positive Pearson networks, 1,000 genes. Fixed cutoffs preserve connectivity differences; matched density equalizes edge counts, not correlation strength.')
    # 2. Compare topology within strategy, no pooled comparisons.
    s=d['topology']; fig,axs=panels()
    for ax,st in zip(axs,['FIXED_R','MATCHED_DENSITY']):
        x=np.arange(2)
        for k,c in enumerate(CONDS):
            t=s[(s.Strategy==st)&(s.Condition==c)].set_index('Dataset').loc[DS]; b=ax.bar(x+(k-.5)*.34,t.Mean_Local_Clustering_All_Nodes,.34,label=c,color=COLORS[c]); ax.bar_label(b,fmt='%.3f',padding=3,fontsize=8)
        ax.set_xticks(x,DS);ax.set_ylim(0,0.8);ax.set_ylabel('Mean local clustering (all nodes)');ax.set_title('A. Fixed r = 0.50' if st=='FIXED_R' else 'B. Matched density = 2%');ax.legend(frameon=False)
    save(fig,'Figure2_Network_Topology','Mean unweighted local clustering including isolated and degree-one genes (zero). Topology is descriptive; equal density does not imply equal weights or comparable technical effects.')
    # 3. Seed stability and runtime across graphs, separate binary/weighted labels.
    a=d['algorithms'].groupby(['Weight_Mode','Algorithm'],sort=True)[['Mean_Seed_ARI','Mean_Runtime_Seconds']].mean();order=[('Binary','Historical_ACLA'),('Binary','Louvain'),('Binary','Leiden'),('Weighted','Louvain'),('Weighted','Leiden')];a=a.loc[order];labels=['A-CLA (binary)','Louvain (binary)','Leiden (binary)','Louvain (weighted)','Leiden (weighted)'];fig,axs=panels();y=np.arange(5)
    for ax,field,xlab in [(axs[0],'Mean_Seed_ARI','Mean seed ARI'),(axs[1],'Mean_Runtime_Seconds','Mean runtime (s; log scale)')]:
        b=ax.barh(y,a[field],color=['#8c8c8c']*3+['#21618c']*2);ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel(xlab)
        if field=='Mean_Seed_ARI': ax.set_xlim(0,1.08);ax.bar_label(b,fmt='%.3f',padding=3,fontsize=8)
        else: ax.set_xscale('log');ax.set_xlim(min(a[field])/2,max(a[field])*5);ax.bar_label(b,labels=[f'{v:.3g}' for v in a[field]],padding=3,fontsize=8)
    axs[0].set_title('A. Seed stability');axs[1].set_title('B. Runtime; A-CLA improved 0/40 runs')
    save(fig,'Figure3_Algorithm_Benchmark','Descriptive means across eight graphs. Binary and weighted comparisons are distinct. Historical A-CLA did not improve its own Louvain initializer in any of 40 runs; runtime is implementation/hardware dependent.')
    # 4. Module overlap and fixed-membership coexpression.
    e=d['modules'];fig,axs=panels();x=np.arange(4)
    for ax,field,ylab in [(axs[0],'Jaccard','Best validation module Jaccard'),(axs[1],'Validation_Within_Minus_Between','Validation within-minus-between mean r')]:
        vals=[e.loc[(e.Method==m)&(e.Condition==c),field].to_numpy(float) for m,c in GROUPS]
        ax.boxplot(vals,positions=x,widths=.5,showfliers=False)
        for k,((m,c),v) in enumerate(zip(GROUPS,vals)):
            ax.scatter(k+np.linspace(-.11,.11,len(v)),v,s=18,color=COLORS[c],alpha=.85,zorder=3)
        ax.set_xticks(x,group_labels());ax.set_ylabel(ylab);ax.axhline(0,color='.6',lw=.8)
    axs[0].set_title('A. Best module overlap');axs[1].set_title('B. Fixed discovery module coherence')
    save(fig,'Figure4_Cross_Cohort_Modules','One dot per focus discovery module (>=30 genes); 33/34 have a significant overlap partner and 34/34 positive raw validation coherence. Neither metric establishes formal module preservation.')
    # 5. Enrichment counts and hub memberships, not distinct gene counts.
    m=d['integrated'];fig,axs=panels();bars(axs[0],grouped(m,'Global_Significant'),group_labels(),'Significant module-pathway tests');axs[0].set_title('A. Functional enrichment');bars(axs[1],grouped(m,'Robust_Hubs'),group_labels(),'Robust hub memberships');axs[1].set_title('B. Hub prioritization')
    save(fig,'Figure5_Enrichment_And_Hubs','Global BH FDR < 0.05 and overlap >=3; pathway tests are not distinct mechanisms or activity measurements. Hub counts are memberships, not distinct genes; rank cutoffs are exploratory.')
    # 6. Rewiring and replication evidence.
    fig,axs=panels();s=d['rewiring'];s=s[(s.Variant=='Raw')&(s.Strategy=='FIXED_R')].set_index('Dataset').loc[DS];x=np.arange(2);w=.25
    for k,(field,color) in enumerate([('Lost','#21618c'),('Shared','#999999'),('Gained','#c36b36')]):
        b=axs[0].bar(x+(k-1)*w,s[field],w,label=field,color=color);axs[0].bar_label(b,padding=2,fontsize=8)
    axs[0].set_xticks(x,DS);axs[0].set_ylim(0,max(s.Lost)*1.23);axs[0].set_ylabel('Positive edges');axs[0].set_title('A. Rewiring at fixed r = 0.50');axs[0].legend(frameon=False)
    categories=['Focus modules','Top discovery edges'];x=np.arange(2)
    vals=[]
    for f in ['Direction_Agrees_All_Validation_Variants','Validation_Pointwise_CI_Excludes_Zero_Same_Direction']:
        vals.append([100*flag(d[t][f]).mean() for t in ['module_delta','edge_delta']])
    for k,(v,l) in enumerate(zip(vals,['Direction agrees (all variants)','Raw pointwise CI supports direction'])):
        b=axs[1].bar(x+(k-.5)*.33,v,.33,label=l,color=['#21618c','#c36b36'][k]);axs[1].bar_label(b,fmt='%.1f%%',padding=3,fontsize=8)
    axs[1].set_xticks(x,categories);axs[1].set_ylim(0,105);axs[1].set_ylabel('Percentage of selected items');axs[1].set_title('B. Validation evidence');axs[1].legend(fontsize=8,frameon=False,loc='upper center')
    save(fig,'Figure6_Differential_Rewiring','Edge gains/losses depend on threshold. Top 200 differential edges selected in discovery only. Validation paired bootstrap intervals are pointwise, not multiple-testing-adjusted; technical sensitivity variants share patients.')

def main():
    print('STEP 45 - SCIENTIFIC FIGURES AND CACHED EVIDENCE SYNTHESIS')
    specs={'threshold':(35,'Primary_Network_Settings'), 'topology':(36,'Primary_Topology_Summary'), 'algorithms':(40,'Algorithm_Summary'), 'acla':(40,'ACLA_Initialization_Audit'), 'modules':(41,'Integrated_Module_Evidence'), 'enrichment':(42,'Module_Integrated_Summary'), 'pathways':(42,'Global_Significant_Pathways'), 'hub_summary':(43,'Module_Hub_Summary'), 'hubs':(43,'Unique_Robust_Hubs_By_Condition'), 'rewiring':(44,'Network_Rewiring_Summary'), 'cross_rewiring':(44,'Cross_Cohort_Rewiring'), 'module_delta':(44,'Fixed_Module_Differential_Coexpression'), 'edge_delta':(44,'Top200_Discovery_Differential_Edges')}
    d={};inputs=[]
    for k,(n,s) in specs.items():
        p=R/f'Step{n}'/f'Step{n}_{s}.csv';d[k]=pd.read_csv(p,dtype={'Discovery_Module':str});inputs.append(p)
    # Check all key previously reported inventories, not just filenames.
    d['modules']=d['modules'][flag(d['modules'].Focus_Discovery)].copy(); a=d['acla'];e=d['modules'];h=d['hubs'];p=d['pathways'];s=d['threshold']
    check(len(s)==40 and len(d['topology'])==8 and len(d['algorithms'])==40,'Network/algorithm inventory mismatch')
    check(len(a)==40 and not flag(a.Improved).any() and np.allclose(a.Delta_Q,0,atol=1e-10) and np.allclose(a.ARI,1),'A-CLA initializer evidence mismatch')
    check(len(e)==34 and flag(e.Any_Global_FDR_Significant).sum()==33 and flag(e.Positive_Validation_Coherence).sum()==34,'Module evidence mismatch')
    check(len(p)==337 and len(d['enrichment'])==34 and d['enrichment'].Global_Significant.sum()==337 and (d['enrichment'].Global_Significant>0).sum()==29,'Enrichment mismatch')
    check(len(h)==102 and h.Gene_Symbol.nunique()==91 and (h.Method_Count==2).sum()==48 and flag(h.Replicated_DE_Evidence).sum()==52,'Hub evidence mismatch')
    check(d['hub_summary'].Robust_Hubs.sum()==150,'Hub membership mismatch')
    mo=d['module_delta'];ed=d['edge_delta'];check(len(mo)==34 and len(ed)==200,'Rewiring inventory mismatch')
    for t,expected in [(mo,(27,18)),(ed,(157,77))]:
        check((int(flag(t.Direction_Agrees_All_Validation_Variants).sum()),int(flag(t.Validation_Pointwise_CI_Excludes_Zero_Same_Direction).sum()))==expected,'Rewiring evidence mismatch')
    d['integrated']=d['enrichment'].merge(d['hub_summary'][KEY+['Discovery_Hubs','Robust_Hubs']],on=KEY,validate='one_to_one').merge(mo[KEY+['GSE19804_Raw_Delta_Within_R','GSE32863_Raw_Delta_Within_R','Direction_Agrees_All_Validation_Variants','Validation_Pointwise_CI_Excludes_Zero_Same_Direction']],on=KEY,validate='one_to_one');check(len(d['integrated'])==34,'Integrated module mismatch')
    figdir=OUT/'Figures';tabdir=OUT/'Tables';figdir.mkdir(parents=True,exist_ok=True);tabdir.mkdir(parents=True,exist_ok=True)
    captions={};products=[]
    def save(fig,n,cap):
        for ext in ['png','pdf']:
            f=figdir/f'{n}.{ext}';fig.savefig(f,dpi=300,bbox_inches='tight');products.append(f)
        plt.close(fig);captions[n]=cap;print('Saved:',n)
    figures(d,save)
    for k in ['threshold','topology','algorithms','acla','integrated','pathways','hubs','rewiring','cross_rewiring','edge_delta']:
        f=tabdir/f'Step45_{k}.csv';d[k].to_csv(f,index=False);products.append(f)
    lines=['# Phase 4: scientific synthesis','', '## Main findings','', '- Both cohorts had fewer strong positive coexpression edges in tumor under every tested fixed cutoff (0.40–0.80).','- Weighted Leiden is the primary graph-based method; WGCNA is complementary. Historical A-CLA had zero improvements over its own initializer in 40 runs, not evidence against every A-CLA variant.','- 33/34 focus discovery modules had a significant overlap partner and 34/34 positive raw validation coherence; overlap is partial, not formal preservation.','- 337 significant module–pathway tests across 29/34 modules; 91 distinct robust hub genes (102 condition–gene pairs).','- Of 200 discovery-selected differential edges, 157 agreed in direction in all validation variants; 77 had supportive raw pointwise intervals. Overall delta-r concordance is weak (~0.20).','', '## Limitations','', '- Variability-selected 1,000 common genes; findings are not transcriptome-wide. Discovery technical effects unknown. Validation adjustment variants are sensitivity analyses with shared patients.','- Thresholds, soft power, module size and hub percentiles are exploratory; no formal network edge or module-preservation significance.','- Enrichment is not pathway activity or independent functional replication. Hub genes are not validated biomarkers.','- Bootstrap intervals are pointwise, not multiplicity-controlled. Rewiring is association, not causation.','- Figures require visual review on actual data. Historical A-CLA result applies to the tested source/settings.','', '## Figure captions','']
    for k,v in captions.items():lines.extend([f'### {k}',v,''])
    f=OUT/'Step45_Scientific_Synthesis.md';f.write_text('\n'.join(lines),encoding='utf-8');products.append(f)
    f=OUT/'Step45_Figure_Captions.json';f.write_text(json.dumps(captions,indent=2),encoding='utf-8');products.append(f)
    pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in inputs]).to_csv(OUT/'Step45_Input_SHA256_Manifest.csv',index=False)
    pd.DataFrame([{'Path':str(p.relative_to(PHASE)),'SHA256':sha(p)} for p in products]).to_csv(OUT/'Step45_Output_SHA256_Manifest.csv',index=False)
    report=dict(figures=len(captions),png=6,pdf=6,tables=10,inputs=len(inputs),focus_modules=34,global_enrichment_tests=337,robust_gene_symbols=91,acla_improvements=0,rewiring_edges=200,visual_review='PENDING',new_statistical_tests=False)
    (OUT/'Step45_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 45 REPORT ===');print('Cached evidence checks: PASS | 6 PNG + 6 PDF figures | 10 CSV tables');print('Synthesis, captions and input/output manifests saved');print('Actual-data figure visual review: PENDING | no new statistical tests');print(f'Output: {OUT}\nSTEP 45 COMPLETED - NEXT: FINAL QC AND ARCHIVE')

if __name__=='__main__':main()
