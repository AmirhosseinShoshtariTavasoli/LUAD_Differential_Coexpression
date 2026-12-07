from pathlib import Path
import argparse, zipfile, json, hashlib, csv
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import PercentFormatter, MaxNLocator
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

p=argparse.ArgumentParser(); p.add_argument('--archives',type=Path,required=True); p.add_argument('--out',type=Path,required=True); a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
verified={}
def archive(prefix):
    paths=list(a.archives.glob(prefix+'*.zip')); assert len(paths)==1, (prefix,paths)
    z=zipfile.ZipFile(paths[0]); assert z.testzip() is None
    r=json.loads(z.read(next(n for n in z.namelist() if n.endswith('_Report.json'))))
    for n,h in r['output_hashes'].items(): assert hashlib.sha256(z.read(n)).hexdigest()==h,n
    verified[paths[0].name]={'sha256':hashlib.sha256(paths[0].read_bytes()).hexdigest(),'output_hashes_verified':len(r['output_hashes'])}
    return z,r
def df(z,n): return pd.read_csv(z.open(n))
z98,r98=archive('Step98_Final_'); z88,r88=archive('Step88_'); z89,r89=archive('Step89_'); z90,r90=archive('Step90C2_'); z90d,r90d=archive('Step90D_'); z91b,r91b=archive('Step91B_'); z91c,r91c=archive('Step91C_'); z91d,r91d=archive('Step91D_'); z97,r97=archive('Step97_'); z94,r94=archive('Step94E_')
assert r98['integrated_archive_sha256']==verified['Step97_Integrated_Biological_Evidence_Review_Package.zip']['sha256']
for n in ['Step98_Integrated_Edge_Evidence.csv','Step98_Evidence_Summary.csv']: assert z98.read(n)==z97.read(n.replace('Step98','Step97'))
for x,y in [('Step98_Method_Simulation_Overall.csv','Step94E_Fresh_Simulation_Overall.csv'),('Step98_Method_Holdout_Overall.csv','Step94E_Holdout_Overall.csv')]: assert z98.read(x)==z94.read(y)
edge=df(z88,'Step88_All_Edge_Uncertainty.csv'); co=df(z89,'Step89_Cohort_Summary.csv'); mods=df(z90,'Step90C2_Module_Summary.csv'); conn=df(z90d,'Step90D_Module_Connectivity.csv'); adj=df(z91b,'Step91B_Model_Summary.csv'); alt=df(z91d,'Step91D_Model_Summary.csv'); loo=df(z91c,'Step91C_Leave_One_Pair.csv'); ev=df(z98,'Step98_Integrated_Edge_Evidence.csv'); sim=df(z98,'Step98_Method_Simulation_Overall.csv'); hold=df(z98,'Step98_Method_Holdout_Overall.csv')
assert len(edge)==len(ev)==200 and len(mods)==len(conn)==34 and len(loo)==77 and len(sim)==10 and len(hold)==6
assert sum(edge.Aligned_Delta_R>0)==179 and sum(edge.Secondary_Status=='CONFIRMED')==20 and sum(mods.Both_Reject)==29 and sum(ev.Convergent_Descriptive_Context)==23 and sum(ev.Confirmed_With_Convergent_Context)==3
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9.2,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.facecolor':'white','axes.titleweight':'normal','axes.linewidth':.7})
blue='#23658A'; green='#21806B'; orange='#B75831'; gray='#B7BDC4'; navy='#263E54'; pale='#E7EFF4'; dark='#263746'
def save(fig,n):
    for ext in ['svg','png','tiff']:
        fig.savefig(a.out/f'{n}.{ext}',dpi=600 if ext=='tiff' else 300,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
    plt.close(fig)
def panel(ax,letter,title): ax.set_title(f'{letter}  {title}',loc='left',fontweight='bold',pad=8)
def grid(ax,axis='x'): ax.grid(axis=axis,color='#E5E8EB',lw=.6); ax.set_axisbelow(True)
# Fig1: no expression outcomes used for candidate tuning.
fig,ax=plt.subplots(figsize=(7.1,6.6)); fig.subplots_adjust(left=.015,right=.985,top=.985,bottom=.02); ax.set_xlim(0,100);ax.set_ylim(0,100);ax.axis('off')
def box(x,y,w,h,head,body,fc=pale,ec=blue):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.25,rounding_size=1.5',facecolor=fc,edgecolor=ec,lw=.9));ax.text(x+w/2,y+h*.70,head,ha='center',va='center',fontweight='bold',fontsize=8.5,color=dark);ax.text(x+w/2,y+h*.33,body,ha='center',va='center',fontsize=7.6,color=dark,linespacing=1.3)
def arrow(x,y,x2,y2,style='-',color=navy): ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=9,lw=.9,linestyle=style,color=color,shrinkA=2,shrinkB=2))
box(2,85,46,13,'Discovery: GSE19804','60 matched RNA pairs\n1,000 variability-selected genes');box(52,85,46,13,'Historical: GSE32863','57 matched RNA pairs\nReplication and method development')
box(2,65,46,14,'Frozen discovery targets','200 ranked edges / 153 genes\n34 focus modules (Leiden + WGCNA)');box(52,65,46,14,'Method development','Two historical cohorts + simulations\nFreeze weights, edges and communities', '#F3EFE6','#9A723C')
arrow(25,85,25,79);arrow(75,85,75,79);arrow(48,89,52,75)
box(2,44,46,15,'Primary RNA: GSE40419','77 matched pairs; 198 mapped edges\nCalibrated tests, preservation,\nrobustness and historical comparison', '#E3F1EB',green);box(52,44,46,15,'Frozen method evaluation','Fresh simulation benchmark (700)\nGSE140343: 49 pairs; 998 genes\nFrozen network holdout', '#F3EFE6','#9A723C');arrow(25,65,25,59);arrow(75,65,75,59)
box(2,24,46,13,'Protein: CPTAC-LUAD','101 matched pairs; 68 eligible edges\nDescriptive directional agreement');box(52,24,46,13,'Cell context: HPA v23.0','27 lung clusters / 11 cell-type labels\n197 edges with available endpoints');
arrow(25,44,25,37);ax.text(50,40.5,'Frozen RNA edge identities carried forward',ha='center',fontsize=7.2,color=dark,bbox=dict(facecolor='white',edgecolor='none',pad=1.2));arrow(25,42,75,37,style='--');
box(12,4,76,13,'Descriptive evidence integration','200 original edges; preserve missingness and discordance\n23 convergent edges, including 3 RNA-confirmed edges','#E3F1EB',green);arrow(25,24,35,17);arrow(75,24,65,17);ax.text(76,42,'No holdout tuning',ha='center',fontsize=7.3,color='#8B652F')
save(fig,'Figure_1_Analytical_Workflow')
# Fig2
fig,axs=plt.subplots(2,2,figsize=(7.1,5.0),layout='constrained'); ax=axs[0,0];panel(ax,'A','Global aligned effect'); v=r88['global_aligned_mean']; lo,hi=r88['global_descriptive_percentile_95'];ax.axvline(0,color=gray,lw=1);ax.plot([lo,hi],[0,0],color=blue,lw=2);ax.scatter([v],[0],s=40,color=blue,zorder=3);ax.set_xlim(-.04,.65);ax.set_ylim(-.6,.6);ax.set_yticks([]);ax.set_xlabel('Mean aligned Δr');ax.text(v,.23,f'{v:.4f}\n[{lo:.4f}, {hi:.4f}]',ha='center',fontsize=8.5);ax.text(.01,-.43,'T = 10.6497; cutoff = 2.0256',fontsize=7.7);grid(ax)
ax=axs[0,1];panel(ax,'B','Aligned edge effects (n = 198)'); values=edge.Aligned_Delta_R.dropna(); bins=np.linspace(-1,1.4,25);assert values.min()>=bins.min() and values.max()<=bins.max();ax.hist(values,bins=bins,color=blue,edgecolor='white',linewidth=.5);ax.axvline(0,color=orange,lw=1.2,ls='--');ax.set_xlabel('Discovery-direction-aligned Δr');ax.set_ylabel('Edges');grid(ax,'y')
def countbar(ax,labels,vals,colors,xmax=200):
    y=np.arange(len(labels));ax.barh(y,vals,color=colors,height=.58);ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlim(0,xmax*1.14);ax.set_xlabel('Edges (original family: 200)');grid(ax);[ax.text(v+xmax*.018,i,str(v),va='center',fontsize=8) for i,v in enumerate(vals)]
ax=axs[1,0];panel(ax,'C','Directional agreement');countbar(ax,['Agreement','Opposite','Unavailable'],[179,19,2],[green,orange,gray]);ax=axs[1,1];panel(ax,'D','Secondary calibrated decisions');countbar(ax,['Confirmed','Not confirmed','Unavailable'],[20,178,2],[green,blue,gray]);save(fig,'Figure_2_Primary_RNA_Replication')
# Fig3
fig,axs=plt.subplots(2,2,figsize=(7.1,6.4),layout='constrained');ax=axs[0,0];panel(ax,'A','Competitive preservation'); methods=[('Leiden',mods[mods.Method.str.contains('Leiden',case=False)]),('WGCNA',mods[mods.Method.str.contains('WGCNA',case=False)])];assert [len(x[1]) for x in methods]==[16,18]
for i,(label,d) in enumerate(methods):
    vals=[sum(d.Both_Reject),sum(d.Density_Reject & ~d.Pattern_Reject),sum(d.Pattern_Reject & ~d.Density_Reject),sum(~d.Density_Reject & ~d.Pattern_Reject)]; left=0
    for n,c,l in zip(vals,[green,blue,'#D6A75F',gray],['Both','Density only','Pattern only','Neither']):
        ax.barh(i,n,left=left,color=c,height=.5,label=l if i==0 else None); 
        if n: ax.text(left+n/2,i,str(n),ha='center',va='center',fontsize=8,color='white' if c in [green,blue] else dark,fontweight='bold')
        left+=n
ax.set_yticks([0,1],['Leiden (16)','WGCNA (18)']);ax.invert_yaxis();ax.set_xlim(0,19);ax.set_xlabel('Focus modules');ax.legend(loc='lower center',bbox_to_anchor=(.5,-.52),ncol=2,frameon=False,fontsize=7.5);grid(ax)
ax=axs[0,1];panel(ax,'B','Module connectivity changes'); cat=conn.Descriptive_Interval_Position.value_counts(); labs=['Entirely positive','Entirely negative','Includes zero']; vals=[cat['POSITIVE'],cat['NEGATIVE'],cat['INCLUDES_ZERO']];ax.barh(range(3),vals,color=[green,orange,gray],height=.55);ax.set_yticks(range(3),labs);ax.invert_yaxis();ax.set_xlim(0,18);ax.set_xlabel('Modules (n = 34)');grid(ax);[ax.text(v+.3,i,str(v),va='center') for i,v in enumerate(vals)];ax.text(.98,-.25,'24/34 retain discovery direction',ha='right',transform=ax.transAxes,fontsize=7.6)
ax=axs[1,0];panel(ax,'C','Global sensitivity estimates'); labs=['Unadjusted (77)','Age + sex (77)','Complete case (74)','Age + sex (74)','+ smoking (74)','Stage I (50)','Winsorized (77)','Median / Spearman','Mean / Pearson','Mean / Spearman']; vals=list(adj.Aligned_Mean.iloc[:5])+[adj.loc[adj.Model=='STAGE_I_UNADJUSTED','Aligned_Mean'].iloc[0],r91c['winsor_aligned_mean']]+list(alt.Aligned_Mean.iloc[1:]); ax.scatter(vals,range(len(vals)),c=[navy]*6+[green]*4,s=22,zorder=3);ax.axvline(v,color=gray,ls='--',lw=1);ax.set_yticks(range(len(vals)),labs,fontsize=7.2);ax.invert_yaxis();ax.set_xlim(.405,.463);ax.set_xlabel('Mean aligned Δr');grid(ax)
ax=axs[1,1];panel(ax,'D','Paired leave-one-out influence');ax.scatter(loo.Omitted_Pair_Index,loo.Aligned_Mean,s=11,color=blue);ax.axhline(v,color=gray,ls='--',lw=1,label='All 77 pairs');ax.set_xlabel('Omitted patient-pair index');ax.set_ylabel('Mean aligned Δr');ax.set_ylim(.417,.464);grid(ax,'y');ax.legend(frameon=False,fontsize=7.5,loc='upper left');save(fig,'Figure_3_Module_Preservation_Robustness')
# Fig4
names={'DISCOVERY_ONLY':'Discovery only','REPLICATION_ONLY':'Replication only','REPRODUCIBILITY_PENALIZED':'Proposed weighting','FISHER_FIXED_EFFECT_RANK':'Fisher fixed effect','FISHER_MIN_CONCORDANT_RANK':'Fisher min. concordant','FIXED_EFFECT_STANDARDIZED':'Fixed-effect standardized','INVERSE_VARIANCE_MEAN':'Inverse-variance mean','MEAN_SIGNED_EFFECT':'Mean signed effect','MIN_CONCORDANT_STANDARDIZED':'Min. concordant standardized','WEAKEST_CONCORDANT':'Weakest concordant'}
fig,axs=plt.subplots(1,2,figsize=(7.1,4.0),layout='constrained',gridspec_kw={'width_ratios':[1.18,1]});
for ax,d,col,scale,letter,title,xlabel,xmax in [(axs[0],sim,'F1',1,'A','Fresh simulation','Mean F1 (600 non-null replicates)',.116),(axs[1],hold,'Agreement_All',100,'B','Frozen RNA holdout','Agreement (%) of 9,990 edges',105)]:
    d=d.sort_values(col,ascending=False); vals=d[col]*scale; yy=np.arange(len(d)); cols=[green if m=='REPRODUCIBILITY_PENALIZED' else blue if m=='FISHER_FIXED_EFFECT_RANK' else gray for m in d.Method]; ax.barh(yy,vals,color=cols,height=.6);ax.set_yticks(yy,[names[m] for m in d.Method],fontsize=7.2);ax.invert_yaxis();ax.set_xlim(0,xmax);ax.set_xlabel(xlabel,fontsize=7.6);panel(ax,letter,title);grid(ax);[ax.text(val+xmax*.018,i,f'{val:.4f}' if scale==1 else f'{val:.2f}%',va='center',fontsize=7.3) for i,val in enumerate(vals)]
save(fig,'Figure_4_Method_Benchmark')
# Fig5 explicit counts and distinct semantics
fig,axs=plt.subplots(2,1,figsize=(7.1,4.5),layout='constrained',gridspec_kw={'height_ratios':[1.6,1]});ax=axs[0];panel(ax,'A','Evidence and availability in the original family (n = 200)');
rows=[('RNA direction', [179,19,2]),('Protein direction',[51,17,132]),('Reference cell context',[178,19,3])];
for i,(lab,vs) in enumerate(rows):
    left=0
    for j,(n,c) in enumerate(zip(vs,[green,orange,gray])):
        ax.barh(i,n,left=left,height=.52,color=c)
        if n>=12: ax.text(left+n/2,i,str(n),va='center',ha='center',color='white' if j<2 else dark,fontweight='bold',fontsize=8.5)
        left+=n
    if vs[-1]<12: ax.text(202,i,f'{vs[-1]} unavailable',ha='left',va='center',fontsize=7.5)
ax.set_yticks(range(3),[x[0] for x in rows]);ax.invert_yaxis();ax.set_xlim(0,237);ax.set_xticks([0,50,100,150,200]);ax.set_xlabel('Original frozen edges');grid(ax);from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=green,label='Agreement / shared cluster'),Patch(color=orange,label='Opposite / no shared cluster'),Patch(color=gray,label='Unavailable')],loc='upper center',bbox_to_anchor=(.5,-.30),ncol=3,fontsize=7.4,frameon=False)
ax=axs[1];panel(ax,'B','Descriptive convergence (post-analysis intersection)'); values=[143,149,51,178,23,3];labs=['All RNA cohorts','RNA sensitivity robustness','Protein agreement','Shared reference cluster','All four criteria','+ RNA confirmation'];ax.barh(range(6),values,color=[blue]*4+[green,navy],height=.55);ax.set_yticks(range(6),labs,fontsize=7.6);ax.invert_yaxis();ax.set_xlim(0,214);ax.set_xlabel('Edges (original family: 200)');grid(ax);[ax.text(v+3,i,str(v),va='center',fontsize=7.8) for i,v in enumerate(values)];save(fig,'Figure_5_Integrated_Evidence')
# Tables and figure captions in editable Word and CSV.
cohort=[['GSE19804','Microarray','60','Discovery; frozen targets'],['GSE32863','Microarray','57','Historical replication and method development'],['GSE40419','RNA-seq','77','Primary calibrated RNA validation'],['GSE140343','RNA-seq','49','Frozen algorithm holdout'],['CPTAC-LUAD','TMT proteomics','101','Descriptive protein evaluation'],['HPA v23.0','Single-cell reference RNA','—','27 clusters; 11 cell-type labels']]
t1=[['Dataset','Technology','Matched pairs','Analytical role']]+cohort
cl=['GSE19804: discovery','GSE32863: unadjusted','GSE32863: batch-adjusted','GSE32863: batch + beadchip','GSE40419: primary validation'];t2=[['Cohort / configuration','Agree','Opposite','Agreement (%)','Mean aligned Δr']]+[[n,str(int(r.Direction_Agrees)),str(int(r.Direction_Opposes)),f'{r.Agreement_Fraction*100:.2f}',f'{r.Aligned_Mean:.4f}'] for n,r in zip(cl,co.itertuples())]
t3=[['Gene pair','Rank','RNA aligned Δr','Protein aligned Δr','Protein pairs','Shared clusters']]+[[f'{r.Gene_A}–{r.Gene_B}',str(r.Discovery_Rank),f'{r.GSE40419_Aligned_Delta_R:.4f}',f'{r.Protein_Aligned_Delta_R:.4f}',str(int(r.Protein_Complete_Pairs)),str(int(r.Shared_Cluster_Count))] for r in ev[ev.Confirmed_With_Convergent_Context==1].itertuples()]
for i,t in enumerate([t1,t2,t3],1):
    with (a.out/f'Table_{i}.csv').open('w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(t)
captions=[('Figure 1. Analytical workflow and cohort assignments.','GSE19804 establishes the frozen discovery edge family and module targets; both historical RNA cohorts support method development. GSE40419 is used for primary calibrated RNA validation; GSE140343 is a separately held-out study for frozen network evaluation. Protein data and reference lung cell profiles provide descriptive orthogonal context. The convergence rule was defined after the individual analyses; no primary-validation or holdout outcomes were used for method tuning.'),('Figure 2. Independent transcriptomic replication in GSE40419.','(A) Mean discovery-direction-aligned differential correlation with descriptive paired-bootstrap 95% percentile interval (19,987 valid draws of 20,000; 77 matched pairs). (B) Distribution of aligned differential correlations for 198 evaluable edges. (C) Agreement, opposite direction, and unavailable edges in the original 200-edge family. (D) Secondary decisions under the frozen simulation-calibrated procedure. Intervals are descriptive, not simultaneous confidence intervals; failure to meet the secondary cutoff does not establish absence of effect.'),('Figure 3. Module preservation and sensitivity of differential correlations.','(A) Competitive signed-density and correlation-pattern preservation outcomes, with Holm adjustment across 68 tests. (B) Classification of descriptive paired-bootstrap intervals for within-module mean signed differential correlation; 24/34 modules retain discovery direction. (C) Global aligned effects under clinical adjustment, winsorization and alternative transcript aggregation/correlation definitions; parenthetical numbers are paired patients. Stage II–IV global mean is withheld because seven edges are undefined. (D) Global aligned effects across all 77 paired leave-one-patient-out analyses; dashed line denotes the full-cohort estimate. Sensitivity results are descriptive.'),('Figure 4. Comparative methodological performance.','(A) Mean F1 across six non-null scenarios (600 fresh simulation replicates; 100 per scenario), averaged across directions. (B) Directional agreement in GSE140343 using all 9,990 originally selected edge records per method across the two directional networks. The proposed method is highlighted in green and Fisher fixed-effect ranking in blue. The panels represent distinct evaluation objectives; neither demonstrates superiority of the proposed approach.'),('Figure 5. Integrated biological evidence and coverage.','(A) Original 200-edge family: RNA and protein rows show directional agreement, opposition and unavailable measurements; the cellular row instead shows shared detected reference clusters, no shared cluster, and unavailable endpoints. In the cellular row, 19 available edges lack a shared detected cluster (8 shared cell-type label only, 4 disjoint detected labels, 7 undetected endpoint). (B) Descriptive intersection of four criteria: historical and primary RNA agreement, RNA robustness, protein agreement and shared reference cluster. Twenty-three edges meet all four criteria; three additionally meet the RNA secondary confirmation criterion. Counts are not independent statistical tests or evidence of causality.')]
doc=Document();sec=doc.sections[0];sec.top_margin=Inches(.7);sec.bottom_margin=Inches(.7);sec.left_margin=Inches(.75);sec.right_margin=Inches(.75); style=doc.styles['Normal'];style.font.name='Arial';style.font.size=Pt(10);style.paragraph_format.space_after=Pt(5)
for s in ['Title','Heading 1','Heading 2']:doc.styles[s].font.name='Arial';doc.styles[s].font.color.rgb=RGBColor.from_string('263E54')
doc.add_heading('Main manuscript tables',0)
notes=['Matched pairs denote the cohort-level inventory, not edge-specific complete cases. The HPA is an annotated reference, not a paired disease cohort. Separate studies do not establish absolute donor independence.','All rows use the same 198 edges. Discovery agreement is 100% by construction. Historical configurations reuse patients. Δr = tumor minus adjacent-normal Pearson correlation, aligned to the discovery direction.','The three edges are a post-analysis descriptive intersection. Protein results are not significance tests. Shared reference cluster detection uses nTPM ≥ 1 and does not establish within-cell coexpression.']
titles=['Table 1. Cohort characteristics and analytical roles.','Table 2. Cross-cohort directional reproducibility of the 198 common discovery edges.','Table 3. RNA-confirmed edges with convergent descriptive evidence.']
for i,(title,rows,note) in enumerate(zip(titles,[t1,t2,t3],notes)):
    doc.add_heading(title,level=2); t=doc.add_table(rows=0,cols=len(rows[0]));t.style='Table Grid';t.autofit=True
    for j,row in enumerate(rows):
        cells=t.add_row().cells
        for k,val in enumerate(row):
            cells[k].text=val
            for para in cells[k].paragraphs:
                para.paragraph_format.space_after=Pt(3);para.paragraph_format.space_before=Pt(3)
                for run in para.runs:run.font.size=Pt(9);run.bold=j==0
            if j==0:
                sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E7EFF4');cells[k]._tc.get_or_add_tcPr().append(sh)
    doc.add_paragraph(note).runs[0].italic=True
doc.add_page_break();doc.add_heading('Figure captions',0)
for title,body in captions:
    para=doc.add_paragraph();para.add_run(title+' ').bold=True;para.add_run(body)
doc.save(a.out/'M06_Main_Tables_and_Figure_Captions.docx')
(a.out/'M06_Figure_Captions.md').write_text('\n\n'.join('**'+x+'** '+y for x,y in captions)+'\n',encoding='utf-8')
(a.out/'M06_Source_Manifest.json').write_text(json.dumps(verified,indent=2),encoding='utf-8')
print('PASS: archive hashes, source table identity, dimensions and core count checks; 5 figures, 3 tables, captions')
