from pathlib import Path
import zipfile, hashlib, json, csv, io, shutil, argparse
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
parser=argparse.ArgumentParser(description='Build M08 from the original review archives in one directory.'); parser.add_argument('--source-dir',type=Path,default=Path(__file__).resolve().parent); args=parser.parse_args(); ROOT=args.source_dir.resolve(); OUT=ROOT/'M08_Supplementary_Materials'; OUT.mkdir(exist_ok=True)
for d in ['Tables','Figures','Protocols']: (OUT/d).mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
manifest=[]; archives={}
def archive(step):
 if step not in archives:
  p=[x for x in ROOT.glob(f'Step{step}_*zip') if '(' not in x.name]; assert len(p)==1,(step,p)
  z=zipfile.ZipFile(p[0]); n=next(n for n in z.namelist() if n.endswith('Report.json')); r=json.loads(z.read(n)); assert z.testzip() is None
  archives[step]=(p[0],z,r)
 return archives[step]
def export(step,member,dest):
 p,z,r=archive(step); b=z.read(member); h=sha(b); expected=r['output_hashes'][member]; assert h==expected,(step,member)
 target=OUT/dest;target.write_bytes(b)
 rows=len(list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))) if member.endswith('.csv') else ''
 manifest.append([dest,p.name,sha(p.read_bytes()),member,h,rows,'MATCHED_RECORDED_OUTPUT_HASH'])
 return target
# Preserve exact archived CSV bytes, including unavailable fields and original column names.
groups=[
('S1','Global simulation calibration',[('85C4','Fit.csv'),('85C4','Independent_Null.csv'),('85C4','Power.csv')]),
('S2','Secondary edge calibration',[('85B3','Step85B3_Null_Recalibration.csv'),('85B3','Step85B3_Power.csv'),('85B3','Step85B3_Family_Error.csv')]),
('S3','Frozen RNA family and feature mapping',[('86','Frozen_Edge_Family.csv'),('85C4','Frozen_Supported_Features.csv'),('85C4','Excluded_Unsupported_Features.csv'),('85C4','Excluded_Frozen_Edges.csv')]),
('S4','Primary RNA effects and uncertainty',[('88','Step88_All_Edge_Uncertainty.csv'),('88','Step88_Confirmed_Edges.csv')]),
('S5','Historical and primary RNA concordance',[('89','Step89_All_Edges.csv'),('89','Step89_Cohort_Summary.csv'),('89','Step89_Pairwise_Concordance.csv')]),
('S6','Module preservation and connectivity',[('90C2','Step90C2_All_Tests.csv'),('90E','Step90E_Integrated_Module_Results.csv'),('90E','Step90E_Group_Summary.csv'),('90C1B','Frozen_Module_Memberships.csv'),('90C1B','Frozen_Module_Coverage.csv')]),
('S7','Sensitivity and robustness',[('91E','Step91E_Integrated_Edge_Robustness.csv'),('91E','Step91E_Sensitivity_Summary.csv'),('91C','Step91C_Leave_One_Pair.csv')]),
('S8','Penalty and density ablation',[('94A','Step94A_Grid_Summary.csv'),('94A','Step94A_Replicate_Metrics.csv')]),
('S9','Fresh simulation benchmark',[('94C','Step94C_Scenario_Summary.csv'),('94C','Step94C_Replicate_Metrics.csv'),('94C','Step94C_Paired_Contrasts.csv')]),
('S10','Frozen holdout networks and evaluation',[('94B','Step94B_Frozen_Edges.csv'),('94B','Step94B_Frozen_Communities.csv'),('94D4','Step94D4_Edge_Results.csv'),('94D4','Step94D4_Module_Results.csv'),('94D4','Step94D4_Network_Summary.csv'),('94D4','Step94D4_Module_Summary.csv'),('94D4','Step94D4_Method_Contrasts.csv')]),
('S11','Protein mapping, eligibility and directional results',[('95B2','Step95B2_Frozen_Mapping.csv'),('95B2','Step95B2_Edge_QC.csv'),('95C','Step95C_Protein_Edge_Results.csv'),('95C','Step95C_Protein_Summary.csv')]),
('S12','Reference cellular expression and context',[('96A','Step96A_Lung_Clusters.csv'),('96B','Step96B_Gene_Cluster_Profiles.csv'),('96B','Step96B_Gene_Cell_Type_Profiles.csv'),('96B','Step96B_Gene_Summary.csv'),('96C','Step96C_Edge_Context.csv'),('96C','Step96C_Cluster_And_Cell_Type_Counts.csv'),('96C','Step96C_Context_Summary.csv')]),
('S13','Integrated biological evidence',[('97','Step97_Integrated_Edge_Evidence.csv'),('97','Step97_RNA_Confirmed_Evidence.csv'),('97','Step97_Evidence_Summary.csv'),('97','Step97_Separate_Evidence_Families.csv')])]
paths={}; idx=['# Supplementary materials — working submission package','', 'Tables S1 and S2 preserve the numbering already cited in Results. Each lettered component is an exact archived CSV, not a new analysis. Empty values and unavailable categories retain their original semantics. No raw expression matrices or clinical patient tables are included. Review source redistribution terms and any potentially identifying fields before public release.','']
for group,title,entries in groups:
 idx += [f'## Table {group}. {title}','']
 for i,(step,member) in enumerate(entries):
  label=group+chr(97+i); dest=f'Tables/{label}_{member}'; paths[(step,member)]=export(step,member,dest)
  idx.append(f'- {label}: `{dest}` ({manifest[-1][5]} data rows).')
 idx.append('')
for step,member in [('85C4','Frozen_Simulation_Design.json'),('85C4','Frozen_Cutoff.json'),('85B3','Step85B3_Frozen_Design.json'),('86','Step86_Input_Lock.md'),('86','Technical_Coverage_Amendment.md'),('94B','Step94B_Frozen_Protocol.md'),('95A','Step95A_Protein_Protocol.md'),('96A','Step96A_Protocol.md'),('97','Step97_Design.md')]:
 export(step,member,f'Protocols/{step}_{member}')
# Original protocol is separately pinned in Step98.
p,z,r=archive('98'); assert sha((ROOT/'Step83_Statistical_Protocol_v1.md').read_bytes())==r['original_protocol_sha256']; shutil.copyfile(ROOT/'Step83_Statistical_Protocol_v1.md',OUT/'Protocols/Step83_Statistical_Protocol_v1.md'); manifest.append(['Protocols/Step83_Statistical_Protocol_v1.md',p.name,sha(p.read_bytes()),'External pinned original protocol',r['original_protocol_sha256'],'','MATCHED_PINNED_PROTOCOL_HASH'])
def df(step,member):return pd.read_csv(paths[(step,member)])
def save(fig,name):
 for ext in ['png','svg']: fig.savefig(OUT/'Figures'/f'{name}.{ext}',dpi=300,bbox_inches='tight')
 plt.close(fig)
# Supplementary figures: derived only from exported CSV files.
null=df('85C4','Independent_Null.csv'); power=df('85C4','Power.csv')
fig,axs=plt.subplots(1,2,figsize=(11,6),layout='constrained',gridspec_kw={'width_ratios':[1.2,1]})
for ax,d,title in [(axs[0],null,'A  Independent null scenarios'),(axs[1],power,'B  Alternative scenarios')]:
 y=np.arange(len(d)); ax.errorbar(d.Rate,y,xerr=[d.Rate-d.MC_Lower,d.MC_Upper-d.Rate],fmt='o',capsize=3); ax.set_yticks(y,[s.replace('_',' ') for s in d.Scenario]);ax.invert_yaxis(); ax.set_xlabel('Rejection fraction');ax.set_title(title,loc='left',fontsize=11);ax.grid(axis='x',alpha=.2)
axs[0].axvline(.05,linestyle='--',label='Nominal 0.05');axs[0].legend(fontsize=8);axs[0].set_xlim(0,.06);axs[1].set_xlim(0,1.04)
save(fig,'Figure_S1_Global_Calibration')
m=df('90E','Step90E_Integrated_Module_Results.csv'); m=m.sort_values(['Method','Condition','Validation_Delta']); y=np.arange(len(m));fig,ax=plt.subplots(figsize=(8,10),layout='constrained'); ax.errorbar(m.Validation_Delta,y,xerr=[m.Validation_Delta-m.Descriptive_Percentile_2_5,m.Descriptive_Percentile_97_5-m.Validation_Delta],fmt='o',capsize=2,markersize=3);ax.axvline(0,linestyle='--');ax.set_yticks(y,[f'{a} | {b} | {c}' for a,b,c in zip(m.Method,m.Condition,m.Discovery_Module)],fontsize=8);ax.invert_yaxis();ax.set_xlabel('Validation mean signed differential correlation (Δr)');ax.set_title('Module connectivity: descriptive paired bootstrap intervals',fontsize=11);ax.grid(axis='x',alpha=.2);save(fig,'Figure_S2_Module_Connectivity')
s=df('94C','Step94C_Scenario_Summary.csv'); print('Scenarios',s.Scenario.unique(),'Methods',s.Method.unique()); s=s[~s.Scenario.str.contains('NULL',case=False)]; keep=['REPRODUCIBILITY_PENALIZED','FISHER_FIXED_EFFECT_RANK','MEAN_SIGNED_EFFECT']; s=s[s.Method.isin(keep)]; t=s.groupby(['Scenario','Method']).F1_Mean.mean().unstack();assert len(t)==6 and len(t.columns)==3;t=t[keep]; t.columns=['Proposed','Fisher fixed-effect','Mean signed effect'];ax=t.plot.barh(figsize=(9,5));ax.set_xlabel('Mean F1 across directions');ax.set_ylabel('');ax.set_yticklabels([s.replace('_',' ').title() for s in t.index]);ax.legend(loc='lower right',fontsize=8);ax.grid(axis='x',alpha=.2);ax.figure.tight_layout();save(ax.figure,'Figure_S3_Scenario_Benchmark')
idx += ['## Supplementary figures','','**Figure S1.** Global calibration in the reduced 198-edge family. Points show empirical rejection fractions; whiskers show archived Monte Carlo bounds. Dashed line denotes the nominal 0.05 error target in the null panel.','', '**Figure S2.** Validation mean signed module differential correlations for all 34 focus modules with descriptive paired-bootstrap percentile intervals. These are not multiplicity-adjusted tests.','', '**Figure S3.** Scenario-specific mean F1 across directions for the proposed method and two primary comparator rankings. Only the six non-null fresh simulation scenarios are displayed; all ten methods and the null scenario are retained in Table S9.','', '## Protocols and provenance','', 'The Protocols folder includes the original statistical protocol, amendments, calibration configurations, holdout freeze and biological evidence definitions. Source_manifest.csv records the exact source member and verified digest. Figures are derived from the exported tables; use the build script with --source-dir pointing to a directory containing the original review archives and Step83 protocol to regenerate them (Python, pandas, NumPy and Matplotlib required). No end-to-end raw-data rerun was undertaken.','']
(OUT/'Supplement_Index.md').write_text('\n'.join(idx),encoding='utf-8')
with (OUT/'Source_manifest.csv').open('w',newline='',encoding='utf-8') as f:w=csv.writer(f);w.writerow(['Destination','Source_Archive','Archive_SHA256','Source_Member','SHA256','Data_Rows','Verification']);w.writerows(manifest)
if Path(__file__).resolve()!=(OUT/'M08_Build_Supplement.py').resolve(): shutil.copyfile(Path(__file__),OUT/'M08_Build_Supplement.py')
with zipfile.ZipFile(ROOT/'M08_Supplementary_Materials.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(OUT.rglob('*')):
  if p.is_file():z.write(p,p.relative_to(OUT))
print('Verified',len(manifest),'source files;',sum(x[0].startswith('Tables/') for x in manifest),'CSV components;',len(archives),'archives; ZIP', (ROOT/'M08_Supplementary_Materials.zip').stat().st_size)
