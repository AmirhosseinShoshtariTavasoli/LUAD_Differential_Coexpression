"""Final archive-level LUAD project audit and manuscript preparation; no new inference."""
import argparse, csv, datetime, hashlib, io, json, math, sys, zipfile
from pathlib import Path, PurePosixPath
from collections import Counter

PHASE = Path(__file__).resolve().parent.parent
ROOT = PHASE.parent
INVENTORY_SHA = '7d7f06ab32172684e1ca12eabd696af20e2c7e7af24199b265bae9e5abb5f1c2'
PROTOCOL_SHA = '68f7ec77864637598d703a308061baddce01578da655877267acd0ea05d53e42'
INTEGRATED_SHA = 'a59d24390ea064d17c3b103251e24dfcdb00dfd9f73489506ac0363106e73faa'
UNCERTAINTY_SHA = 'd1a83ef7f253f1a749f06344eede0d08ef580207cab37e3133e0e5cc60593f00'
INTEGRATED = 'Step97_Integrated_Biological_Evidence_Review_Package.zip'
INVENTORY = 'Step82_Inventory_Package.zip'

LIMITS = [
 'Archive-level verification of cached outputs and arithmetic; no full source-to-result rerun, independent refitting, or raw-data reanalysis in Step98.',
 'Primary RNA global and secondary decisions use a fixed simulation-calibrated procedure with bounded tested scenarios, not universal type-I/FWER guarantees. Bootstrap percentile intervals are descriptive. No experiment-wide joint error-control claim.',
 'Historical RNA cohorts were used for discovery or development. GSE40419 is a separate primary validation study; GSE140343 is a frozen algorithm holdout, not a second confirmatory test of the 200-edge family. Donor-level independence is not established by accession differences.',
 'RNA platforms, transcript aggregation, tissue mixture, batch, selection bias and residual composition/purity confounding remain. Sensitivity analyses are descriptive.',
 'Competitive module preservation tests are conditional on gene-label exchangeability, not the full NetRep procedure. Module connectivity change is descriptive.',
 'The candidate does not consistently outperform Fisher. Fixed-density ranking selects edges in null simulations; no calibrated edge-selection FDR or new community optimizer claim. DGCA verifies ranking implementation; full MetaDCN comparison unavailable.',
 'Protein coverage is selective (68/200), complete-case subsets differ between edges, and only four of 20 RNA-confirmed edges are measurable. No protein-level significance tests.',
 'HPA v23.0 cluster-level reference expression is not within-cell coexpression, direct interaction, disease-specific single-cell validation, or control for tumor composition.',
 'The 23 convergent and three confirmed-convergent edges arise from post-analysis descriptive intersection, not a new significance tier or biological causal proof.',
 'Legacy DE, survival, tissue classification, prognostic modeling and drug annotation are separate evidence families. Historical-symbol replications remain provisional, prior clinical outcome inspection limits blinding, incremental C-index intervals include zero, and no drug efficacy or safety has been verified.',
 'Historical figure visual review and full model/raw-data reruns are still pending. Manuscript drafting, author review, figure review, reference verification, licensing and journal submission requirements remain outside automated QC.'
]

def check(x,msg):
 if not x: raise ValueError(msg)

def sha(b): return hashlib.sha256(b).hexdigest()
def digest(p):
 with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def rows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def safe(s):
 q=PurePosixPath(s); return bool(s) and not q.is_absolute() and '..' not in q.parts and ':' not in s and '\\' not in s

def write(path, data):
 check(bool(data),'Empty CSV '+path.name)
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

def archive(p,h,report):
 check(digest(p)==h,'Pinned archive hash mismatch: '+p.name)
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read(report)); n=z.namelist(); check(len(n)==len(set(n)) and all(safe(x) for x in n),'Unsafe archive inventory')
  check(set(n)==set(r['output_hashes'])|{report},'Archive inventory mismatch: '+p.name)
  b={k:z.read(k) for k in r['output_hashes']};check(all(sha(b[k])==v for k,v in r['output_hashes'].items()),'Output hash mismatch: '+p.name)
 return b,r

def resolve_inventory(root, explicit=None, flat=False):
 if explicit: p=Path(explicit);check(p.is_file(),'Inventory file missing');return p
 if flat:return root/INVENTORY
 hits=list((root/'phase 10').rglob(INVENTORY)); good=[p for p in hits if digest(p)==INVENTORY_SHA]
 check(bool(good),'Missing exact Step82 inventory ZIP; copy the original into phase 10/Results/Step82 or pass --inventory-zip')
 return sorted(good)[0]

def old_audit(root, inv, flat=False):
 b,r=archive(inv,INVENTORY_SHA,'Step82_Report.json'); check(r['status']=='INVENTORY_ONLY','Unexpected legacy inventory status')
 i=rows(b['Step82_Report_Inventory.csv']); a=rows(b['Step82_Archive_Inventory.csv']); c=json.loads(b['Step82_Cached_Report_Contents.json']);cached={x['path']:x for x in c}
 check(len(i)==len(cached)==75 and len(a)==10 and len({x['Path'] for x in a})==10 and not rows(b['Step82_Read_Errors.csv']),'Legacy inventory counts')
 check(all(safe(x['Path']) for x in i+a),'Unsafe inventory path')
 check(all(x['SHA256']==cached[x['Path']]['sha256'] for x in i),'Inventory and cached record disagreement')
 def get(n):
  rr=[x['report'] for x in c if PurePosixPath(x['path']).name==n];check(len(rr)==1,'Ambiguous cached report '+n);return rr[0]
 p2,p3,p4,p5,p6,p7,p8=[get(n) for n in ('Step25_Report_Summary.json','Step31_Final_Report.json','Step46_Report.json','Step56_Report.json','Step64_Report.json','Step72_Report.json','Step80_Report.json')]
 p77=get('Step77B2B_Report.json')
 pins={
 'Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip':p2['phase1_external_dependency']['sha256'],
 'Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip':p4['archive_sha256'],
 'Phase5_TCGA_LUAD_GSE31210_Reproducibility_Archive.zip':p5['archive_sha256'],
 'Phase6_GSE19804_GSE32863_Reproducibility_Archive.zip':p6['archive_sha256'],
 'Phase7_TCGA_LUAD_GSE31210_Reproducibility_Archive.zip':p7['archive_sha256'],
 'Step77B1_Evidence_Package.zip':p77['prior_archive_sha256'],
 'Step77B2A_Evidence_Package.zip':p77['source_archive_sha256'],
 'Step80_Bounded_Research_Archive.zip':p8['output_hashes']['Step80_Bounded_Research_Archive.zip']}
 audit=[]
 for x in i:
  p=root/x['Path']; actual=digest(p) if p.is_file() else '';status='MATCHED_PRIOR_HASH' if actual==x['SHA256'] else 'MISSING_LOCAL_FILE' if not actual else 'HASH_MISMATCH'
  if flat and not actual:status='NOT_AVAILABLE_IN_UPLOAD_TEST'
  audit.append(dict(Kind='REPORT',Path=x['Path'],Expected_SHA256=x['SHA256'],Observed_SHA256=actual,Expected_Bytes=x['Bytes'],Observed_Bytes=p.stat().st_size if actual else '',CRC_Status='NOT_APPLICABLE',Status=status))
 for x in a:
  p=root/x['Path']; expected=pins.get(p.name,''); actual=''; size='';crc='NOT_CHECKED';status='MISSING_LOCAL_FILE'
  if flat and not p.is_file():status='NOT_AVAILABLE_IN_UPLOAD_TEST'
  if p.is_file():
   size=p.stat().st_size;actual=digest(p)
   if size!=int(x['Bytes']) or expected and actual!=expected:status='SIZE_OR_HASH_MISMATCH'
   else:
    try:
     with zipfile.ZipFile(p) as z:crc='PASS' if z.testzip() is None else 'FAIL'
    except (OSError,ValueError,RuntimeError,zipfile.BadZipFile,NotImplementedError):crc='FAIL'
    status='CRC_FAIL' if crc!='PASS' else 'MATCHED_PRIOR_HASH' if expected else 'CURRENT_HASH_AND_CRC_ONLY'
  audit.append(dict(Kind='ARCHIVE',Path=x['Path'],Expected_SHA256=expected,Observed_SHA256=actual,Expected_Bytes=x['Bytes'],Observed_Bytes=size,CRC_Status=crc,Status=status))
 return audit,(p2,p3,p4,p5,p6,p7,p8),len(b)

def method_audit(root, flat, expected):
 import Step94E_Final_Methodological_Assessment as M
 base=root if flat else root/'phase 13'/'Results'/'Step94'; scripts=root if flat else root/'phase 13'/'Scripts'
 d,r=M.load(base,scripts);sim,sc=M.audit_sim(d,r['Step94C']);hold,hc,unique=M.audit_holdout(d,r['Step94D4'])
 b,rr=archive(base/'Step94E_Final_Methodological_Review_Package.zip',expected,'Step94E_Report.json')
 check(rr['script_sha256']==digest(Path(M.__file__)) and rr['source_archive_hashes']==M.LOCKS and not rr['superiority_established'],'Method audit lineage')
 for n,actual in [('Step94E_Fresh_Simulation_Overall.csv',sim),('Step94E_Simulation_Contrasts.csv',sc),('Step94E_Holdout_Overall.csv',hold),('Step94E_Holdout_Contrasts.csv',hc)]:
  old=rows(b[n]);check(len(old)==len(actual),'Method summary length '+n)
  for x,y in zip(actual,old):M.compare(x,y,n)
 check(unique==rr['unique_testable_gene_pairs'],'Method unique pairs')
 return sim,hold,len(M.LOCKS),sum(len(x['output_hashes']) for x in r.values())

def integrated_audit(root, flat):
 import Step97_Integrate_Biological_Evidence as S
 base=root if flat else root/'phase 14'/'Results'/'Step96'; ibase=root if flat else root/'phase 14'/'Results'/'Step97'
 b,r=archive(ibase/INTEGRATED,INTEGRATED_SHA,'Step97_Report.json'); check(r['script_sha256']==digest(Path(S.__file__)),'Step97 script hash')
 check(r['status']=='COMPLETE_INTEGRATED_BIOLOGICAL_EVIDENCE_REVIEW_REQUIRED' and not any(r[k] for k in ('new_expression_accessed','new_correlations_computed','p_values_computed','algorithm_changed','superiority_established')),'Step97 gate')
 raw,reports,context=S.review(base,root,flat=flat);data=S.integrate(raw,reports,context);s=S.summarize(data);cl=S.claim_rows(reports)
 for n,v in [('Step97_Integrated_Edge_Evidence.csv',data),('Step97_Evidence_Summary.csv',s),('Step97_Separate_Evidence_Families.csv',cl),('Step97_RNA_Confirmed_Evidence.csv',[x for x in data if x['RNA_Confirmed']=='1'])]:check(S.C.strings(v)==rows(b[n]),'Step97 reconstruction '+n)
 check(r['summary']==s and r['convergent_edges']==sum(x['Convergent_Descriptive_Context'] for x in data) and r['confirmed_convergent_edges']==sum(x['Confirmed_With_Convergent_Context'] for x in data),'Step97 summary')
 check(r['source_archive_hashes']=={**{k:v[1] for k,v in S.A.LOCKS.items()},**{k:v[1] for k,v in S.EXTRA.items()},'Step95C_Protein_Evaluation_Review_Package.zip':S.C.B.A.DIGEST,S.NAME:S.DIGEST},'Step97 source ledger')
 return data,s,reports,r,len(b)

def claims(s,reports,u,sim,hold,legacy):
 a=reports['Step87_Report.json'];m=reports['Step90E_Report.json'];r=reports['Step91E_Report.json'];me=reports['Step94E_Report.json'];p=s[0];p2,p3,p4,p5,p6,p7,p8=legacy
 f={x['Method']:x for x in sim};h={x['Method']:x for x in hold};cand='REPRODUCIBILITY_PENALIZED';fish='FISHER_FIXED_EFFECT_RANK'
 check(a['global_decision']==u['global_decision']=='REJECT_H0' and a['global_aligned_mean']==u['global_aligned_mean'] and a['secondary_confirmed']==u['secondary_confirmed']==p['RNA_Confirmed'],'Primary/secondary uncertainty mismatch')
 check(u['step87_archive_sha256']=='071e45b8c2ffd6ba7edd771456d155730e41059f1cc918c00af523ca1ab88bfa','Uncertainty lineage')
 ledger=[]
 def add(section,metric,result,denom,source,evidence,limit):ledger.append(dict(Section=section,Metric=metric,Result=str(result),Denominator=denom,Source=source,Evidence_Class=evidence,Interpretation_Limit=limit))
 add('Primary RNA','Global signed mean differential Pearson r',a['global_aligned_mean'],'198 mapped edges; 77 matched pairs','Step87, Step88','FROZEN_CALIBRATED_GLOBAL','T=%.6f; cutoff=%.6f; reject under tested simulation envelope only'%(a['global_T'],a['global_cutoff']))
 add('Primary RNA','Descriptive paired bootstrap percentile interval',str(u['global_descriptive_percentile_95']),'%d valid draws of %d'%(u['global_bootstrap_valid'],u['bootstrap_replicates']),'Step88','DESCRIPTIVE_UNCERTAINTY','No verified 95% population coverage or simultaneous inference')
 add('Primary RNA','Secondary calibrated directional confirmations',a['secondary_confirmed'],'200 frozen; 198 testable; 178 not confirmed; 2 unavailable','Step87, Step88','FROZEN_CALIBRATED_SECONDARY','No exact p-values; fixed envelope; low simulated power')
 add('RNA replication','Primary directional agreement',p['RNA_Agreement'],'198 testable of 200','Step97','DESCRIPTIVE','Not an independent-edge binomial test')
 add('RNA replication','Historical all-variant and primary agreement',p['Historical_And_Primary_Agreement'],'200 frozen edges','Step89, Step97','DESCRIPTIVE','Historical variants share patients; not independent replications')
 add('RNA robustness','All sensitivity directions including stage subsets',r['intersection_counts']['Positive_All_Including_Stage_Subsets'],'198 testable of 200','Step91E','DESCRIPTIVE','Undefined edges fail intersection; residual confounding remains')
 add('Modules','Density and pattern both reject',m['both_reject'],'34 focus modules; Holm across 68 tests','Step90E','COMPETITIVE_PRESERVATION','Conditional gene-label exchangeability; not full NetRep')
 add('Methods','Candidate and Fisher fresh simulation F1','%.6f vs %.6f'%(f[cand]['F1'],f[fish]['F1']),'600 non-null replicate datasets; two signs each','Step94E','BENCHMARK','700 total with null; candidate minus Fisher %.6f'%me['primary_simulation_f1_difference'])
 add('Methods','Candidate and Fisher holdout direction agreement','%.4f%% vs %.4f%%'%(100*h[cand]['Agreement_All'],100*h[fish]['Agreement_All']),'9,990 frozen records per method; 49 pairs','Step94E','DESCRIPTIVE_HOLDOUT','No superiority established; no post-holdout tuning')
 add('Protein','Direction agreement',p['Protein_Agreement'],'68 testable of 200; 132 unavailable','Step95C, Step97','DESCRIPTIVE_ORTHOGONAL','75% eligible; 25.5% full family; not protein significance')
 add('Protein','RNA-confirmed subgroup direction agreement',s[1]['Protein_Agreement'],'4 testable of 20','Step95C, Step97','DESCRIPTIVE_ORTHOGONAL','4/4 eligible; 16 unmeasured')
 add('Cells','Both endpoints detected in shared reference cluster',p['Shared_Cluster'],'197 available of 200','Step96C, Step97','REFERENCE_CONTEXT','nTPM >=1; not within-cell or disease-specific evidence')
 add('Integration','Descriptive convergence',p['Convergent'],'200 frozen edges','Step97','POST_ANALYSIS_INTERSECTION','Not a new statistical tier')
 add('Integration','RNA-confirmed descriptive convergence',p['Confirmed_Convergent'],'20 confirmed of 200','Step97','POST_ANALYSIS_INTERSECTION','No causal proof')
 add('Legacy DE','Exact and historical provisional replications','%d exact; %d historical provisional'%(p2['exact_rep'],p2['historical_rep']),'778 discovery DEGs','Step25 cached via Step82','LEGACY_CACHED','Historical identity remains provisional')
 add('Legacy pathways','Same-direction exact-name significant terms',p3['Same_direction_significant_exact_name'],'156 discovery terms','Step31 cached via Step82','LEGACY_CACHED','Not proof of distinct biological mechanisms')
 add('Legacy survival','Replicated and prioritized genes','%d replicated; %d prioritized'%(p5['summary']['externally_replicated'],p5['summary']['prioritized_TCGA_adjusted_and_replicated']),'91 frozen hubs','Step56 cached via Step82','LEGACY_CACHED','Prior outcome inspection; 30 external deaths; PH issues')
 add('Legacy classification','Internal and external ROC AUC','%.6f vs %.6f'%(p6['primary']['Internal_Mean_ROC_AUC'],p6['primary']['ROC_AUC']),'25 selected features','Step64 cached via Step82','LEGACY_CACHED','Retrospective tissue classification; not screening, external cohort previously explored')
 add('Legacy prognostic model','External combined C-index',p7['summary']['external_combined_C_index'],'30 external deaths','Step72 cached via Step82','LEGACY_CACHED','Incremental interval includes zero; no absolute calibration or clinical utility')
 add('Legacy drugs','Reviewed P1 pairs / preclinical leads','%d pairs; %d leads'%(p8['summary']['reviewed_pairs'],p8['summary']['tier_A_groups']),'25 P1 pairs; 66 P2 unassessed','Step80 cached via Step82','LEGACY_CACHED','No verified therapeutic efficacy or safety; no treatment recommendation')
 return ledger

def figures(out,s,sim,hold):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.dpi':300})
 p=s[0]
 # Different evidence classes: never label the cellular context bar as statistical replication.
 labels=['RNA direction (GSE40419)','Protein direction (CPTAC)','Shared cluster (HPA)']
 pos=[p['RNA_Agreement'],p['Protein_Agreement'],p['Shared_Cluster']];other=[p['RNA_Opposite'],p['Protein_Opposite']+p['Protein_Zero'],p['Cell_Eligible']-p['Shared_Cluster']];missing=[p['RNA_Unavailable'],p['Protein_Unavailable'],p['Cell_Unavailable']]
 fig,ax=plt.subplots(figsize=(8,3.0)); y=range(3)
 ax.barh(y,pos,label='Criterion met',color='#287e86');ax.barh(y,other,left=pos,label='Criterion not met',color='#ce9b66');ax.barh(y,missing,left=[a+b for a,b in zip(pos,other)],label='Unavailable',color='#c6cbd0')
 for j,(a,b,c) in enumerate(zip(pos,other,missing)):
  for start,n in ((0,a),(a,b),(a+b,c)):
   if n>=8:ax.text(start+n/2,j,str(n),ha='center',va='center',fontsize=9,color='black')
 ax.set_yticks(list(y),labels);ax.invert_yaxis();ax.set_xlim(0,200);ax.set_xlabel('Edges in original frozen family (n = 200)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.28),ncol=3,frameon=False,fontsize=9);fig.subplots_adjust(left=.30,bottom=.32,right=.98,top=.95)
 for ext in ('png','svg'):fig.savefig(out/f'Step98_Figure1_Evidence_Coverage.{ext}',bbox_inches='tight');plt.close(fig) if ext=='svg' else None
 names={'REPRODUCIBILITY_PENALIZED':'Proposed','FISHER_FIXED_EFFECT_RANK':'Fisher fixed-effect','MEAN_SIGNED_EFFECT':'Mean signed effect','WEAKEST_CONCORDANT':'Weakest concordant','DISCOVERY_ONLY':'Discovery only','REPLICATION_ONLY':'Replication only','FISHER_MIN_CONCORDANT_RANK':'Fisher min-concordant','FIXED_EFFECT_STANDARDIZED':'Fixed-effect standardized','INVERSE_VARIANCE_MEAN':'Inverse-variance mean','MIN_CONCORDANT_STANDARDIZED':'Min-concordant standardized'}
 fig,ax=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={'width_ratios':[1.15,1]})
 for a,dat,metric,mul,title,xlab,xmax in [(ax[0],sim,'F1',1,'A  Fresh simulations','Mean F1 (non-null scenarios)',.115),(ax[1],hold,'Agreement_All',100,'B  Frozen holdout','Direction agreement (% of frozen records)',100)]:
  dat=sorted(dat,key=lambda x:float(x[metric]),reverse=True); vals=[float(x[metric])*mul for x in dat]; labs=[names[x['Method']] for x in dat];col=['#287e86' if x['Method']=='REPRODUCIBILITY_PENALIZED' else '#62788e' for x in dat];a.barh(range(len(dat)),vals,color=col);a.set_yticks(range(len(dat)),labs,fontsize=9);a.invert_yaxis();a.set_xlim(0,xmax);a.set_title(title,loc='left',fontweight='bold',fontsize=11);a.set_xlabel(xlab,fontsize=9)
  for j,v in enumerate(vals):a.text(v+xmax*.008,j,f'{v:.3f}' if mul==1 else f'{v:.1f}',va='center',fontsize=8)
 fig.tight_layout(pad=1.5)
 for ext in ('png','svg'):fig.savefig(out/f'Step98_Figure2_Method_Comparison.{ext}',bbox_inches='tight');plt.close(fig) if ext=='svg' else None

def blueprint(data,ledger):
 conv=[x for x in data if x['Confirmed_With_Convergent_Context']];check(len(conv)==3,'Confirmed convergent size')
 t='''# Manuscript preparation — proposed scope, not final submission

## Working title
Cross-cohort replication of lung adenocarcinoma differential coexpression networks with protein and cellular-context evidence

## Central question and structure
Evaluate whether discovery-selected tumor–adjacent-normal differential correlations recur in a separate patient-paired RNA study, with a frozen global directional statistic and secondary edge procedure. Treat competitive module preservation and sensitivity analyses as separate objectives. Benchmark reproducibility-aware edge weighting against established ranking baselines in fresh simulations and a frozen independent-study holdout. Provide descriptive orthogonal protein and reference lung cell context. Do not frame the candidate as a superior algorithm.

## Proposed manuscript sections
1. Introduction: differential expression versus rewiring; replication gap; contributions and limits. Verify current novelty literature and citations before submission.
2. Methods: cohort roles and pairing; discovery selection; annotation and processing; protocol amendments and bounded calibration; primary and secondary hypotheses; bootstrap uncertainty; competitive module testing and sensitivity analyses; benchmark firewall; protein completeness and HPA threshold; post-analysis convergence rule.
3. Results: lead with global and secondary RNA results, then historical agreement, module preservation, robustness, negative benchmark result, protein coverage and cellular context. Report denominators and missingness throughout.
4. Discussion: reproducibility evidence, modest protein effect magnitudes, method limitations, selection, confounding and missingness. No clinical or causal claims. Legacy clinical prediction and drug screens belong in separate exploratory supplementary context or separate manuscripts, not in the primary claim.
5. Reproducibility: publish permissible source identifiers, frozen protocol, amendments, versioned scripts, environment and result tables; review redistribution terms and any clinical identifiers before release.

## Study roles
- GSE19804: historical discovery (60 paired patients).
- GSE32863: historical replication/development (57 paired patients); variants reuse individuals.
- GSE40419: independent-study primary RNA validation (77 paired patients; 198/200 mapped edges), not used for method tuning.
- GSE140343: frozen methodological holdout (49 paired patients; 998/1000 genes), not a new significance test of the 200-edge family.
- CPTAC-LUAD PDC000153 via LinkedOmics: paired protein context (101 matched patients; edge-specific complete subsets).
- HPA v23.0: 27 reference-lung clusters, 11 labels; reference expression context only.

## Claim ledger
Use Step98_Claim_Ledger.csv as the quantitative source of truth; historical items are explicitly cached, not newly reproduced from raw data.

## Three RNA-confirmed edges with descriptive convergent evidence
| Gene pair | RNA aligned delta r | Protein aligned delta r | Complete protein pairs |
|---|---:|---:|---:|
'''
 for x in conv:t+=f"| {x['Gene_A']} – {x['Gene_B']} | {float(x['GSE40419_Aligned_Delta_R']):.4f} | {float(x['Protein_Aligned_Delta_R']):.4f} | {x['Protein_Complete_Pairs']} |\n"
 t+='''\n## Figure and table plan
- Main workflow schematic: cohorts, roles, protocol freeze and separate evidence families (draft still required).
- RNA primary figure: global effect and descriptive bootstrap interval, plus edge-level outcomes (use Step87–88; review labels and units).
- Module/robustness figure: separate competitive preservation and descriptive sensitivities (Step90–91).
- Prepared Figure1: stacked evidence coverage using the original 200 denominator; cellular criterion is reference detection, not direction agreement.
- Prepared Figure2: fresh non-null simulation mean F1 and independent holdout direction agreement, separate axes and distinct denominators; proposed method highlighted, not claimed best.
- Supplementary tables: all 200 frozen edges and flags, calibration cells, module tests, benchmark per-scenario summaries and negative results, protein availability, HPA profile coverage.

## Mandatory qualifications and remaining publication checks
'''
 return t+'\n'.join('- '+v for v in LIMITS)+'\n'

def run(root, out, inv, flat=False):
 # Import original scripts from their actual phases; never re-run their main functions.
 for p in ([root] if flat else [root/'phase 14'/'Scripts',root/'phase 13'/'Scripts']):sys.path.insert(0,str(p))
 prot=root/'Step83_Statistical_Protocol_v1.md' if flat else root/'phase 10'/'References'/'Step83_Statistical_Protocol_v1.md';check(digest(prot)==PROTOCOL_SHA,'Original protocol hash')
 data,s,reports,ir,n=integrated_audit(root,flat);print('PASS: Step97 and upstream reconstruction; all 200 integrated edges and five group summaries',flush=True)
 ub,u=archive((root if flat else root/'phase 12'/'Results'/'Step88')/'Step88_Uncertainty_Review_Package.zip',UNCERTAINTY_SHA,'Step88_Report.json')
 uscript=(root if flat else root/'phase 12'/'Scripts')/'Step88_Audit_Error_Control_And_Uncertainty.py';check(digest(uscript)==u['script_sha256'],'Uncertainty script hash')
 sim,hold,mc,mh=method_audit(root,flat,ir['source_archive_hashes']['Step94E_Final_Methodological_Review_Package.zip']);print('PASS: original protocol, uncertainty archive, fresh simulation and frozen holdout arithmetic',flush=True)
 audit,legacy,ni=old_audit(root,inv,flat);ct=Counter(x['Status'] for x in audit);legacy_review=any(x['Status'] not in ('MATCHED_PRIOR_HASH','CURRENT_HASH_AND_CRC_ONLY') for x in audit)
 print('Legacy inventory status:',dict(ct),flush=True)
 ledger=claims(s,reports,u,sim,hold,legacy)
 out.mkdir(parents=True,exist_ok=False)
 write(out/'Step98_Claim_Ledger.csv',ledger);write(out/'Step98_Legacy_Integrity_Inventory.csv',audit);write(out/'Step98_Integrated_Edge_Evidence.csv',data);write(out/'Step98_Evidence_Summary.csv',s)
 write(out/'Step98_Method_Simulation_Overall.csv',sim);write(out/'Step98_Method_Holdout_Overall.csv',hold)
 (out/'Step98_Manuscript_Blueprint.md').write_text(blueprint(data,ledger),encoding='utf-8')
 (out/'Step98_Limitations_And_Release_Checklist.md').write_text('# Scope and outstanding publication checks\n\n'+'\n'.join('- '+v for v in LIMITS)+'\n\n## Review before publication\n- [ ] Visually inspect all final figures, including historical figures selected for publication.\n- [ ] Resolve any legacy missing or mismatched files; phase 2/3 archives without pinned prior digest have only current hash/CRC checks.\n- [ ] Perform or document independent raw-data/model reruns as appropriate; not performed in this audit.\n- [ ] Verify literature novelty, source references and reporting requirements.\n- [ ] Check redistribution permissions and redact sensitive individual data.\n- [ ] Author review, journal scope, manuscript editing and submission.\n',encoding='utf-8')
 figures(out,s,sim,hold)
 rep=dict(status='LEGACY_INTEGRITY_REVIEW_REQUIRED' if legacy_review else 'PASS_BOUNDED_FINAL_QC_MANUSCRIPT_PREPARATION',upload_test_mode=flat,integrated_archive_sha256=INTEGRATED_SHA,original_protocol_sha256=PROTOCOL_SHA,uncertainty_archive_sha256=UNCERTAINTY_SHA,legacy_inventory_archive_sha256=INVENTORY_SHA,step97_output_hashes_verified=n,step97_upstream_archives_verified=len(ir['source_archive_hashes']),uncertainty_output_hashes_verified=len(ub),method_archives_reaudited=mc,method_output_hashes_reaudited=mh,legacy_inventory_output_hashes_verified=ni,legacy_report_records=75,legacy_archive_records=10,legacy_integrity_status=dict(ct),legacy_prior_hash_matched_reports=sum(x['Kind']=='REPORT' and x['Status']=='MATCHED_PRIOR_HASH' for x in audit),legacy_prior_hash_matched_archives=sum(x['Kind']=='ARCHIVE' and x['Status']=='MATCHED_PRIOR_HASH' for x in audit),legacy_unpinned_current_hash_archives=sum(x['Kind']=='ARCHIVE' and x['Status']=='CURRENT_HASH_AND_CRC_ONLY' for x in audit),integrated_edges=len(data),convergent_edges=ir['convergent_edges'],confirmed_convergent_edges=ir['confirmed_convergent_edges'],claim_ledger_rows=len(ledger),figures_generated=2,figure_files=4,figure_visual_review_pending=True,raw_data_rerun_performed=False,algorithm_changed=False,superiority_established=False,manuscript_submission_ready=False,script_sha256=digest(Path(__file__)),limitations=LIMITS,output_hashes={p.name:digest(p) for p in sorted(out.iterdir())})
 (out/'Step98_Report.json').write_text(json.dumps(rep,indent=2,allow_nan=False),encoding='utf-8');return rep

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--attest-archive-only',action='store_true');ap.add_argument('--reviewed-integration-sha',required=True);ap.add_argument('--inventory-zip');ap.add_argument('--audit-upload-directory');a=ap.parse_args();check(a.attest_archive_only and a.reviewed_integration_sha==INTEGRATED_SHA,'Attestation and reviewed SHA required')
 flat=bool(a.audit_upload_directory);root=Path(a.audit_upload_directory).resolve() if flat else ROOT;inv=resolve_inventory(root,a.inventory_zip,flat)
 base=root/'Step98_Upload_Test' if flat else PHASE/'Results'/'Step98';base.mkdir(parents=True,exist_ok=True);out=base/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));report=run(root,out,inv,flat)
 zp=base/'Step98_Final_QC_And_Manuscript_Review_Package.zip';check(not zp.exists(),'Preserve earlier archive before rerunning')
 with zipfile.ZipFile(zp,'x',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 with zipfile.ZipFile(zp) as z:
  check(set(z.namelist())==set(report['output_hashes'])|{'Step98_Report.json'} and z.testzip() is None,'Final ZIP integrity')
  check(all(sha(z.read(k))==v for k,v in report['output_hashes'].items()),'Final ZIP member hashes')
 print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',zp);print('NEXT: final archive/figure review; no further algorithm tuning or automatic submission')

if __name__=='__main__':main()
