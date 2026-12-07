"""Frozen descriptive protein evaluation; retains every RNA edge and QC exclusion."""
import argparse, datetime, json, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import Step95B2_Freeze_Protein_Mapping_And_QC as Q
A=Q.A; check=Q.check; sha=Q.sha; digest=Q.digest; rows=Q.rows
PHASE=Path(__file__).resolve().parent.parent
NAME='Step95B2_Protein_QC_Review_Package.zip'
DIGEST='2ff2b08abced9e3daa7727580e651af80a812af79fb4e46fd19950262e4b8b8d'
DESIGN='''# Step 95C — Frozen descriptive protein differential correlation
Use the reviewed Step95B2 archive and unchanged Step95A protocol. Verify all upstream archives, frozen mapping, patient ordering, local source and matrix hashes. Reconstruct the local target matrix from hashed original files and reproduce numerical QC before evaluating correlations. Each eligible edge uses the identical complete patient subset for both tissues and both proteins, with at least 40 pairs. Compute Pearson r in tumor and normal separately, delta = r_tumor - r_normal, aligned delta = frozen discovery sign * delta. Agreement means aligned delta > 0; exact zero is separate. Retain all 200 ranks, including unavailable mapping and insufficient-pair edges; leave their correlations blank, not zero. Report counts and fractions using full frozen and eligible denominators separately, and unweighted mean aligned delta only over eligible edges. Apply the same summaries to the frozen 20 confirmed and 149 robust RNA subgroups. No additional transformation, imputation, new edges, significance tests, RNA thresholds, independent-edge binomial tests, or algorithm tuning. Protein coverage is selective and paired samples differ across edges; subgroup comparisons are descriptive, not independent. Distinct cohort provenance is not proof of donor independence. Protein coexpression is not protein abundance change, physical interaction, or causal regulation. No patient-level expression or clinical values in the review archive.
'''
def review(base,root,flat=False):
 p=base/NAME;check(digest(p)==DIGEST,'Step95B2 archive hash')
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read('Step95B2_Report.json')); names=z.namelist(); check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{'Step95B2_Report.json'},'Archive inventory');d={k:z.read(k) for k in r['output_hashes']}
 check(len(d)==6 and all(sha(d[k])==v for k,v in r['output_hashes'].items()),'QC output hashes')
 check(r['script_sha256']==digest(Path(Q.__file__)) and r['mapping_archive_sha256']==Q.DIGEST,'QC lineage')
 check(r['status']=='COMPLETE_PROTEIN_TECHNICAL_QC_REVIEW_REQUIRED' and r['mapping_frozen'] and r['numeric_protein_values_parsed'] and not any(r[k] for k in ('protein_correlations_computed','algorithm_changed','expression_values_exported')),'QC gate')
 old,e,g,h,hg,m,pp,manifest=Q.review(base,root,flat=flat)
 check(d['Step95B2_Frozen_Mapping.csv']==old['Step95B1_Gene_Mapping_REVIEW_ONLY.csv'] and d['Step95B2_Paired_Sample_Order.csv']==old['Step95B1_Patient_Pairs.csv'],'Frozen mapping and pairs')
 check(sha(d['Step95B2_Frozen_Mapping.csv'])==r['frozen_mapping_sha256'] and r['source_hashes']=={x['Source']:x['SHA256'] for x in manifest},'Source hashes')
 eq=rows(d['Step95B2_Edge_QC.csv']);gq=rows(d['Step95B2_Gene_QC.csv']);check(len(eq)==len(e)==200 and len(gq)==len(g)==153 and [x['Gene'] for x in gq]==g,'QC inventory')
 support={x['Gene'] for x in m if x['Status']=='SUPPORTED'}
 for x,y in zip(eq,e):
  check(all(x[k]==str(v) for k,v in y.items()),'Edge identity')
  ident=x['Gene_A'] in support and x['Gene_B'] in support; c=int(x['Complete_Pairs']); flags=[int(x[k]) for k in ('Tumor_A_Nonconstant','Tumor_B_Nonconstant','Normal_A_Nonconstant','Normal_B_Nonconstant')]
  check(0<=c<=101 and all(f in (0,1) for f in flags) and int(x['Identity_Eligible'])==int(ident),'QC counts')
  check(ident or c==0,'Unavailable edge count')
  expected='UNAVAILABLE_MAPPING' if not ident else ('INSUFFICIENT_COMPLETE_PAIRS' if c<40 else ('CONSTANT_ON_COMPLETE_PAIRS' if not all(flags) else 'ELIGIBLE'))
  check(x['QC_Status']==expected,'QC status')
 typed=[dict(x,Identity_Eligible=int(x['Identity_Eligible'])) for x in eq];ss=Q.summary(typed)
 check(Q.string_rows(ss)==rows(d['Step95B2_Coverage_Summary.csv']) and ss==r['coverage_summary'],'Coverage summary')
 check(dict(Counter(x['QC_Status'] for x in eq))==r['edge_qc_counts']=={'UNAVAILABLE_MAPPING':130,'ELIGIBLE':68,'INSUFFICIENT_COMPLETE_PAIRS':2},'QC counts')
 check((r['pairs'],r['genes'],r['supported_genes'],r['frozen_edges'],r['minimum_complete_pairs'])==(101,153,112,200,40),'Dimensions')
 return r,d,e,g,h,m,pp,manifest,eq,gq

def pearson(a,b):
 a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float);check(a.shape==b.shape and a.ndim==1 and len(a)>=40 and np.isfinite(a).all() and np.isfinite(b).all(),'Invalid paired vectors')
 a=a-a.mean();b=b-b.mean();den=np.linalg.norm(a)*np.linalg.norm(b);check(np.isfinite(den) and den>0,'Undefined correlation')
 v=float(np.dot(a,b)/den);check(np.isfinite(v) and abs(v)<=1+1e-12,'Correlation bound');return min(1.,max(-1.,v))

def evaluate(eq,genes,t,n):
 idx={g:i for i,g in enumerate(genes)};out=[]
 for x in eq:
  record=dict(x,Protein_Tumor_r='',Protein_Normal_r='',Protein_Delta_r='',Protein_Aligned_Delta='',Protein_Direction_Status=x['QC_Status'])
  if x['QC_Status']=='ELIGIBLE':
   i,j=idx[x['Gene_A']],idx[x['Gene_B']];v=[t[i],t[j],n[i],n[j]];mask=np.logical_and.reduce([np.isfinite(a) for a in v]);check(int(mask.sum())==int(x['Complete_Pairs']) and mask.sum()>=40,'Complete pair count changed')
   a,b,c,d=[a[mask] for a in v];rt=pearson(a,b);rn=pearson(c,d);delta=rt-rn;aligned=int(x['Discovery_Sign'])*delta
   record.update(Protein_Tumor_r=rt,Protein_Normal_r=rn,Protein_Delta_r=delta,Protein_Aligned_Delta=aligned,Protein_Direction_Status='AGREEMENT' if aligned>0 else ('OPPOSITE' if aligned<0 else 'ZERO'))
  out.append(record)
 return out

def summarize(out):
 result=[]
 for label,subset in [('ALL_200',out),('RNA_CONFIRMED_20',[x for x in out if int(x['RNA_Confirmed'])]),('RNA_ROBUST_149',[x for x in out if int(x['RNA_Robust_All_Sensitivities'])])]:
  c=Counter(x['Protein_Direction_Status'] for x in subset);eligible=[x for x in subset if x['QC_Status']=='ELIGIBLE'];k=len(eligible);a=c['AGREEMENT'];check(a+c['OPPOSITE']+c['ZERO']==k,'Direction accounting');check(k+c['UNAVAILABLE_MAPPING']+c['INSUFFICIENT_COMPLETE_PAIRS']+c['CONSTANT_ON_COMPLETE_PAIRS']==len(subset),'Full accounting')
  result.append(dict(Group=label,Frozen_Edges=len(subset),Eligible=k,Unavailable=len(subset)-k,Agreement=a,Opposite=c['OPPOSITE'],Zero=c['ZERO'],Agreement_All=a/len(subset),Agreement_Eligible=a/k if k else None,Mean_Aligned_Delta=float(np.mean([x['Protein_Aligned_Delta'] for x in eligible])) if k else None))
 return result

def selftest():
 rng=np.random.default_rng(952026);x=rng.normal(size=101);y=rng.normal(size=101);check(abs(pearson(x,y)-np.corrcoef(x,y)[0,1])<1e-12,'Direct Pearson');check(abs(pearson(x,-x)+1)<1e-12,'Negative correlation')
 t=np.stack([x,x]);n=np.stack([x,-x]);t[:,0:61]=np.nan
 e=dict(Gene_A='A',Gene_B='B',Discovery_Sign=1,Complete_Pairs=40,QC_Status='ELIGIBLE',RNA_Confirmed=1,RNA_Robust_All_Sensitivities=1)
 q=evaluate([e,dict(e,QC_Status='INSUFFICIENT_COMPLETE_PAIRS')],['A','B'],t,n);check(q[0]['Protein_Direction_Status']=='AGREEMENT' and abs(q[0]['Protein_Aligned_Delta']-2)<1e-12 and q[1]['Protein_Tumor_r']=='','Joint mask and blank handling');check(summarize(q)[0]['Agreement_All']==.5 and summarize(q)[0]['Agreement_Eligible']==1,'Denominator');check(evaluate([dict(e,Discovery_Sign=-1)],['A','B'],t,n)[0]['Protein_Direction_Status']=='OPPOSITE','Sign reversal')
 for a,b in [(np.ones(40),np.arange(40)),(np.arange(39),np.arange(39))]:
  try:pearson(a,b);raise AssertionError('Invalid input accepted')
  except ValueError:pass

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-frozen-protein-evaluation',action='store_true');p.add_argument('--reviewed-qc-sha',required=True);a=p.parse_args();check(a.attest_frozen_protein_evaluation and a.reviewed_qc_sha==DIGEST,'Attestation and exact reviewed QC hash required');selftest();print('PASS: Pearson, paired mask, sign, missing denominator and constant tests',flush=True)
 base=PHASE/'Results'/'Step95';r,d,e,g,h,m,pp,manifest,eq,gq=review(base,PHASE.parent)
 matrix=(PHASE/Path(r['local_matrix_path'].replace('\\','/'))).resolve();check(matrix.is_relative_to(base.resolve()) and matrix.is_file() and digest(matrix)==r['local_matrix_sha256'],'Local matrix hash')
 with np.load(matrix,allow_pickle=False) as z:
  check(set(z.files)=={'genes','patient_ids','tumor','normal'} and z['genes'].tolist()==g and z['patient_ids'].tolist()==[x['Patient_ID'] for x in pp],'Matrix identities');t=z['tumor'];n=z['normal']
 check(t.shape==n.shape==(153,101) and not np.isinf(t).any() and not np.isinf(n).any(),'Matrix shape/finite')
 paths={x['Source']:Q.local_path(PHASE,x) for x in manifest}
 for k,v in [('TUMOR',t),('NORMAL',n)]:check(np.array_equal(Q.read_matrix(paths[k],h[k],m,pp,k),v,equal_nan=True),'Local source matrix reproduction '+k)
 g2,e2=Q.assess(e,m,t,n);check(Q.string_rows(g2)==gq and Q.string_rows(e2)==eq,'Numeric QC reproduction');print('PASS: archive lineage, all 200 frozen edges, local source and matrix hashes, source matrix and QC reproduction',flush=True)
 out=base/('Step95C_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
 results=evaluate(eq,g,t,n);ss=summarize(results)
 A.write_csv(out/'Step95C_Protein_Edge_Results.csv',results);A.write_csv(out/'Step95C_Protein_Summary.csv',ss);A.write_csv(out/'Step95C_RNA_Confirmed_Edges.csv',[x for x in results if int(x['RNA_Confirmed'])]);(out/'Step95C_Design.md').write_text(DESIGN,encoding='utf-8')
 report=dict(status='COMPLETE_DESCRIPTIVE_PROTEIN_EVALUATION_REVIEW_REQUIRED',pairs=101,genes=153,frozen_edges=200,eligible_edges=68,summary=ss,qc_archive_sha256=DIGEST,mapping_archive_sha256=Q.DIGEST,local_matrix_sha256=r['local_matrix_sha256'],source_hashes=r['source_hashes'],script_sha256=digest(Path(__file__)),protein_correlations_computed=True,p_values_computed=False,algorithm_changed=False,expression_values_exported=False,output_hashes={x.name:digest(x) for x in sorted(out.iterdir())})
 f=out/'Step95C_Report.json';f.write_text(json.dumps(report,indent=2),encoding='utf-8');zp=base/'Step95C_Protein_Evaluation_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for x in sorted(out.iterdir()):z.write(x,x.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('NEXT: archive review; no changes to frozen algorithm')
if __name__=='__main__':main()
