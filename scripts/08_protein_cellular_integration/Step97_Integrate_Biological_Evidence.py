"""Step97: archive-only integration of fixed RNA edges and orthogonal annotations."""
import argparse, datetime, json, math, zipfile
from pathlib import Path
from collections import Counter
import Step96C_Integrate_Cellular_Edge_Context as C
A=C.B.A.A
check=C.check; digest=C.digest; sha=C.sha; rows=C.rows; write=A.write_csv
PHASE=Path(__file__).resolve().parent.parent
NAME='Step96C_Cellular_Edge_Context_Review_Package.zip'
DIGEST='6fa58bbed75452e97e97a0152b7d1dacc76c16cc33c4a13b193b0593bbe2b021'
EXTRA={
 'Step89_Cross_Cohort_Review_Package.zip':('phase 12/Results/Step89','9808022a7a67310eb4f77c7dcd286c1330206b64c1499b9a8bd36da600e08cf9','Step89_Report.json'),
 'Step90E_Final_Module_Review_Package.zip':('phase 12/Results/Step90','e252b55024054fb3331693892bcca74341f71719c076a00b49fb83f68ba0b2b8','Step90E_Report.json')}
DESIGN='''# Step 97 — Integrated biological evidence
Archive-only integration of the original 200 discovery-selected RNA edges. Join on discovery rank, exact ordered endpoints and frozen direction; retain unavailable rows. Preserve calibrated GSE40419 secondary decisions and descriptive historical replication, robustness, CPTAC protein direction and HPA reference cluster context separately. A descriptive convergence flag requires historical all-variant and GSE40419 agreement, positive direction in all Step91 sensitivities, protein agreement and shared detected reference cluster. A stricter subgroup additionally requires original RNA confirmation. Neither flag is a new significance tier, score, or independent replication test. No ranking by observed evidence, no replacement of missing edges or assignment of zero expression. Report group sizes and coverage, distinguish missing from discordance, and retain all 200 records. Module preservation and frozen algorithm evaluation are separate evidence families, not assigned to individual edges. No new expression access, correlations, enrichment, p-values, treatment recommendation or algorithm tuning. Cell context does not establish within-cell coexpression or disease-state rewiring; protein correlations are not direct molecular interactions. Older survival, classification and drug hypotheses remain separate analyses for the final manuscript audit, not edge-level confirmation. This audit reconstructs from archived numerical results, not raw expression.
'''
def archive(p,h,report):
 check(digest(p)==h,'Archive hash '+p.name)
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read(report)); names=z.namelist(); check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{report},'Inventory '+p.name); b={k:z.read(k) for k in r['output_hashes']}
 check(all(sha(b[k])==v for k,v in r['output_hashes'].items()),'Output hashes '+p.name)
 return b,r

def index(data,n):
 d={int(x['Discovery_Rank']):x for x in data};check(len(d)==len(data)==n,'Unique rank count');return d

def same(x,y):
 check(all(x[k]==y[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign')),'Edge identity '+x['Discovery_Rank'])
def direction(v):
 if v=='':return 'UNAVAILABLE'
 x=float(v);check(math.isfinite(x),'Nonfinite effect');return 'AGREEMENT' if x>0 else 'OPPOSITE' if x<0 else 'ZERO'
def flags(x):
 conv=(x['RNA_Historical_And_Primary_Agreement']=='True' and x['RNA_Robust_All_Sensitivities']=='1' and x['Protein_Direction_Status']=='AGREEMENT' and x['Context_Status']=='SHARED_DETECTED_CLUSTER')
 return int(conv),int(conv and x['RNA_Confirmed']=='1')
def selftest():
 x=dict(RNA_Historical_And_Primary_Agreement='True',RNA_Robust_All_Sensitivities='1',Protein_Direction_Status='AGREEMENT',Context_Status='SHARED_DETECTED_CLUSTER',RNA_Confirmed='1');check(flags(x)==(1,1),'Convergence');x['Protein_Direction_Status']='UNAVAILABLE_MAPPING';check(flags(x)==(0,0),'Missing protein');check(direction('')=='UNAVAILABLE' and direction('0')=='ZERO' and direction('-0.2')=='OPPOSITE','Direction');

def review(base,root,flat=False):
 g,c,e,f,_=C.review(base,root,flat=flat)
 ctx=C.integrate(e,c,f);s,d=C.summarize(ctx,c)
 b,rr=archive(base/NAME,DIGEST,'Step96C_Report.json')
 check(len(b)==4 and rr['script_sha256']==digest(Path(C.__file__)) and rr['profile_archive_sha256']==C.DIGEST and rr['inventory_archive_sha256']==C.B.DIGEST,'Context lineage')
 check(rr['status']=='COMPLETE_DESCRIPTIVE_CELLULAR_CONTEXT_REVIEW_REQUIRED' and not any(rr[k] for k in ('algorithm_changed','correlations_computed','p_values_computed','new_atlas_expression_accessed')),'Context decision gate')
 for n,v in [('Step96C_Edge_Context.csv',ctx),('Step96C_Context_Summary.csv',s),('Step96C_Cluster_And_Cell_Type_Counts.csv',d)]:check(C.strings(v)==rows(b[n]),'Reconstruction '+n)
 check(rr['summary']==s and rr['context_counts']==dict(Counter(x['Context_Status'] for x in ctx)),'Context report')
 raw,reports=A.load(root,flat=flat)
 for name,(folder,h,rn) in EXTRA.items():
  bb,r=archive((root if flat else root/folder)/name,h,rn);raw.update(bb);reports[rn]=r
 pr,pp=archive((root if flat else PHASE/'Results'/'Step95')/'Step95C_Protein_Evaluation_Review_Package.zip',C.B.A.DIGEST,'Step95C_Report.json')
 raw.update(pr);reports['Step95C_Report.json']=pp
 return raw,reports,rows(b['Step96C_Edge_Context.csv'])

def integrate(raw,reports,context):
 rna=index(rows(raw['Step87_Frozen_Edge_Results.csv']),200); old=index(rows(raw['Step89_All_Edges.csv']),200);rob=index(rows(raw['Step91E_Integrated_Edge_Robustness.csv']),198);prot=index(rows(raw['Step95C_Protein_Edge_Results.csv']),200);cell=index(context,200);frozen=index(rows(raw['Frozen_Edge_Family.csv']),200)
 check(set(rna)==set(old)==set(prot)==set(cell)==set(frozen)==set(range(1,201)),'Rank universe')
 data=[]
 for i in sorted(frozen):
  a,b,h,p,c=frozen[i],rna[i],old[i],prot[i],cell[i];v=rob.get(i)
  for y in (b,h,p,c):same(a,y)
  if v:same(a,v)
  check(all(h[k]==val for k,val in b.items()),'Step89 RNA mismatch')
  check(b['Secondary_Status']==p['RNA_Secondary_Status'] and p['RNA_Confirmed']==c['RNA_Confirmed'] and p['RNA_Robust_All_Sensitivities']==c['RNA_Robust_All_Sensitivities'] and p['Protein_Direction_Status']==c['Protein_Direction_Status'],'Evidence mismatch')
  check((v is None)==(b['Secondary_Status']=='UNTESTABLE_MAPPING'),'RNA technical missingness')
  if v:check(v['Original_Secondary_Status']==b['Secondary_Status'] and abs(float(v['Primary_Aligned_Delta_R'])-float(b['Aligned_Delta_R']))<1e-12 and p['RNA_Robust_All_Sensitivities']==str(int(v['Positive_All_Including_Stage_Subsets']=='True')),'Robustness lineage')
  x={k:a[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign','Discovery_Delta_R')}
  x.update(GSE32863_RAW_Delta_R=h['GSE32863_RAW'],GSE32863_BATCH_Delta_R=h['GSE32863_BATCH'],GSE32863_BATCH_BEADCHIP_Delta_R=h['GSE32863_BATCH_BEADCHIP'],RNA_Historical_All_Variants_Agree=h['Old_All_Variants_Agree'],RNA_Historical_And_Primary_Agreement=h['All_Validation_Variants_And_New_Agree'],GSE40419_Delta_R=b['Delta_R'],GSE40419_Aligned_Delta_R=b['Aligned_Delta_R'],GSE40419_Direction_Status=direction(b['Aligned_Delta_R']),RNA_Secondary_Status=b['Secondary_Status'],RNA_Confirmed=p['RNA_Confirmed'],RNA_Robustness_Assessable=int(v is not None),RNA_Robust_All_Sensitivities=p['RNA_Robust_All_Sensitivities'],RNA_Robust_Nonstage=v['Positive_All_Nonstage_Sensitivities'] if v else '',RNA_Descriptive_L95=h['Aligned_Delta_R_Descriptive_L95'],RNA_Descriptive_U95=h['Aligned_Delta_R_Descriptive_U95'],Protein_Complete_Pairs=p['Complete_Pairs'],Protein_QC_Status=p['QC_Status'],Protein_Delta_R=p['Protein_Delta_r'],Protein_Aligned_Delta_R=p['Protein_Aligned_Delta'],Protein_Direction_Status=p['Protein_Direction_Status'])
  x.update({k:c[k] for k in ('Context_Status','Detected_Clusters_A','Detected_Clusters_B','Shared_Cluster_Count','Shared_Cluster_IDs','Shared_Cell_Types_From_Clusters','Shared_Cell_Type_Count','Shared_Cell_Type_Labels')})
  x['Convergent_Descriptive_Context'],x['Confirmed_With_Convergent_Context']=flags(x);data.append(x)
 check(sum(x['GSE40419_Direction_Status']=='AGREEMENT' for x in data)==179 and sum(x['RNA_Confirmed']=='1' for x in data)==20 and sum(x['RNA_Robust_All_Sensitivities']=='1' for x in data)==149,'RNA totals')
 check(sum(x['RNA_Historical_And_Primary_Agreement']=='True' for x in data)==143,'Historical total')
 return data

def summarize(data):
 groups=[('ALL_200',data),('RNA_CONFIRMED_20',[x for x in data if x['RNA_Confirmed']=='1']),('RNA_ROBUST_149',[x for x in data if x['RNA_Robust_All_Sensitivities']=='1']),('RNA_HISTORICAL_AND_PRIMARY_143',[x for x in data if x['RNA_Historical_And_Primary_Agreement']=='True']),('PROTEIN_AGREEMENT_51',[x for x in data if x['Protein_Direction_Status']=='AGREEMENT'])]
 out=[]
 for name,rr in groups:
  ct=Counter(x['Protein_Direction_Status'] for x in rr); c=Counter(x['Context_Status'] for x in rr);rna=Counter(x['GSE40419_Direction_Status'] for x in rr);n=len(rr)
  out.append(dict(Group=name,Frozen_Edges=n,RNA_Agreement=rna['AGREEMENT'],RNA_Opposite=rna['OPPOSITE'],RNA_Unavailable=rna['UNAVAILABLE'],RNA_Confirmed=sum(x['RNA_Confirmed']=='1' for x in rr),RNA_Robust=sum(x['RNA_Robust_All_Sensitivities']=='1' for x in rr),Historical_And_Primary_Agreement=sum(x['RNA_Historical_And_Primary_Agreement']=='True' for x in rr),Protein_Eligible=ct['AGREEMENT']+ct['OPPOSITE']+ct['ZERO'],Protein_Agreement=ct['AGREEMENT'],Protein_Opposite=ct['OPPOSITE'],Protein_Zero=ct['ZERO'],Protein_Unavailable=n-ct['AGREEMENT']-ct['OPPOSITE']-ct['ZERO'],Cell_Eligible=n-c['UNAVAILABLE_ENDPOINT'],Shared_Cluster=c['SHARED_DETECTED_CLUSTER'],Shared_Label_Only=c['SHARED_LABEL_ONLY'],Cell_Unavailable=c['UNAVAILABLE_ENDPOINT'],Convergent=sum(x['Convergent_Descriptive_Context'] for x in rr),Confirmed_Convergent=sum(x['Confirmed_With_Convergent_Context'] for x in rr)))
 check([x['Frozen_Edges'] for x in out]==[200,20,149,143,51],'Frozen subgroup sizes')
 return out

def claim_rows(reports):
 a=reports['Step87_Report.json'];b=reports['Step90E_Report.json'];c=reports['Step94E_Report.json']
 check(a['global_decision']=='REJECT_H0' and b['both_reject']==29 and not c['superiority_established'],'Separate family conclusions')
 return [dict(Evidence='GSE40419 global RNA',Result=str(a['global_aligned_mean']),Denominator='198 edges; 77 matched pairs',Interpretation='Global rejection under bounded simulation calibration',Source='Step87'),dict(Evidence='GSE40419 competitive module preservation',Result=str(b['both_reject']),Denominator='34 modules',Interpretation='Both density and pattern Holm decisions; conditional gene-label exchangeability',Source='Step90E'),dict(Evidence='Fresh simulation F1 contrast',Result=str(c['primary_simulation_f1_difference']),Denominator='600 non-null simulation replicates; 2 directions',Interpretation='Candidate minus Fisher; no superiority',Source='Step94E'),dict(Evidence='GSE140343 directional agreement contrast',Result=str(c['primary_holdout_agreement_difference']),Denominator='9990 frozen records per method; 49 matched pairs',Interpretation='Candidate minus Fisher; descriptive only',Source='Step94E')]

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-archive-only',action='store_true');p.add_argument('--reviewed-context-sha',required=True);a=p.parse_args();check(a.attest_archive_only and a.reviewed_context_sha==DIGEST,'Reviewed SHA and attestation required');selftest()
 raw,reports,context=review(PHASE/'Results'/'Step96',PHASE.parent);data=integrate(raw,reports,context);s=summarize(data);cl=claim_rows(reports)
 print('PASS: context reconstructed, upstream archive hashes, 200 exact edge identities, coverage and evidence flags',flush=True)
 out=PHASE/'Results'/'Step97'/('Step97_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
 (out/'Step97_Design.md').write_text(DESIGN,encoding='utf-8')
 for n,v in [('Step97_Integrated_Edge_Evidence.csv',data),('Step97_Evidence_Summary.csv',s),('Step97_Separate_Evidence_Families.csv',cl),('Step97_RNA_Confirmed_Evidence.csv',[x for x in data if x['RNA_Confirmed']=='1'])]:write(out/n,v)
 report=dict(status='COMPLETE_INTEGRATED_BIOLOGICAL_EVIDENCE_REVIEW_REQUIRED',edges=len(data),genes=len({x[k] for x in data for k in ('Gene_A','Gene_B')}),summary=s,convergent_edges=sum(x['Convergent_Descriptive_Context'] for x in data),confirmed_convergent_edges=sum(x['Confirmed_With_Convergent_Context'] for x in data),context_archive_sha256=DIGEST,source_archive_hashes={**{k:v[1] for k,v in A.LOCKS.items()},**{k:v[1] for k,v in EXTRA.items()},'Step95C_Protein_Evaluation_Review_Package.zip':C.B.A.DIGEST,NAME:DIGEST},script_sha256=digest(Path(__file__)),new_expression_accessed=False,new_correlations_computed=False,p_values_computed=False,algorithm_changed=False,superiority_established=False,output_hashes={p.name:digest(p) for p in sorted(out.iterdir())});(out/'Step97_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');zp=out.parent/'Step97_Integrated_Biological_Evidence_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('NEXT: Step98 final QC and manuscript preparation')
if __name__=='__main__':main()
