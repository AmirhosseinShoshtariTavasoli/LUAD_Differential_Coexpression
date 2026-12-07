"""Step 96C: archive-only descriptive reference-lung edge context."""
import argparse, datetime, json, math, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import Step96B_Profile_Lung_Cell_Types as B
check=B.check; digest=B.digest; sha=B.sha; rows=B.rows
PHASE=Path(__file__).resolve().parent.parent
NAME='Step96B_Cell_Type_Profile_Review_Package.zip'
DIGEST='6fff7cfbbf73453e33d5ee9b647d2c6d208a7de439d42967d7b6247b6b22352b'
DESIGN='''# Step 96C — Reference-lung edge context
Use all frozen 200 edges and Step96B cluster nTPM, with the original threshold >=1. Primary context is intersection of endpoint detected clusters; secondary context is intersection of detected cell-type labels, which need not refer to the same cluster. Both endpoints must have full reference coverage; otherwise all overlap fields are blank. Distinguish shared detected clusters, disjoint detected clusters with shared labels, disjoint labels, and available but undetected endpoints. Report each edge, fixed family denominators, eligible denominators and per-cluster/per-label counts (not independent observations or cell abundances). Preserve RNA confirmation/robustness and protein direction labels without filtering. No p-values, correlations, enrichment, inferred interactions, within-cell coexpression, tumor-state rewiring, or adjustment for cell composition. These are descriptive reference annotations, not independent outcome confirmation. No algorithm changes. Archive-level audit reconstructs profiles from archived nTPM; it does not reparse the original atlas.
'''
def strings(data):
 return [{k:'' if v is None else str(v) for k,v in x.items()} for x in data]
def review(base,root,flat=False):
 g,c,e,s,m,_=B.review(base,root,flat=flat)
 p=base/NAME;check(digest(p)==DIGEST,'Step96B archive hash')
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read('Step96B_Report.json')); names=z.namelist();check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{'Step96B_Report.json'},'Archive inventory'); raw={k:z.read(k) for k in r['output_hashes']}
 check(len(raw)==4 and all(sha(raw[k])==v for k,v in r['output_hashes'].items()),'Step96B output hashes')
 check(r['script_sha256']==digest(Path(B.__file__)) and r['inventory_archive_sha256']==B.DIGEST and r['source_hashes']=={x['File']:x['SHA256'] for x in m},'Step96B lineage')
 check(r['status']=='COMPLETE_DESCRIPTIVE_CELLULAR_PROFILES_REVIEW_REQUIRED' and r['numeric_atlas_expression_parsed'] and not any(r[k] for k in ('correlations_computed','p_values_computed','algorithm_changed','edge_context_computed')),'Decision gate')
 check(raw['Step96B_Design.md'].decode().replace('\r\n','\n')==B.DESIGN,'Design differs')
 long=rows(raw['Step96B_Gene_Cluster_Profiles.csv']);check(len(long)==153*27,'Cluster record count')
 found={x['Gene']:{} for x in g};seen=set();lookup={x['Gene']:x for x in g}
 for x in long:
  gene=x['Gene'];cl=(x['Cell_Type'],x['Cluster']);key=(gene,cl);check(gene in lookup and cl in c and key not in seen and x['Ensembl_ID']==lookup[gene]['Ensembl_ID'],'Profile identity');seen.add(key)
  if x['Status']=='AVAILABLE':
   v=float(x['nTPM']);check(math.isfinite(v) and v>=0,'Invalid nTPM');found[gene][cl]=v
  else:check(x['Status']=='UNAVAILABLE' and x['nTPM']=='','Invalid missing row')
 for x in g:check(len(found[x['Gene']])==int(x['Present_Clusters']),'Profile coverage')
 a,b,t=B.profile(g,c,found)
 for name,data in [('Step96B_Gene_Cluster_Profiles.csv',a),('Step96B_Gene_Cell_Type_Profiles.csv',b),('Step96B_Gene_Summary.csv',t)]:check(strings(data)==rows(raw[name]),'Reconstructed profiles differ '+name)
 check((r['genes'],r['clusters'],r['cell_types'],r['cluster_records'],r['available_cluster_records'],r['cell_type_records'],r['available_genes'],r['detected_genes'],r['available_but_undetected_genes'],r['detection_threshold_ntpm'])==(153,27,11,4131,4077,1683,151,150,1,1),'Report dimensions')
 check(sum(any(v>=1 for v in f.values()) for f in found.values())==150,'Detected genes')
 return g,c,e,found,r

def integrate(edges,clusters,found):
 out=[]
 for e in edges:
  a=found[e['Gene_A']];b=found[e['Gene_B']];eligible=len(a)==len(b)==len(clusters)
  x=dict(e); x.update(Context_Status='UNAVAILABLE_ENDPOINT',Detected_Clusters_A=None,Detected_Clusters_B=None,Shared_Cluster_Count=None,Shared_Cluster_IDs='',Shared_Cell_Types_From_Clusters='',Shared_Cell_Type_Count=None,Shared_Cell_Type_Labels='')
  if eligible:
   da={k for k,v in a.items() if v>=1};db={k for k,v in b.items() if v>=1};both=da&db; labels={k[0] for k in da}&{k[0] for k in db}
   status='SHARED_DETECTED_CLUSTER' if both else 'UNDETECTED_ENDPOINT' if not da or not db else 'SHARED_LABEL_ONLY' if labels else 'DISJOINT_DETECTED_LABELS'
   x.update(Context_Status=status,Detected_Clusters_A=len(da),Detected_Clusters_B=len(db),Shared_Cluster_Count=len(both),Shared_Cluster_IDs='|'.join(k for ct,k in clusters if (ct,k) in both),Shared_Cell_Types_From_Clusters='|'.join(sorted({ct for ct,k in both})),Shared_Cell_Type_Count=len(labels),Shared_Cell_Type_Labels='|'.join(sorted(labels)))
  out.append(x)
 return out

def groups(data):
 return [('ALL_200',data),('RNA_CONFIRMED_20',[x for x in data if x['RNA_Confirmed']=='1']),('RNA_ROBUST_149',[x for x in data if x['RNA_Robust_All_Sensitivities']=='1']),('PROTEIN_AGREEMENT_51',[x for x in data if x['Protein_Direction_Status']=='AGREEMENT'])]
def summarize(data,clusters):
 summary=[]; detail=[]
 for group,rr in groups(data):
  n=len(rr);eligible=[x for x in rr if x['Context_Status']!='UNAVAILABLE_ENDPOINT']; k=len(eligible);ct=Counter(x['Context_Status'] for x in rr);shared=ct['SHARED_DETECTED_CLUSTER'];labels=sum(x['Shared_Cell_Type_Count']>0 for x in eligible)
  summary.append(dict(Group=group,Frozen_Edges=n,Eligible=k,Unavailable=n-k,Shared_Cluster=shared,Shared_Label_Only=ct['SHARED_LABEL_ONLY'],Disjoint_Detected_Labels=ct['DISJOINT_DETECTED_LABELS'],Undetected_Endpoint=ct['UNDETECTED_ENDPOINT'],Shared_Cell_Type=labels,Shared_Cluster_Fraction_All=shared/n if n else None,Shared_Cluster_Fraction_Eligible=shared/k if k else None))
  for kind,items,field in [('CLUSTER',[(ct,c) for ct,c in clusters],'Shared_Cluster_IDs'),('CELL_TYPE',[(ct,ct) for ct in sorted({ct for ct,_ in clusters})],'Shared_Cell_Type_Labels')]:
   for ct,c in items:detail.append(dict(Group=group,Level=kind,Cell_Type=ct,Context_ID=c,Frozen_Edges=n,Eligible_Edges=k,Shared_Detected_Edges=sum(c in x[field].split('|') for x in eligible)))
 return summary,detail

def selftest():
 c=[('a','1'),('a','2'),('b','3')];f={'A':dict(zip(c,[1,0,0])),'B':dict(zip(c,[0,1,0])),'C':dict(zip(c,[2,0,0])),'D':dict(zip(c,[0,0,1])),'E':dict(zip(c,[0,0,0])),'F':{}}
 e=[dict(Gene_A='A',Gene_B=k,RNA_Confirmed='0',RNA_Robust_All_Sensitivities='0',Protein_Direction_Status='UNAVAILABLE_MAPPING') for k in 'BCDEF'];r=integrate(e,c,f)
 check([x['Context_Status'] for x in r]==['SHARED_LABEL_ONLY','SHARED_DETECTED_CLUSTER','DISJOINT_DETECTED_LABELS','UNDETECTED_ENDPOINT','UNAVAILABLE_ENDPOINT'],'Context test');check(r[0]['Shared_Cluster_Count']==0 and r[0]['Shared_Cell_Type_Count']==1 and r[-1]['Shared_Cluster_Count'] is None,'Missing and label test')
 s,d=summarize(r,c);check(s[0]['Eligible']==4 and s[0]['Shared_Cluster']==1 and s[0]['Shared_Cell_Type']==2,'Summary test')

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-frozen-cell-context',action='store_true');p.add_argument('--reviewed-profile-sha',required=True);a=p.parse_args();check(a.attest_frozen_cell_context and a.reviewed_profile_sha==DIGEST,'Attestation and reviewed SHA required');selftest();print('PASS: shared cluster, label-only, disjoint, undetected and unavailable tests',flush=True)
 base=PHASE/'Results'/'Step96';g,c,e,f,r=review(base,PHASE.parent);print('PASS: Step96B four output hashes, upstream lineage and all archived profiles reproduced',flush=True)
 data=integrate(e,c,f);s,d=summarize(data,c);check(len(data)==200 and [x['Frozen_Edges'] for x in s]==[200,20,149,51],'Frozen group dimensions')
 out=base/('Step96C_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True);(out/'Step96C_Design.md').write_text(DESIGN,encoding='utf-8');write=B.A.A.write_csv
 for name,val in [('Step96C_Edge_Context.csv',data),('Step96C_Context_Summary.csv',s),('Step96C_Cluster_And_Cell_Type_Counts.csv',d)]:write(out/name,val)
 report=dict(status='COMPLETE_DESCRIPTIVE_CELLULAR_CONTEXT_REVIEW_REQUIRED',genes=len(g),edges=len(data),clusters=len(c),cell_types=len({ct for ct,_ in c}),summary=s,context_counts=dict(Counter(x['Context_Status'] for x in data)),profile_archive_sha256=DIGEST,inventory_archive_sha256=B.DIGEST,script_sha256=digest(Path(__file__)),new_atlas_expression_accessed=False,correlations_computed=False,p_values_computed=False,algorithm_changed=False,output_hashes={p.name:digest(p) for p in sorted(out.iterdir())});(out/'Step96C_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');zp=base/'Step96C_Cellular_Edge_Context_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('NEXT: Step97 integrated evidence; no disease-state inference')
if __name__=='__main__':main()
