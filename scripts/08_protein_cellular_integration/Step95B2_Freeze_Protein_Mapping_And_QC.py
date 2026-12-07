"""Frozen protein mapping and complete-pair numerical QC; no correlations."""
import argparse, csv, datetime, json, zipfile, tempfile
from collections import Counter
from pathlib import Path
import numpy as np
import Step95B1_Acquire_And_Map_Protein_Data_v2 as B
A=B.A; check=B.check; sha=B.sha; rows=B.rows; digest=B.digest_file
PHASE=Path(__file__).resolve().parent.parent
NAME='Step95B1_Protein_Mapping_Review_Package.zip'
DIGEST='b2a914cd1ed0b4bfa7460b3ff5abe4197acaa143a58067bdc992848adef1c363'
MIN_PAIRS=40
DESIGN='''# Step 95B2 — Frozen protein mapping and technical QC
Keep the original 200 edges, 153 target genes, 20 RNA-confirmed edges and 149 RNA-robust edges. Accept the reviewed Step95B1 mapping only, with no rescue mapping, new targets or imputation. Recheck all local source hashes, headers, patient identifiers, row labels and HGNC assignments before parsing values. Use published gene-level TMT log2 ratios unchanged. Empty, NA and NaN tokens (case insensitive) represent missing observations; finite signed numeric values, including zero, are retained. Reject other invalid or infinite values. Only mapped target rows and frozen matched patient columns are numerically parsed. An edge requires both proteins observed in both tissues on the same patient pairs (at least 40), and nonconstant values for each of the four vectors on those exact pairs. No correlation, covariance, differential abundance or inferential tests are calculated. Keep all unavailable edges in the full denominators; the testable fraction is a separate denominator. Gene-level paired coverage is descriptive and cannot substitute for edge-level coverage. No automatic deletion of patients, no additional transformation, no algorithm changes. Freeze mapping before numeric parsing and store paired values locally only. Review archive excludes raw/normalized expression and patient-level measurements. Low proteomic coverage limits generalization; distinct study provenance is not proof of donor independence. The next evaluation must use this frozen mask and unchanged minimum of 40 complete pairs.
'''
def string_rows(a): return [{k:str(v) for k,v in x.items()} for x in a]
def review(base,root,flat=False):
 p=base/NAME;check(digest(p)==DIGEST,'Step95B1 archive hash')
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read('Step95B1_Report.json'));names=z.namelist();check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{'Step95B1_Report.json'},'Archive inventory');d={k:z.read(k) for k in r['output_hashes']}
 check(len(d)==6 and all(sha(d[k])==v for k,v in r['output_hashes'].items()),'Output hashes')
 check(r['script_sha256']==digest(Path(B.__file__)) and r['preflight_sha256']==B.DIGEST and r['hgnc_snapshot_sha256']==B.SNAP,'Source lineage')
 check(r['status']=='PROTEIN_MAPPING_REVIEW_REQUIRED_NO_CORRELATIONS' and r['clinical_ids_verified'] and not any(r[k] for k in ('mapping_frozen','numeric_protein_values_parsed','protein_correlations_computed','algorithm_changed')),'Prior gate')
 _,edges,genes,headers,sources,hg=B.review(base,root,flat=flat)
 m=rows(d['Step95B1_Gene_Mapping_REVIEW_ONLY.csv']);pp=rows(d['Step95B1_Patient_Pairs.csv']);u=rows(d['Step95B1_Unmatched_Samples.csv']);manifest=rows(d['Step95B1_Source_Manifest.csv'])
 p2,u2=B.pairs(headers,headers['TUMOR'][1:]);check(pp==string_rows(p2) and u==string_rows(u2),'Patient pair table')
 check([x['Gene'] for x in m]==genes and len(genes)==153,'Gene inventory')
 hgids={x['symbol']:x for x in hg if x['status']=='Approved'}
 for x in m:
  g=x['Gene'];check(x['HGNC_ID']==hgids[g]['hgnc_id'] and x['Entrez_ID']==hgids[g]['entrez_id'],'Stable identity '+g)
  if x['Status']=='SUPPORTED':check(x['Tumor_Row_Count']==x['Normal_Row_Count']=='1' and x['Tumor_Labels']==x['Normal_Labels']==g and all(1<=int(x[k])<=10316 for k in ('Tumor_Row','Normal_Row')),'Supported mapping '+g)
  else:check(x['Status']=='UNAVAILABLE_IN_ONE_OR_BOTH' and x['Tumor_Row_Count']==x['Normal_Row_Count']=='0' and all(not x[k] for k in ('Tumor_Row','Normal_Row','Tumor_Labels','Normal_Labels')),'Unavailable mapping '+g)
 supported={x['Gene'] for x in m if x['Status']=='SUPPORTED'};check(len(supported)==112 and len(m)-len(supported)==41,'Mapping counts')
 for k in ('Tumor_Row','Normal_Row'):check(len({x[k] for x in m if x['Status']=='SUPPORTED'})==112,'Duplicate mapped row')
 cov=[dict(Discovery_Rank=e['Discovery_Rank'],Gene_A=e['Gene_A'],Gene_B=e['Gene_B'],RNA_Confirmed=e['RNA_Confirmed'],RNA_Robust_All_Sensitivities=e['RNA_Robust_All_Sensitivities'],Identity_Eligible=int(e['Gene_A'] in supported and e['Gene_B'] in supported)) for e in edges]
 check(rows(d['Step95B1_Identity_Edge_Coverage.csv'])==string_rows(cov),'Coverage identities')
 check((sum(x['Identity_Eligible'] for x in cov),sum(x['Identity_Eligible']*x['RNA_Confirmed'] for x in cov),sum(x['Identity_Eligible']*x['RNA_Robust_All_Sensitivities'] for x in cov))==(70,4,48),'Coverage counts')
 src={x['Source']:x for x in sources};check(len(manifest)==3 and {x['Source'] for x in manifest}==set(src),'Manifest source inventory')
 for x in manifest:
  k=x['Source'];check(x['URL']==src[k]['URL'] and x['Final_URL']==src[k]['Final_URL'] and int(x['Rows'])==int(x['Unique_Labels'])==(111 if k=='CLINICAL' else 10316),'Manifest lineage '+k)
 return d,edges,genes,headers,hg,m,pp,manifest

def local_path(phase,x):
 p=(phase/Path(x['Local_Path'].replace('\\','/'))).resolve();check(p.is_relative_to((phase/'Data'/'CPTAC_LUAD').resolve()),'Invalid source path');check(p.is_file() and p.stat().st_size==int(x['Bytes']) and digest(p)==x['SHA256'],'Local source hash '+x['Source']);return p

def parse_value(token):
 s=token.strip()
 if s.lower() in ('','na','nan'):return np.nan
 try:v=float(s)
 except ValueError as exc:raise ValueError('Unrecognized protein numeric token; review required') from exc
 check(np.isfinite(v),'Nonfinite numeric token; review required');return v

def read_matrix(p,header,m,pp,kind):
 key='Tumor' if kind=='TUMOR' else 'Normal';ix=[int(x[key+'_Column']) for x in pp];check(len(ix)==len(set(ix)) and all(header[i]==x['Patient_ID'] for i,x in zip(ix,pp)),'Pair column alignment')
 selected={int(x[key+'_Row']):(i,x[key+'_Labels']) for i,x in enumerate(m) if x['Status']=='SUPPORTED'};arr=np.full((len(m),len(pp)),np.nan);seen=set()
 with p.open('r',encoding='utf-8-sig',newline='') as f:
  rd=csv.reader(f,delimiter='\t');check(next(rd)==header,'Matrix header')
  for j,row in enumerate(rd,1):
   check(len(row)==len(header),'Matrix row width')
   if j in selected:
    i,label=selected[j];check(row[0]==label,'Protein row label');arr[i,:]=[parse_value(row[k]) for k in ix];seen.add(j)
 check(seen==set(selected),'Missing target rows');return arr

def nonconstant(x):return len(x)>=2 and bool(np.any(x!=x[0]))
def assess(edges,m,t,n):
 check(t.shape==n.shape and t.shape[0]==len(m),'Matrix shape');index={x['Gene']:i for i,x in enumerate(m)};supported={x['Gene'] for x in m if x['Status']=='SUPPORTED'};geneqc=[];out=[]
 for i,x in enumerate(m):
  a,b=t[i],n[i];mask=np.isfinite(a)&np.isfinite(b);geneqc.append(dict(Gene=x['Gene'],Mapping_Status=x['Status'],Tumor_Observed=int(np.isfinite(a).sum()),Normal_Observed=int(np.isfinite(b).sum()),Both_Tissues_Observed=int(mask.sum()),Tumor_Nonconstant=int(nonconstant(a[mask])),Normal_Nonconstant=int(nonconstant(b[mask]))))
 for e in edges:
  g,h=e['Gene_A'],e['Gene_B'];i,j=index[g],index[h];v=[t[i],t[j],n[i],n[j]];mask=np.logical_and.reduce([np.isfinite(a) for a in v]);count=int(mask.sum());ident=g in supported and h in supported
  flags=[int(nonconstant(a[mask])) for a in v];status='UNAVAILABLE_MAPPING' if not ident else ('INSUFFICIENT_COMPLETE_PAIRS' if count<MIN_PAIRS else ('CONSTANT_ON_COMPLETE_PAIRS' if not all(flags) else 'ELIGIBLE'))
  out.append(dict(**e,Identity_Eligible=int(ident),Complete_Pairs=count,Tumor_A_Nonconstant=flags[0],Tumor_B_Nonconstant=flags[1],Normal_A_Nonconstant=flags[2],Normal_B_Nonconstant=flags[3],QC_Status=status))
 return geneqc,out

def summary(qc):
 out=[]
 for label,subset in [('ALL_200',qc),('RNA_CONFIRMED_20',[e for e in qc if int(e['RNA_Confirmed'])]),('RNA_ROBUST_149',[e for e in qc if int(e['RNA_Robust_All_Sensitivities'])])]:
  c=Counter(x['QC_Status'] for x in subset);out.append(dict(Group=label,Frozen_Edges=len(subset),Identity_Eligible=sum(x['Identity_Eligible'] for x in subset),Eligible=c['ELIGIBLE'],Unavailable_Mapping=c['UNAVAILABLE_MAPPING'],Insufficient_Pairs=c['INSUFFICIENT_COMPLETE_PAIRS'],Constant=c['CONSTANT_ON_COMPLETE_PAIRS'],Eligible_Fraction=c['ELIGIBLE']/len(subset)))
 return out

def selftest():
 for x in ('','NA','NaN',' na '):check(np.isnan(parse_value(x)),'Missing token')
 for x in ('bad','inf','-Inf','NULL'):
  try:parse_value(x);raise AssertionError('Invalid numeric token accepted')
  except ValueError:pass
 check(parse_value('0')==0 and parse_value('-1.2')==-1.2,'Signed value parsing')
 m=[dict(Gene=g,Status='SUPPORTED' if g!='D' else 'UNAVAILABLE_IN_ONE_OR_BOTH',Tumor_Row=str(i+1),Tumor_Labels=g) for i,g in enumerate('ABCDE')];pp=[dict(Patient_ID='P2',Tumor_Column='2'),dict(Patient_ID='P1',Tumor_Column='1')]
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)/'m.tsv';p.write_text('GeneSymbol\tP1\tP2\nA\t-1\t0\nB\tNA\t2\nC\t3\t4\nD\tNOT_PARSED\tNOT_PARSED\nE\t5\t6\n',encoding='utf-8');z=read_matrix(p,['GeneSymbol','P1','P2'],m,pp,'TUMOR');check(z[0].tolist()==[0.,-1.] and np.isnan(z[1,1]) and np.isnan(z[3]).all(),'Pair reorder and missingness')
 t=np.tile(np.arange(101,dtype=float),(5,1));n=t.copy();t[1,:62]=np.nan;n[2,:]=0;t[3,:]=n[3,:]=np.nan;n[4,0:61]=np.nan
 edges=[dict(Gene_A='A',Gene_B=g,RNA_Confirmed=1,RNA_Robust_All_Sensitivities=1) for g in 'BCDE'];_,q=assess(edges,m,t,n);check([x['QC_Status'] for x in q]==['INSUFFICIENT_COMPLETE_PAIRS','CONSTANT_ON_COMPLETE_PAIRS','UNAVAILABLE_MAPPING','ELIGIBLE'] and q[-1]['Complete_Pairs']==40,'Edge QC threshold and constant checks')
 n[4,:]=np.arange(101);t[0,:35]=np.nan;n[4,35:70]=np.nan;_,q=assess(edges,m,t,n);check(q[-1]['Complete_Pairs']==31,'Joint pair mask test')

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--attest-no-protein-correlations',action='store_true');ap.add_argument('--reviewed-mapping-sha',required=True);a=ap.parse_args();check(a.attest_no_protein_correlations and a.reviewed_mapping_sha==DIGEST,'Review hash and attestation required');selftest();print('PASS: missing tokens, signed values, patient order, exact complete-pair threshold, constant and joint missingness tests',flush=True)
 base=PHASE/'Results'/'Step95';d,edges,genes,headers,hg,m,pp,manifest=review(base,PHASE.parent);paths={x['Source']:local_path(PHASE,x) for x in manifest}
 clinical=B.clinical_patient_labels(paths['CLINICAL'],headers['CLINICAL']);p2,u2=B.pairs(headers,clinical);check(string_rows(p2)==pp,'Local clinical pairing')
 labels={k:B.inventory(paths[k],headers[k]) for k in ('TUMOR','NORMAL')};check(all(len(v)==len(set(v))==10316 for v in labels.values()),'Local protein rows');check(string_rows(B.map_genes(genes,hg,labels['TUMOR'],labels['NORMAL']))==m,'Local HGNC mapping differs')
 print('PASS: archive lineage, local source hashes, clinical pairing and exact protein mapping',flush=True)
 out=base/('Step95B2_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
 frozen=out/'Step95B2_Frozen_Mapping.csv';frozen.write_bytes(d['Step95B1_Gene_Mapping_REVIEW_ONLY.csv']);(out/'Step95B2_Paired_Sample_Order.csv').write_bytes(d['Step95B1_Patient_Pairs.csv']);(out/'Step95B2_Design.md').write_text(DESIGN,encoding='utf-8');print('MAPPING FROZEN:',digest(frozen),flush=True)
 t=read_matrix(paths['TUMOR'],headers['TUMOR'],m,pp,'TUMOR');n=read_matrix(paths['NORMAL'],headers['NORMAL'],m,pp,'NORMAL');gqc,eqc=assess(edges,m,t,n);ss=summary(eqc)
 for name,data in [('Step95B2_Gene_QC.csv',gqc),('Step95B2_Edge_QC.csv',eqc),('Step95B2_Coverage_Summary.csv',ss)]:A.write_csv(out/name,data)
 matrix=out/'CPTAC_LUAD_Protein_Expression_LOCAL_ONLY.npz';np.savez_compressed(matrix,genes=np.array(genes,dtype=str),patient_ids=np.array([x['Patient_ID'] for x in pp],dtype=str),tumor=t,normal=n)
 rep=dict(status='COMPLETE_PROTEIN_TECHNICAL_QC_REVIEW_REQUIRED',pairs=len(pp),genes=len(genes),supported_genes=112,frozen_edges=len(edges),minimum_complete_pairs=MIN_PAIRS,coverage_summary=ss,edge_qc_counts=dict(Counter(x['QC_Status'] for x in eqc)),mapping_archive_sha256=DIGEST,frozen_mapping_sha256=digest(frozen),local_matrix_path=str(matrix.relative_to(PHASE)),local_matrix_sha256=digest(matrix),source_hashes={x['Source']:x['SHA256'] for x in manifest},script_sha256=digest(Path(__file__)),numpy_version=np.__version__,mapping_frozen=True,numeric_protein_values_parsed=True,protein_correlations_computed=False,algorithm_changed=False,expression_values_exported=False,output_hashes={p.name:digest(p) for p in sorted(out.iterdir()) if p!=matrix})
 report=out/'Step95B2_Report.json';report.write_text(json.dumps(rep,indent=2),encoding='utf-8');zp=base/'Step95B2_Protein_QC_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for name in sorted(rep['output_hashes']):z.write(out/name,name)
  z.write(report,report.name)
 print(json.dumps(rep,indent=2));print('UPLOAD:',zp);print('STOP: numerical QC review before protein correlation evaluation')
if __name__=='__main__':main()
