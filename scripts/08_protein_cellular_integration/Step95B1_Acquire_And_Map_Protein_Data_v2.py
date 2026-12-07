"""CPTAC acquisition, patient-ID and gene-label inventory only; no protein numeric parsing."""
import argparse, csv, datetime, hashlib, io, json, re, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import Step95A_Freeze_Protein_Validation_And_Preflight as A

PHASE=Path(__file__).resolve().parent.parent
NAME='Step95A_Protein_Preflight_Review_Package.zip'
DIGEST='2234c14c22c944674dfb14940045d66581a8ae4aca281d7390f1c8a17743647f'
HG='Step85C3_Mapping_Review_Package.zip'
HG_SHA='f275a46ae26681fdadf833f7d3d3338d79db9106bb9a21705a3f73bf50415510'
SNAP='e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526'
check=A.check; sha=A.sha; rows=A.rows
DESIGN='''# Step 95B1 — CPTAC technical inventory
Frozen Step95A scope unchanged. Use LinkedOmics published gene-level TMT log2 ratios, separate tumor and adjacent normal matrices. Gillette et al. (Cell 2020, DOI 10.1016/j.cell.2020.06.013; PMID 32649874) report 110 tumors and 101 patient-matched adjacent normals. The LinkedOmics CPTAC-LUAD catalog reports identical sample counts. Verify exact unique matrix participant identifiers against the clinical sample identifiers; no fuzzy pairing or positional matching. This supports patient-level pairing within the deposited matrices, not absolute donor independence from other cohorts. References: https://pubmed.ncbi.nlm.nih.gov/32649874/ ; https://linkedomics.org/data_download/CPTAC-LUAD/ ; https://proteomic.datacommons.cancer.gov/pdc/study/PDC000153 .
Mapping rule before numeric values: use the frozen HGNC snapshot; current approved symbols take precedence globally. A previous symbol is eligible only if it resolves to exactly one approved identity and is not an approved symbol of another gene. Alias-only matches are not accepted. Require exactly one row assigned to the target in each condition; duplicate or multiple rows are unavailable pending explicit review. No averaging or choosing by expression. The two conditions may use different historical names if they resolve to the same approved identity. Report all 153 targets and retain all 200 edges. Label inventory alone does not establish quantitative coverage or peptide specificity. The clinical TSI contains a single first data row named data_type with field-type declarations (ORD/BIN/CAT/CON). Verify its entire content and exclude exactly that row before requiring 110 unique clinical IDs equal to tumor IDs. Raw clinical row count remains in manifest. No numeric protein values parsed, no correlation or algorithm changes. Next step after mapping review: edge-specific complete-pair QC with minimum 40 and nonconstant values in both tissues; no imputation or additional transformation. No clinical characteristics or protein values exported. Source URLs and local hashes retained. Source provenance does not rule out donor overlap or batch effects.
'''
def digest_file(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def review(base,root,flat=False):
 p=base/NAME;check(digest_file(p)==DIGEST,'Step95A archive hash mismatch')
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read('Step95A_Report.json'));check(len(z.namelist())==len(set(z.namelist())) and set(z.namelist())==set(r['output_hashes'])|{'Step95A_Report.json'},'Step95A inventory');d={k:z.read(k) for k in r['output_hashes']}
 check(all(sha(d[k])==v for k,v in r['output_hashes'].items()),'Step95A output hash mismatch')
 check(r['script_sha256']==digest_file(Path(A.__file__)) and r['source_archive_hashes']=={k:v[1] for k,v in A.LOCKS.items()},'Step95A lineage mismatch')
 check(not r['numeric_protein_values_parsed'] and not r['protein_correlations_computed'] and not r['algorithm_changed'],'Step95A gate')
 prev,pr=A.load(root,flat=flat);edges,genes=A.freeze(prev,pr)
 check(rows(d['Step95A_Frozen_Protein_Edges.csv'])==[{k:str(v) for k,v in e.items()} for e in edges] and rows(d['Step95A_Frozen_Protein_Genes.csv'])==genes,'Target freeze mismatch')
 headers=json.loads(d['Step95A_Headers.json']);urls=A.catalog_links(d['CPTAC_Catalog.html'].decode('utf-8'),A.CATALOG)
 sources=rows(d['Step95A_Source_Preflight.csv']);check(len(sources)==3 and {x['Source'] for x in sources}==set(urls)==set(headers),'Sources mismatch')
 for x in sources:check(x['Status']=='HEADER_READ' and x['URL']==urls[x['Source']][0] and int(x['Header_Columns'])==len(headers[x['Source']]),'Source header lineage')
 gp=(root if flat else root/'phase 11'/'Results'/'Step85C3')/HG;check(digest_file(gp)==HG_SHA,'HGNC archive mismatch')
 with zipfile.ZipFile(gp) as z:b=z.read('Raw/hgnc_complete_set.txt')
 check(sha(b)==SNAP,'HGNC snapshot mismatch');hg=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t'))
 return d,edges,[x['Gene'] for x in genes],headers,sources,hg

CLINICAL_TYPES=['data_type','ORD','BIN','CAT','CON','BIN','BIN','CAT','BIN','BIN','BIN','BIN','BIN','BIN','BIN','CAT','CAT']

def clinical_patient_labels(path,expected):
 raw=inventory(path,expected)
 with path.open('r',encoding='utf-8-sig',newline='') as f:
  rd=csv.reader(f,delimiter='\t');next(rd)
  check(next(rd,None)==CLINICAL_TYPES,'Clinical data_type metadata row changed; review required')
 check(len(raw)==111 and raw[0]=='data_type' and raw.count('data_type')==1,'Unexpected clinical metadata row count or location')
 return raw[1:]

def pairs(headers,clinical):
 t=headers['TUMOR'];n=headers['NORMAL'];c=headers['CLINICAL'];check(t[0]==n[0]=='GeneSymbol' and c[0]=='Sample.ID','Header schema changed')
 t=t[1:];n=n[1:];check(len(t)==len(set(t))==110 and len(n)==len(set(n))==101 and all(t) and all(n),'Invalid matrix sample identifiers')
 check(len(clinical)==len(set(clinical))==110 and set(clinical)==set(t),'Clinical IDs differ from tumor IDs; review required')
 check(set(n)<=set(t),'Unmatched normal sample; review required')
 ti={g:i for i,g in enumerate(t,1)};ni={g:i for i,g in enumerate(n,1)}
 out=[dict(Pair_Index=i,Patient_ID=g,Tumor_Column=ti[g],Normal_Column=ni[g],Clinical_ID=g) for i,g in enumerate(n,1)]
 return out,[dict(Patient_ID=g,Condition='Tumor',Reason='NO_MATCHED_NORMAL') for g in t if g not in ni]

def inventory(path,expected):
 # Inspect only first field and structural row width; never convert protein values.
 labels=[]
 with path.open('r',encoding='utf-8-sig',newline='') as f:
  rd=csv.reader(f,delimiter='\t');check(next(rd)==expected,'Downloaded header differs: '+path.name)
  for row in rd:
   check(len(row)==len(expected) and row[0] and row[0]==row[0].strip(),'Invalid row shape or label: '+path.name)
   labels.append(row[0])
 return labels

def map_genes(genes,hg,t,n):
 approved={};prev=defaultdict(set);alias=defaultdict(set)
 for x in hg:
  if x['status']!='Approved':continue
  s=x['symbol'];check(s not in approved,'Duplicate approved symbol');approved[s]=x
  for k in x['prev_symbol'].split('|'):
   if k:prev[k].add(s)
  for k in x['alias_symbol'].split('|'):
   if k:alias[k].add(s)
 def assigned(labels):
  out=defaultdict(list)
  for i,s in enumerate(labels,1):
   if s in approved:g=s
   elif len(prev[s])==1 and alias[s]<=prev[s]:g=next(iter(prev[s]))
   else:continue
   out[g].append((i,s))
  return out
 a,b=assigned(t),assigned(n);out=[]
 for g in genes:
  check(g in approved,'Frozen gene not approved in snapshot: '+g);x=approved[g];aa=a[g];bb=b[g];status='SUPPORTED' if len(aa)==len(bb)==1 else ('AMBIGUOUS_ROWS' if max(len(aa),len(bb))>1 else 'UNAVAILABLE_IN_ONE_OR_BOTH')
  out.append(dict(Gene=g,HGNC_ID=x['hgnc_id'],Entrez_ID=x['entrez_id'],Tumor_Row_Count=len(aa),Normal_Row_Count=len(bb),Tumor_Labels='|'.join(s for _,s in aa),Normal_Labels='|'.join(s for _,s in bb),Tumor_Row=aa[0][0] if len(aa)==1 else '',Normal_Row=bb[0][0] if len(bb)==1 else '',Status=status))
 return out

def acquire(source,folder,expected):
 kind=source['Source'];p=folder/(kind+'.tsv');part=p.with_suffix('.part');# new acquisition, no unverified reuse
 with A.request(source['URL']) as res,part.open('wb') as f:
  final=res.geturl();check(final==source['Final_URL'],'Source redirect changed: '+kind);total=0
  for b in iter(lambda:res.read(1024*1024),b''):
   total+=len(b);check(total<=100_000_000,'Source unexpectedly large');f.write(b)
  cl=res.headers.get('Content-Length');check(not cl or int(cl)==total,'Incomplete download')
 labels=inventory(part,expected);part.replace(p)
 return labels,dict(Source=kind,URL=source['URL'],Final_URL=final,Local_Path=str(p.relative_to(PHASE)),Bytes=p.stat().st_size,SHA256=digest_file(p),Rows=len(labels),Unique_Labels=len(set(labels)))

def reuse(source,folder,expected):
 kind=source['Source'];p=folder/(kind+'.tsv')
 check(p.is_file() and 0<p.stat().st_size<=100_000_000,'Missing or invalid local source: '+str(p))
 labels=inventory(p,expected)
 return labels,dict(Source=kind,URL=source['URL'],Final_URL=source['Final_URL'],Local_Path=str(p.relative_to(PHASE)),Bytes=p.stat().st_size,SHA256=digest_file(p),Rows=len(labels),Unique_Labels=len(set(labels)))

def selftest():
 import tempfile
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)/'test';p.write_text('GeneSymbol\tP1\nABC\tNOT_PARSED\nABC\tNA\n',encoding='utf-8');check(inventory(p,['GeneSymbol','P1'])==['ABC','ABC'],'Identity-only inventory')
  p.write_text('GeneSymbol\tP1\nABC\n');
  try:inventory(p,['GeneSymbol','P1']);raise AssertionError('Ragged row accepted')
  except ValueError:pass
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)/'clinical.tsv';header=['Sample.ID']+['field'+str(i) for i in range(16)]
  records=[CLINICAL_TYPES]+[['P'+str(i)]+['NA']*16 for i in range(110)]
  def write_clinical(records):
   with p.open('w',encoding='utf-8',newline='') as f:csv.writer(f,delimiter='\t').writerows([header]+records)
  write_clinical(records);check(clinical_patient_labels(p,header)==['P'+str(i) for i in range(110)],'Clinical metadata test')
  for bad in [records[1:], [records[1],records[0]]+records[2:], [CLINICAL_TYPES[:-1]+['BAD']]+records[1:], records+[CLINICAL_TYPES]]:
   write_clinical(bad)
   try:clinical_patient_labels(p,header);raise AssertionError('Invalid clinical metadata accepted')
   except ValueError:pass
 h=[dict(symbol=g,status='Approved',prev_symbol=pr,alias_symbol=al,hgnc_id='HGNC:'+str(i),entrez_id=str(i)) for i,(g,pr,al) in enumerate([('A','OLD|AMB',''),('B','AMB','OLD2'),('C','OLD2','')],1)]
 rr=map_genes(['A','B','C'],h,['OLD','B','OLD2'],['A','B','C']);check([x['Status'] for x in rr]==['SUPPORTED','SUPPORTED','UNAVAILABLE_IN_ONE_OR_BOTH'],'Historical ambiguity test')
 rr=map_genes(['A'],h,['A','OLD'],['A']);check(rr[0]['Status']=='AMBIGUOUS_ROWS','Multiple mapped rows test')
 t=['P'+str(i) for i in range(110)];n=t[9:][::-1];hh={'TUMOR':['GeneSymbol']+t,'NORMAL':['GeneSymbol']+n,'CLINICAL':['Sample.ID']};pp,uu=pairs(hh,t[::-1]);check(len(pp)==101 and pp[0]['Tumor_Column']==110 and len(uu)==9,'Pair order test')
 try:pairs(hh,t[:-1]+[t[0]]);raise AssertionError('Duplicate clinical accepted')
 except ValueError:pass

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--attest-no-protein-outcomes',action='store_true');ap.add_argument('--reviewed-preflight-sha',required=True);ap.add_argument('--reuse-existing',action='store_true');a=ap.parse_args();check(a.attest_no_protein_outcomes and a.reviewed_preflight_sha==DIGEST,'Required review attestation/hash');selftest();print('PASS: identity-only inventory, historical ambiguity, duplicate mapping, clinical pairing tests',flush=True)
 base=PHASE/'Results'/'Step95';d,edges,genes,headers,sources,hg=review(base,PHASE.parent);print('PASS: Step95A and four upstream archive hashes, target freeze, source headers and HGNC snapshot',flush=True)
 stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out=base/('Step95B1_Run_'+stamp);out.mkdir(parents=True);source_root=PHASE/'Data'/'CPTAC_LUAD'
 if a.reuse_existing:
  candidates=[p for p in source_root.glob('Original_LOCAL_ONLY_*') if p.is_dir() and all((p/(k+'.tsv')).is_file() for k in ('CLINICAL','TUMOR','NORMAL'))]
  check(len(candidates)==1,'Expected exactly one complete previous download directory; rerun without --reuse-existing to acquire fresh sources')
  folder=candidates[0]
 else:
  folder=source_root/('Original_LOCAL_ONLY_'+stamp);folder.mkdir(parents=True)
 (out/'Step95B1_Design.md').write_text(DESIGN,encoding='utf-8');labels={};manifest=[];src={x['Source']:x for x in sources}
 for k in ('CLINICAL','TUMOR','NORMAL'):
  labels[k],m=(reuse if a.reuse_existing else acquire)(src[k],folder,headers[k]);manifest.append(m);print('REUSED/INVENTORIED' if a.reuse_existing else 'ACQUIRED',k,m['Rows'],'rows;',m['Unique_Labels'],'unique labels',flush=True)
 labels['CLINICAL']=clinical_patient_labels(folder/'CLINICAL.tsv',headers['CLINICAL']);print('PASS: exact data_type row verified and excluded; 110 clinical patient records',flush=True)
 (out/'Step95B1_Design.md').write_text(DESIGN+('\nSource reuse: completed files from prior failed execution were re-inventoried and newly hashed. No persisted prior hashes exist; byte identity to earlier remote responses is not independently established.\n' if a.reuse_existing else '\nFresh acquisition.\n'),encoding='utf-8')
 pp,uu=pairs(headers,labels['CLINICAL']);check(len(labels['TUMOR'])==len(labels['NORMAL'])==10316,'Reported protein row count differs; review required')
 mapping=map_genes(genes,hg,labels['TUMOR'],labels['NORMAL']);supported={x['Gene'] for x in mapping if x['Status']=='SUPPORTED'}
 cov=[dict(Discovery_Rank=e['Discovery_Rank'],Gene_A=e['Gene_A'],Gene_B=e['Gene_B'],RNA_Confirmed=e['RNA_Confirmed'],RNA_Robust_All_Sensitivities=e['RNA_Robust_All_Sensitivities'],Identity_Eligible=int(e['Gene_A'] in supported and e['Gene_B'] in supported)) for e in edges]
 for name,data in [('Step95B1_Patient_Pairs.csv',pp),('Step95B1_Unmatched_Samples.csv',uu),('Step95B1_Source_Manifest.csv',manifest),('Step95B1_Gene_Mapping_REVIEW_ONLY.csv',mapping),('Step95B1_Identity_Edge_Coverage.csv',cov)]:A.write_csv(out/name,data)
 rep=dict(status='PROTEIN_MAPPING_REVIEW_REQUIRED_NO_CORRELATIONS',pairs=len(pp),unmatched_tumors=len(uu),clinical_ids_verified=True,clinical_raw_rows=111,clinical_metadata_rows_excluded=1,clinical_patient_rows=110,reused_existing_sources=a.reuse_existing,prior_download_hashes_available=False,protein_rows={k:len(labels[k]) for k in ('TUMOR','NORMAL')},mapping_status_counts=dict(Counter(x['Status'] for x in mapping)),identity_eligible_edges=sum(x['Identity_Eligible'] for x in cov),identity_eligible_confirmed_edges=sum(x['Identity_Eligible']*x['RNA_Confirmed'] for x in cov),identity_eligible_robust_edges=sum(x['Identity_Eligible']*x['RNA_Robust_All_Sensitivities'] for x in cov),preflight_sha256=DIGEST,hgnc_snapshot_sha256=SNAP,script_sha256=digest_file(Path(__file__)),mapping_frozen=False,numeric_protein_values_parsed=False,protein_correlations_computed=False,algorithm_changed=False,output_hashes={p.name:digest_file(p) for p in sorted(out.iterdir())})
 (out/'Step95B1_Report.json').write_text(json.dumps(rep,indent=2),encoding='utf-8');zp=base/'Step95B1_Protein_Mapping_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 print(json.dumps(rep,indent=2));print('UPLOAD:',zp);print('STOP: mapping review before numeric QC')
if __name__=='__main__':main()
