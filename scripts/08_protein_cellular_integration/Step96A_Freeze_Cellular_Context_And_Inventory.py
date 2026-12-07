"""Freeze reference-lung cellular context; inventory HPA v23.0 identities only."""
import argparse, csv, datetime, io, json, zipfile, re, shutil
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
import Step95C_Evaluate_Protein_Differential_Correlations as C
A=C.A; check=C.check; sha=C.sha; digest=C.digest; rows=C.rows
PHASE=Path(__file__).resolve().parent.parent
NAME='Step95C_Protein_Evaluation_Review_Package.zip'
DIGEST='d7f0ebc72d8ff3d0d2373e31ceb013430274e540edda8b390ab39d8f73353576'
URL='https://v23.proteinatlas.org/download/rna_single_cell_type_tissue.tsv.zip'
META='https://v23.proteinatlas.org/download/rna_single_cell_cluster_description.tsv.zip'
FIELDS={'Gene','Gene name','Tissue','Cell type','Cluster','Read count','nTPM'}
DESIGN='''# Step 96A — Cellular context protocol, before atlas expression inspection
Use versioned Human Protein Atlas v23.0 tissue-cluster RNA reference: https://v23.proteinatlas.org/about/download (section 11). Reference lung only (Tissue exactly lung, ignoring case and outer whitespace); retain every annotated lung cluster, with original cell-type and cluster labels. This is a reference tissue context analysis, not a patient-paired LUAD scRNA-seq analysis. The expression unit is the published cluster-level nTPM, not per-cell counts or patient pseudobulk. Use the same frozen 153 genes, 200 discovery edges, 20 RNA-confirmed and 149 RNA-robust subgroup flags. Preserve protein availability/agreement labels as annotations, not filters. Use stable Ensembl gene identifiers from the existing frozen HGNC snapshot, unique approved identities; do not rescue absent IDs with fuzzy symbol matches. Flag differing atlas symbols for review before numerical profiling. No zero imputation for absent gene-cluster rows. All reference-lung clusters retained; no selecting a cell type based on target expression. Freeze the following descriptive profiling rule before numeric atlas values: report nTPM for each gene/cluster, all tied maxima when positive, reference-detected clusters at nTPM >=1 (operational threshold, not a significance threshold), and shared detected clusters for each frozen edge. For each gene and cell-type label report maximum cluster nTPM (not a donor-weighted mean); report cluster-level results as primary reference context and label-level summaries as secondary. Compare endpoints' profiles descriptively; no statistical inference on cluster aggregates, no treating clusters as independent donors, no direct cell-cell interaction, no within-cell coexpression or tumor-normal rewiring claims. Reference expression cannot resolve tumor purity or cell-composition confounding. This is post-RNA/protein contextual annotation, not independent outcome confirmation. No changes to the frozen algorithm. This step inventories only gene identities, tissue, cluster and cell labels; no numeric expression values parsed or exported. Download and hash source and cluster metadata; archive only metadata and identity inventory. Actual LUAD cell-state validation would require an appropriate disease-specific donor-aware dataset, separate protocol and QC.
'''
def review(base,root,flat=False):
 r,d,e,g,h,m,pp,manifest,eq,gq=C.review(base,root,flat=flat)
 p=base/NAME;check(digest(p)==DIGEST,'Step95C archive hash')
 with zipfile.ZipFile(p) as z:
  a=json.loads(z.read('Step95C_Report.json')); names=z.namelist();check(len(names)==len(set(names)) and set(names)==set(a['output_hashes'])|{'Step95C_Report.json'},'Step95C inventory');b={k:z.read(k) for k in a['output_hashes']}
 check(len(b)==4 and all(sha(b[k])==v for k,v in a['output_hashes'].items()),'Step95C output hashes')
 check(a['script_sha256']==digest(Path(C.__file__)) and a['qc_archive_sha256']==C.DIGEST and a['mapping_archive_sha256']==C.Q.DIGEST and a['local_matrix_sha256']==r['local_matrix_sha256'] and a['source_hashes']==r['source_hashes'],'Step95C lineage')
 check(a['status']=='COMPLETE_DESCRIPTIVE_PROTEIN_EVALUATION_REVIEW_REQUIRED' and a['protein_correlations_computed'] and not any(a[k] for k in ('p_values_computed','algorithm_changed','expression_values_exported')),'Protein decision gate')
 x=rows(b['Step95C_Protein_Edge_Results.csv']);check(len(x)==len(eq)==200,'Protein edge count')
 check(rows(b['Step95C_RNA_Confirmed_Edges.csv'])==[y for y in x if int(y['RNA_Confirmed'])],'Confirmed subset')
 for q,y in zip(eq,x):
  check(all(y[k]==v for k,v in q.items()),'Protein frozen identity')
  keys=('Protein_Tumor_r','Protein_Normal_r','Protein_Delta_r','Protein_Aligned_Delta')
  if q['QC_Status']=='ELIGIBLE':
   rt,rn,delta,al=[float(y[k]) for k in keys];check(-1<=rt<=1 and -1<=rn<=1 and abs(rt-rn-delta)<1e-12 and abs(int(y['Discovery_Sign'])*delta-al)<1e-12,'Protein arithmetic')
   check(y['Protein_Direction_Status']==('AGREEMENT' if al>0 else 'OPPOSITE' if al<0 else 'ZERO'),'Protein direction');y['Protein_Aligned_Delta']=al
  else:check(all(y[k]=='' for k in keys) and y['Protein_Direction_Status']==q['QC_Status'],'Unavailable edge accounting')
 ss=C.summarize(x);check(ss==a['summary'] and C.Q.string_rows(ss)==rows(b['Step95C_Protein_Summary.csv']),'Protein summary')
 check((a['pairs'],a['genes'],a['frozen_edges'],a['eligible_edges'])==(101,153,200,68),'Protein dimensions')
 # Recover existing, hashed HGNC reference; never query a mutable symbol service.
 B=C.Q.B if hasattr(C.Q,'B') else None
 gp=(root if flat else root/'phase 11'/'Results'/'Step85C3')/'Step85C3_Mapping_Review_Package.zip'
 check(digest(gp)=='f275a46ae26681fdadf833f7d3d3338d79db9106bb9a21705a3f73bf50415510','HGNC archive')
 with zipfile.ZipFile(gp) as z: raw=z.read('Raw/hgnc_complete_set.txt')
 check(sha(raw)=='e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526','HGNC snapshot')
 hg=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t')); approved={v['symbol']:v for v in hg if v['status']=='Approved'}
 targets=[]
 for k in g:
  v=approved[k];en=v['ensembl_gene_id'];check(re.fullmatch(r'ENSG\d{11}',en),'Ensembl ID '+k)
  targets.append(dict(Gene=k,HGNC_ID=v['hgnc_id'],Entrez_ID=v['entrez_id'],Ensembl_ID=en,Previous_Symbols=v['prev_symbol']))
 check(len({v['Ensembl_ID'] for v in targets})==153,'Unique target Ensembl IDs')
 return targets,x

def acquire(url,path):
 # Download atomically; reuse only a complete local ZIP with a persisted matching digest.
 ledger=path.with_suffix(path.suffix+'.sha256')
 if path.is_file() and ledger.is_file() and digest(path)==ledger.read_text().strip():
  return dict(URL=url,Final_URL='REUSED_HASHED_SOURCE',File=path.name,Bytes=path.stat().st_size,SHA256=digest(path))
 temp=path.with_suffix(path.suffix+'.part')
 with urlopen(Request(url,headers={'User-Agent':'LUAD-reference-context/1.0','Accept-Encoding':'identity'}),timeout=120) as res, temp.open('wb') as f:
  final=res.geturl();shutil.copyfileobj(res,f,1024*1024)
 check(zipfile.is_zipfile(temp),'Not a ZIP: '+url);temp.replace(path);h=digest(path);ledger.write_text(h+'\n',encoding='ascii')
 return dict(URL=url,Final_URL=final,File=path.name,Bytes=path.stat().st_size,SHA256=h)

def tsv_member(z):
 members=[n for n in z.namelist() if not n.endswith('/') and n.lower().endswith('.tsv')];check(len(members)==1,'Expected single TSV member');return members[0]

def inventory(stream,targets):
 rd=csv.DictReader(stream,delimiter='\t');check(rd.fieldnames is not None and len(rd.fieldnames)==len(set(rd.fieldnames)) and FIELDS<=set(rd.fieldnames),'Unexpected HPA schema: '+str(rd.fieldnames)); wanted={x['Ensembl_ID']:x for x in targets};found=defaultdict(dict);clusters=set();total=0;lung=0; tissue_counts=Counter()
 for v in rd:
  total+=1;check(None not in v and all(v[k] is not None for k in FIELDS),'Malformed TSV row')
  tissue=v['Tissue'].strip();tissue_counts[tissue]+=1
  if tissue.casefold()!='lung':continue
  lung+=1;cl=(v['Cell type'].strip(),v['Cluster'].strip());check(all(cl),'Missing lung cluster annotation');clusters.add(cl);en=v['Gene'].strip()
  if en not in wanted:continue
  check(cl not in found[en],'Duplicate gene/cluster '+en+' '+str(cl));found[en][cl]=v['Gene name'].strip()
 check(lung>0 and clusters,'No lung rows');out=[]
 for t in targets:
  f=found[t['Ensembl_ID']];labels=sorted(set(f.values()));allowed={t['Gene']}|set(t['Previous_Symbols'].split('|'));status='ABSENT' if not f else ('SYMBOL_REVIEW_REQUIRED' if not set(labels)<=allowed else ('COMPLETE_IDENTITY_COVERAGE' if len(f)==len(clusters) else 'PARTIAL_IDENTITY_COVERAGE'))
  out.append(dict(t,Atlas_Symbols='|'.join(labels),Present_Clusters=len(f),Reference_Clusters=len(clusters),Status=status))
 return out,[dict(Cell_Type=c,Cluster=k) for c,k in sorted(clusters)],dict(Total_Rows=total,Lung_Rows=lung,Header=rd.fieldnames,Tissue_Labels=dict(tissue_counts))

def selftest():
 header='Gene\tGene name\tTissue\tCell type\tCluster\tRead count\tnTPM\n';t=[dict(Gene='A',Ensembl_ID='ENSG00000000001',Previous_Symbols='OLD'),dict(Gene='B',Ensembl_ID='ENSG00000000002',Previous_Symbols='')];s='ENSG00000000001\tOLD\tlung\tT cell\t1\tNOT_PARSED\tNOT_PARSED\n';x,c,r=inventory(io.StringIO(header+s),t);check(x[0]['Status']=='COMPLETE_IDENTITY_COVERAGE' and x[1]['Status']=='ABSENT' and len(c)==1,'Identity smoke test')
 for text in [header+s+s,header.replace('nTPM','other')+s]:
  try:inventory(io.StringIO(text),t)
  except ValueError:continue
  raise AssertionError('Invalid input accepted')
 check(inventory(io.StringIO(header+s.replace('\tOLD\t','\tOTHER\t')),t)[0][0]['Status']=='SYMBOL_REVIEW_REQUIRED','Symbol discrepancy test')

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-no-cell-context-outcomes',action='store_true');p.add_argument('--reviewed-protein-sha',required=True);a=p.parse_args();check(a.attest_no_cell_context_outcomes and a.reviewed_protein_sha==DIGEST,'Attestation and reviewed protein SHA required');selftest();print('PASS: identity-only inventory, missing genes, duplicate rejection and symbol review tests',flush=True)
 targets,edges=review(PHASE/'Results'/'Step95',PHASE.parent);print('PASS: protein archive, upstream lineage, 200 edges, 153 stable Ensembl IDs',flush=True)
 base=PHASE/'Results'/'Step96';out=base/('Step96A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True);src=PHASE/'Data'/'HPA_v23'/'Original_LOCAL_ONLY';src.mkdir(parents=True,exist_ok=True)
 (out/'Step96A_Protocol.md').write_text(DESIGN,encoding='utf-8');A.write_csv(out/'Step96A_Frozen_Genes.csv',targets);A.write_csv(out/'Step96A_Frozen_Edges.csv',[{k:x[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign','RNA_Confirmed','RNA_Robust_All_Sensitivities','Protein_Direction_Status')} for x in edges]);print('Protocol frozen:',digest(out/'Step96A_Protocol.md'),flush=True)
 manifest=[]
 for u in (URL,META):
  path=src/u.rsplit('/',1)[1];manifest.append(acquire(u,path));print('ACQUIRED/VERIFIED:',path.name,flush=True)
 with zipfile.ZipFile(src/manifest[0]['File']) as z:
  member=tsv_member(z)
  with z.open(member) as f,io.TextIOWrapper(f,encoding='utf-8-sig',newline='') as stream: mapping,clusters,schema=inventory(stream,targets)
 with zipfile.ZipFile(src/manifest[1]['File']) as z:
  raw=z.read(tsv_member(z));check(len(raw)<2_000_000,'Cluster metadata unexpectedly large');(out/'HPA_Cluster_Description.tsv').write_bytes(raw)
 A.write_csv(out/'Step96A_Source_Manifest.csv',manifest);A.write_csv(out/'Step96A_Gene_Coverage_REVIEW_ONLY.csv',mapping);A.write_csv(out/'Step96A_Lung_Clusters.csv',clusters);(out/'Step96A_Schema.json').write_text(json.dumps(schema,indent=2),encoding='utf-8')
 report=dict(status='CELLULAR_CONTEXT_INVENTORY_REVIEW_REQUIRED',protein_archive_sha256=DIGEST,genes=153,edges=200,lung_clusters=len(clusters),lung_cell_types=len({x['Cell_Type'] for x in clusters}),mapping_status_counts=dict(Counter(x['Status'] for x in mapping)),numeric_atlas_expression_parsed=False,correlations_computed=False,algorithm_changed=False,source_directory=str(src.relative_to(PHASE)),script_sha256=digest(Path(__file__)),output_hashes={x.name:digest(x) for x in sorted(out.iterdir())});(out/'Step96A_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');zp=base/'Step96A_Cellular_Context_Inventory_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for x in sorted(out.iterdir()):z.write(x,x.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('STOP: review identities and cluster metadata before numerical context analysis')
if __name__=='__main__':main()
