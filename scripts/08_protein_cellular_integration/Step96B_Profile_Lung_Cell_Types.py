"""Step 96B: frozen reference-lung nTPM profiling, no new network inference."""
import argparse, csv, datetime, io, json, math, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import Step96A_Freeze_Cellular_Context_And_Inventory as A
check=A.check; digest=A.digest; sha=A.sha; rows=A.rows
PHASE=Path(__file__).resolve().parent.parent
NAME='Step96A_Cellular_Context_Inventory_Review_Package.zip'
DIGEST='379670d660be67542be48f3364fe1ad1b4c045861b44652481fe960798270b41'
EDGE_FIELDS=('Discovery_Rank','Gene_A','Gene_B','Discovery_Sign','RNA_Confirmed','RNA_Robust_All_Sensitivities','Protein_Direction_Status')
DESIGN='''# Step 96B — Numerical reference-lung profiles
Execute the frozen Step96A protocol without changing the target set, atlas version, tissue, cluster universe or threshold. Use published nTPM directly; no further normalization or cell-count weighting. Report all 153 × 27 gene-cluster and 153 × 11 gene-label combinations; absent rows remain blank and explicitly unavailable, not zero. Detect expression at nTPM >= 1. Report every positive tied maximum; zero-only profiles have no positive maximum. Cell-type summaries use the maximum over constituent clusters, not a mean. Cluster-level analysis is primary. Step96C will integrate shared detected clusters with all 200 frozen edges, retaining missing endpoints and RNA/protein annotations. No correlations, tests, cell-cell interactions, within-cell coexpression, disease-state differential rewiring or compositional adjustment are inferred from the reference atlas. No algorithm changes.
'''
def review(base,root,flat=False):
 p=base/NAME;check(digest(p)==DIGEST,'Step96A archive hash differs')
 with zipfile.ZipFile(p) as z:
  r=json.loads(z.read('Step96A_Report.json')); names=z.namelist();check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{'Step96A_Report.json'},'Archive inventory');b={k:z.read(k) for k in r['output_hashes']}
 check(len(b)==8 and all(sha(b[k])==v for k,v in r['output_hashes'].items()),'Step96A output hashes')
 check(r['script_sha256']==digest(Path(A.__file__)) and r['protein_archive_sha256']==A.DIGEST,'Source lineage')
 check(r['status']=='CELLULAR_CONTEXT_INVENTORY_REVIEW_REQUIRED' and not any(r[k] for k in ('numeric_atlas_expression_parsed','correlations_computed','algorithm_changed')),'Prior outcome gate')
 check(b['Step96A_Protocol.md'].decode().replace('\r\n','\n')==A.DESIGN,'Frozen protocol')
 t,e=A.review(root if flat else PHASE/'Results'/'Step95',root,flat=flat)
 check(rows(b['Step96A_Frozen_Genes.csv'])==t,'Frozen gene identities');edges=rows(b['Step96A_Frozen_Edges.csv']);check(edges==[{k:str(x[k]) for k in EDGE_FIELDS} for x in e],'Frozen edge identities')
 g=rows(b['Step96A_Gene_Coverage_REVIEW_ONLY.csv']);c=rows(b['Step96A_Lung_Clusters.csv']);schema=json.loads(b['Step96A_Schema.json']);manifest=rows(b['Step96A_Source_Manifest.csv'])
 check(len(g)==len(t)==153 and len(edges)==200 and all(all(x[k]==v for k,v in y.items()) for x,y in zip(g,t)),'Mapping identities')
 clusters=[(x['Cell_Type'],x['Cluster']) for x in c];check(len(clusters)==len(set(clusters))==27 and len({k for _,k in clusters})==27 and len({k for k,_ in clusters})==11,'Cluster identities')
 md=list(csv.DictReader(io.StringIO(b['HPA_Cluster_Description.tsv'].decode('utf-8-sig')),delimiter='\t'));lung=[x for x in md if x['Tissue'].strip().casefold()=='lung'];check(len(lung)==27 and {(x['Cell type'].strip().casefold(),x['Cluster'].strip()) for x in lung}==set(clusters) and all(int(x['Cell count'])>0 for x in lung),'Cluster description mismatch')
 check(Counter(x['Status'] for x in g)=={'COMPLETE_IDENTITY_COVERAGE':151,'ABSENT':2} and {x['Gene'] for x in g if x['Status']=='ABSENT'}=={'CYP2B7P','ZNF204P'},'Identity coverage')
 for x in g:
  present=x['Status']=='COMPLETE_IDENTITY_COVERAGE';check(int(x['Present_Clusters'])==(27 if present else 0) and int(x['Reference_Clusters'])==27,'Mapping coverage')
  labels=set(x['Atlas_Symbols'].split('|')) if x['Atlas_Symbols'] else set();allowed={x['Gene']}|set(x['Previous_Symbols'].split('|'));check((bool(labels)==present) and labels<=allowed,'Atlas symbol discrepancy')
 check(len(manifest)==2 and [x['URL'] for x in manifest]==[A.URL,A.META] and all(x['File']==x['URL'].rsplit('/',1)[1] for x in manifest),'Source manifest')
 check(schema['Lung_Rows']==542214 and schema['Total_Rows']==11185674,'Schema dimensions')
 return g,clusters,edges,schema,manifest,b

def parse(stream,genes,clusters,schema):
 rd=csv.reader(stream,delimiter='\t');header=next(rd);check(header==schema['Header'] and len(header)==len(set(header)),'TSV header'); ix={k:header.index(k) for k in A.FIELDS};wanted={x['Ensembl_ID']:x for x in genes};found={x['Gene']:{} for x in genes};labels=defaultdict(set);tissues=Counter();lung=0;total=0;actual=set()
 for v in rd:
  total+=1;check(len(v)==len(header),'Malformed TSV row '+str(total)); tissue=v[ix['Tissue']].strip();tissues[tissue]+=1
  if tissue.casefold()!='lung':continue
  lung+=1;cl=(v[ix['Cell type']].strip(),v[ix['Cluster']].strip());actual.add(cl);en=v[ix['Gene']].strip()
  if en not in wanted:continue
  x=wanted[en];key=x['Gene'];sym=v[ix['Gene name']].strip();check(cl in clusters and cl not in found[key] and sym in set(x['Atlas_Symbols'].split('|')),'Unexpected or duplicate target row '+key)
  val=float(v[ix['nTPM']]);check(math.isfinite(val) and val>=0,'Invalid nTPM '+key);found[key][cl]=val;labels[key].add(sym)
 check(total==schema['Total_Rows'] and lung==schema['Lung_Rows'] and dict(tissues)==schema['Tissue_Labels'] and actual==set(clusters),'Atlas inventory changed')
 for x in genes:
  key=x['Gene'];check(len(found[key])==int(x['Present_Clusters']) and labels[key]==(set(x['Atlas_Symbols'].split('|')) if x['Atlas_Symbols'] else set()),'Gene inventory changed '+key)
 return found

def profile(genes,clusters,found):
 long=[];summary=[];labels=[];types=sorted({c for c,_ in clusters})
 for x in genes:
  key=x['Gene'];f=found[key];maximum=max(f.values()) if f else None;maxima=[cl for cl in clusters if maximum is not None and maximum>0 and f.get(cl)==maximum];det=[cl for cl in clusters if cl in f and f[cl]>=1]
  for c,k in clusters:
   val=f.get((c,k));long.append(dict(Gene=key,Ensembl_ID=x['Ensembl_ID'],Cell_Type=c,Cluster=k,nTPM=val,Status='AVAILABLE' if val is not None else 'UNAVAILABLE',Detected_GE1=int(val>=1) if val is not None else None,Positive_Maximum=int((c,k) in maxima) if val is not None else None))
  for c in types:
   cl=[k for k in clusters if k[0]==c];values=[f[k] for k in cl if k in f];mv=max(values) if values else None
   labels.append(dict(Gene=key,Ensembl_ID=x['Ensembl_ID'],Cell_Type=c,Reference_Clusters=len(cl),Available_Clusters=len(values),Max_Cluster_nTPM=mv,Detected_GE1=int(mv>=1) if mv is not None else None,Max_Clusters='|'.join(k[1] for k in cl if mv is not None and mv>0 and f.get(k)==mv),Status='AVAILABLE' if len(values)==len(cl) else 'UNAVAILABLE' if not values else 'PARTIAL'))
  summary.append(dict(Gene=key,Ensembl_ID=x['Ensembl_ID'],Status=x['Status'],Reference_Clusters=len(clusters),Available_Clusters=len(f),Detected_Clusters=len(det) if f else None,Detected_Cell_Types=len({c for c,_ in det}) if f else None,Max_nTPM=maximum,Positive_Max_Clusters='|'.join(k for _,k in maxima),Positive_Max_Cell_Types='|'.join(sorted({c for c,_ in maxima})),Detected_Cluster_IDs='|'.join(k for _,k in det),Detected_Cell_Type_Labels='|'.join(sorted({c for c,_ in det}))))
 return long,labels,summary

def selftest():
 header=['Gene','Gene name','Tissue','Cluster','Cell type','Read count','nTPM'];g=[dict(Gene='A',Ensembl_ID='id1',Atlas_Symbols='OLD',Present_Clusters='3',Status='COMPLETE_IDENTITY_COVERAGE'),dict(Gene='B',Ensembl_ID='id2',Atlas_Symbols='',Present_Clusters='0',Status='ABSENT'),dict(Gene='C',Ensembl_ID='id3',Atlas_Symbols='C',Present_Clusters='3',Status='COMPLETE_IDENTITY_COVERAGE')];c=[('a','1'),('a','2'),('b','3')];text='\t'.join(header)+'\n'+'\n'.join(f'{en}\t{sym}\tlung\t{k}\t{ct}\tunused\t{v}' for en,sym,vs in [('id1','OLD',[1,1,.5]),('id3','C',[0,0,0])] for (ct,k),v in zip(c,vs))+'\n';schema=dict(Header=header,Total_Rows=6,Lung_Rows=6,Tissue_Labels={'lung':6})
 f=parse(io.StringIO(text),g,c,schema);a,b,s=profile(g,c,f);check(len(a)==9 and len(b)==6 and s[0]['Positive_Max_Clusters']=='1|2' and s[0]['Detected_Clusters']==2 and b[0]['Max_Cluster_nTPM']==1 and s[1]['Detected_Clusters'] is None and s[2]['Positive_Max_Clusters']=='' and s[2]['Max_nTPM']==0,'Profile tests')
 for bad in [text.replace('\t0.5\n','\tNaN\n'),text.replace('\t0.5\n','\t-1\n'),text+text.splitlines()[1]+'\n',text.replace('\tOLD\t','\tWRONG\t')]:
  try:parse(io.StringIO(bad),g,c,schema)
  except ValueError:continue
  raise AssertionError('Invalid data accepted')

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-frozen-cell-context',action='store_true');p.add_argument('--reviewed-inventory-sha',required=True);a=p.parse_args();check(a.attest_frozen_cell_context and a.reviewed_inventory_sha==DIGEST,'Attestation and reviewed SHA required');selftest();print('PASS: tied maxima, threshold, absent vs zero, cell-type maximum and malformed input tests',flush=True)
 base=PHASE/'Results'/'Step96';g,c,e,s,m,b=review(base,PHASE.parent);src=PHASE/'Data'/'HPA_v23'/'Original_LOCAL_ONLY'
 for x in m:
  path=src/x['File'];check(path.is_file() and path.stat().st_size==int(x['Bytes']) and digest(path)==x['SHA256'],'Local source hash '+x['File'])
 with zipfile.ZipFile(src/m[1]['File']) as z:check(z.read(A.tsv_member(z))==b['HPA_Cluster_Description.tsv'],'Local cluster description')
 print('PASS: eight inventory output hashes, upstream lineage, frozen genes/edges, cluster metadata and local source hashes',flush=True)
 with zipfile.ZipFile(src/m[0]['File']) as z:
  with z.open(A.tsv_member(z)) as f,io.TextIOWrapper(f,encoding='utf-8-sig',newline='') as stream: found=parse(stream,g,c,s)
 long,labels,summary=profile(g,c,found);check((len(long),len(labels),len(summary))==(4131,1683,153),'Output dimensions');check(sum(x['Status']=='AVAILABLE' for x in long)==4077,'Available rows')
 out=base/('Step96B_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True);(out/'Step96B_Design.md').write_text(DESIGN,encoding='utf-8');write=A.A.write_csv
 for name,data in [('Step96B_Gene_Cluster_Profiles.csv',long),('Step96B_Gene_Cell_Type_Profiles.csv',labels),('Step96B_Gene_Summary.csv',summary)]:write(out/name,data)
 report=dict(status='COMPLETE_DESCRIPTIVE_CELLULAR_PROFILES_REVIEW_REQUIRED',genes=len(g),clusters=len(c),cell_types=len({ct for ct,_ in c}),available_genes=sum(bool(f) for f in found.values()),cluster_records=len(long),available_cluster_records=sum(x['Status']=='AVAILABLE' for x in long),cell_type_records=len(labels),detected_genes=sum(x['Detected_Clusters'] is not None and x['Detected_Clusters']>0 for x in summary),available_but_undetected_genes=sum(x['Detected_Clusters']==0 for x in summary),detection_threshold_ntpm=1,inventory_archive_sha256=DIGEST,source_hashes={x['File']:x['SHA256'] for x in m},script_sha256=digest(Path(__file__)),numeric_atlas_expression_parsed=True,correlations_computed=False,p_values_computed=False,algorithm_changed=False,edge_context_computed=False,output_hashes={p.name:digest(p) for p in sorted(out.iterdir())});(out/'Step96B_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');zp=base/'Step96B_Cell_Type_Profile_Review_Package.zip'
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zp);print('NEXT: frozen edge-level shared cluster context; no disease-state inference')
if __name__=='__main__':main()
