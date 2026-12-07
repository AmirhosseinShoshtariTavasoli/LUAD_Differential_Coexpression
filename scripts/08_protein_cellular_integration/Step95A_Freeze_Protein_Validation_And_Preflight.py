"""Freeze protein evidence scope and probe public CPTAC-LUAD headers only."""
import argparse, csv, datetime, gzip, hashlib, io, json, re, zipfile
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlparse
from urllib.request import Request, urlopen

PHASE=Path(__file__).resolve().parent.parent
CATALOG='https://linkedomics.org/data_download/CPTAC-LUAD/'
LOCKS={
 'Step94E_Final_Methodological_Review_Package.zip':('phase 13/Results/Step94','6f2d3c347be883babd307a378f66210f0e451d26c5e9286dc7fae572cf210629','Step94E_Report.json'),
 'Step87_Edge_Inference_Review_Package.zip':('phase 12/Results/Step87','071e45b8c2ffd6ba7edd771456d155730e41059f1cc918c00af523ca1ab88bfa','Step87_Report.json'),
 'Step91E_Final_Robustness_Review_Package.zip':('phase 12/Results/Step91','10dc5d3832923e4afb7d4e3b7e5983eeaefb0306a6f944e3771643694204e82e','Step91E_Report.json'),
 'Step86_Input_Lock_Review_Package.zip':('phase 11/Results/Step86','fd0728def2171a38f8f0def7a1d2ad0aa8ecc647b5b0f041f78ed2e16a2e31ae','Step86_Report.json')}
DESIGN='''# Step 95A — Protein validation scope (freeze before protein values)
Primary candidate: CPTAC-LUAD discovery cohort, Gillette et al., Cell 2020, DOI 10.1016/j.cell.2020.06.013, PDC000153. LinkedOmics provides separate gene-level TMT log2-ratio matrices for 110 tumors and 101 normal samples (10,316 features reported); actual sample pairing, feature identities, missingness and donor provenance require independent technical review. Source: https://linkedomics.org/data_download/CPTAC-LUAD/ ; https://proteomic.datacommons.cancer.gov/pdc/study/PDC000153 .
Secondary candidate: LUAD-NCC, Xu et al., DOI 10.1016/j.cell.2020.05.043, iProX IPX0001804000. Related to GSE140343; orthogonal cross-omics evidence, not automatically independent donor replication. Do not select among sources by observed effect.
Primary protein question: do the exact 200 discovery-selected RNA edge directions agree with protein differential Pearson correlations, tumor minus adjacent normal? Retain the full 200-edge denominator and flag technical unavailability, including RNA-unavailable ranks. Report agreement among testable edges as a separate denominator, plus mean aligned delta across testable edges. The 20 RNA-confirmed edges are a frozen, RNA-prioritized descriptive subgroup, not a new protein significance family. The 149 robust RNA edges are an additional descriptive subgroup. No new edge selection. Use published gene-level TMT log2 ratios without another log transform; no missing-to-zero conversion, no pooling conditions, no imputation. Require unique gene identity mapping and independently established one-to-one patient pairing before computation. A pair is usable for an edge only when both genes are observed in both tissues; require at least 40 complete patient pairs and nonzero variance for each edge. Report sample and edge coverage; no threshold changes after protein outcomes. No inference using RNA-calibrated thresholds or independent-edge binomial tests. All protein outcomes descriptive unless a separate protein-specific inference protocol is frozen and calibrated before outcomes. Distinguish protein coexpression from differential abundance, direct interaction and causal regulation. Protein data are separate evidence, not algorithm superiority. Donor overlap with earlier cohorts must be assessed from study metadata; absence of exact identifiers is not proof of independence. No changes to the frozen algorithm. This step probes catalog and matrix headers only; no numeric values parsed, no correlations.
'''
def check(x,msg):
 if not x: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def rows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def write_csv(p, data):
 check(bool(data),'Empty CSV '+p.name)
 with p.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def load(root, flat=False):
 d={};r={}
 for name,(folder,h,report) in LOCKS.items():
  p=(root if flat else root/folder)/name;raw=p.read_bytes();check(sha(raw)==h,'Archive hash '+name)
  with zipfile.ZipFile(io.BytesIO(raw)) as z:
   a=json.loads(z.read(report)); names=z.namelist(); check(len(names)==len(set(names)) and set(names)==set(a['output_hashes'])|{report},'Archive inventory '+name)
   for n,v in a['output_hashes'].items():
    b=z.read(n);check(sha(b)==v,'Output hash '+n);d[n]=b
   r[report]=a
 return d,r

def freeze(d,r):
 final=r['Step94E_Report.json'];check(final['algorithm_frozen'] and not final['superiority_established'] and not final['holdout_used_for_tuning'],'Method firewall')
 a=rows(d['Frozen_Edge_Family.csv']); b=rows(d['Step87_Frozen_Edge_Results.csv']); c=rows(d['Step91E_Integrated_Edge_Robustness.csv']);
 key=lambda x:int(x['Discovery_Rank']); bi={key(x):x for x in b};ci={key(x):x for x in c}
 check(len(a)==len(b)==len(bi)==200 and set(bi)==set(range(1,201)) and len(c)==len(ci)==198,'Edge family size')
 out=[]
 for x in sorted(a,key=key):
  i=key(x);y=bi[i];check(all(x[k]==y[k] for k in ('Gene_A','Gene_B','Discovery_Sign')),'Edge identity '+str(i));check(int(x['Discovery_Sign']) in (-1,1),'Sign')
  z=ci.get(i);st=y['Secondary_Status'];check(st in ('CONFIRMED','NOT_CONFIRMED','UNTESTABLE_MAPPING'),'RNA status')
  check((z is None)==(st=='UNTESTABLE_MAPPING'),'RNA coverage mismatch')
  if z: check(all(z[k]==x[k] for k in ('Gene_A','Gene_B','Discovery_Sign')) and z['Original_Secondary_Status']==st,'Robustness lineage')
  out.append(dict(Discovery_Rank=i,Gene_A=x['Gene_A'],Gene_B=x['Gene_B'],Discovery_Sign=int(x['Discovery_Sign']),RNA_Secondary_Status=st,RNA_Confirmed=int(st=='CONFIRMED'),RNA_Robust_All_Sensitivities=int(z is not None and z['Positive_All_Including_Stage_Subsets']=='True')))
 check(len({tuple(sorted((x['Gene_A'],x['Gene_B']))) for x in out})==200,'Duplicate edge')
 genes=sorted({x[k] for x in out for k in ('Gene_A','Gene_B')});check(len(genes)==153 and sum(x['RNA_Confirmed'] for x in out)==20 and sum(x['RNA_Robust_All_Sensitivities'] for x in out)==149,'Subgroup inventory')
 return out,[{'Gene':g} for g in genes]

class TableParser(HTMLParser):
 def __init__(self): super().__init__(convert_charrefs=True);self.rows=[];self.row=None;self.cell=None;self.links=[]
 def handle_starttag(self,tag,attrs):
  if tag=='tr':self.row=[];self.links=[]
  elif tag in ('td','th') and self.row is not None:self.cell=[]
  elif tag=='a' and self.row is not None:
   h=dict(attrs).get('href');
   if h:self.links.append(h)
 def handle_data(self,data):
  if self.cell is not None:self.cell.append(data)
 def handle_endtag(self,tag):
  if tag in ('td','th') and self.cell is not None and self.row is not None:self.row.append(' '.join(''.join(self.cell).split()));self.cell=None
  elif tag=='tr' and self.row is not None:self.rows.append((self.row,self.links));self.row=None;self.cell=None

def catalog_links(html,base):
 p=TableParser();p.feed(html);out={}
 labels={'TUMOR':'Proteome (Gene level, TMT Log Ratio, Tumor)','NORMAL':'Proteome (Gene level, TMT Log Ratio, Normal)','CLINICAL':'Clinical'}
 for kind,label in labels.items():
  matches=[(c,l) for c,l in p.rows if c and c[0].casefold()==label.casefold()]
  check(len(matches)==1 and len(matches[0][1])==1,'Missing or ambiguous catalog row '+kind)
  c,l=matches[0];u=urljoin(base,l[0]);check(urlparse(u).scheme in ('https','http'),'Unsupported link '+u);out[kind]=(u,c)
 return out

def request(u):return urlopen(Request(u,headers={'User-Agent':'LUAD-research-metadata-preflight/1.0','Accept-Encoding':'identity'}),timeout=45)
def header(raw):
 # Read just one text record; do not parse numeric abundance rows.
 f=io.BufferedReader(raw);magic=f.peek(4)[:4]
 if magic.startswith(b'PK'):raise ValueError('ZIP container requires separate acquisition review')
 stream=gzip.GzipFile(fileobj=f) if magic.startswith(b'\x1f\x8b') else f
 line=stream.readline(262145);check(0<len(line)<=262144,'Missing or excessive header')
 txt=line.decode('utf-8-sig').strip('\r\n');check(not txt.lstrip().startswith('<'),'HTML response, not matrix header');cells=txt.split('\t');check(len(cells)>1,'No tab-separated header');return cells

def preflight(out):
 records=[];heads={}
 try:
  with request(CATALOG) as res:
   raw=res.read(2000001);check(len(raw)<=2000000,'Catalog too large');links=catalog_links(raw.decode('utf-8','replace'),res.geturl())
  (out/'CPTAC_Catalog.html').write_bytes(raw)
 except Exception as e:
  return [{'Source':k,'URL':'','Status':'CATALOG_UNVERIFIED','Detail':str(e),'Final_URL':'','Header_Columns':0,'Catalog_Row':''} for k in ('TUMOR','NORMAL','CLINICAL')],heads
 for kind,(url,cells) in links.items():
  a={'Source':kind,'URL':url,'Status':'UNVERIFIED','Detail':'','Final_URL':'','Header_Columns':0,'Catalog_Row':' | '.join(cells)}
  try:
   with request(url) as res:
    a['Final_URL']=res.geturl();h=header(res);a.update(Status='HEADER_READ',Header_Columns=len(h));heads[kind]=h
  except Exception as e:a['Detail']=str(e)
  records.append(a);print(a,flush=True)
 return records,heads

def selftest():
 html='<table>'+''.join('<tr><td>'+s+'</td><td><a href="/x'+str(i)+'">Download</a></td></tr>' for i,s in enumerate(('Proteome (Gene level, TMT Log Ratio, Tumor)','Proteome (Gene level, TMT Log Ratio, Normal)','Clinical')) )+'</table>'
 check(catalog_links(html,CATALOG)['NORMAL'][0]=='https://linkedomics.org/x1','Catalog parser')
 for b in (b'Gene\tP1\tP2\nX\t1\t2\n',gzip.compress(b'Gene\tP1\tP2\nX\t1\t2\n')):check(header(io.BytesIO(b))==['Gene','P1','P2'],'Header parser')
 try:header(io.BytesIO(b'<html>error</html>'));raise AssertionError('HTML accepted')
 except ValueError:pass

def main():
 p=argparse.ArgumentParser();p.add_argument('--attest-no-protein-outcomes',action='store_true');p.add_argument('--offline',action='store_true',help='Freeze targets only; do not probe remote headers');a=p.parse_args();check(a.attest_no_protein_outcomes,'Attest no protein outcomes used in design');selftest();d,r=load(PHASE.parent);edges,genes=freeze(d,r);print('PASS: four archive hashes, reported output hashes, 200 frozen edges, 153 genes, 20 confirmed and 149 robust edges',flush=True)
 base=PHASE/'Results'/'Step95';out=base/('Step95A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
 write_csv(out/'Step95A_Frozen_Protein_Edges.csv',edges);write_csv(out/'Step95A_Frozen_Protein_Genes.csv',genes);(out/'Step95A_Protein_Protocol.md').write_text(DESIGN,encoding='utf-8')
 if a.offline:records=[{'Source':k,'URL':'','Status':'NOT_PROBED','Detail':'Offline option','Final_URL':'','Header_Columns':0,'Catalog_Row':''} for k in ('TUMOR','NORMAL','CLINICAL')];heads={}
 else:records,heads=preflight(out)
 write_csv(out/'Step95A_Source_Preflight.csv',records);(out/'Step95A_Headers.json').write_text(json.dumps(heads,indent=2),encoding='utf-8')
 rep=dict(status='PROTEIN_SCOPE_FROZEN_SOURCE_REVIEW_REQUIRED',frozen_edges=len(edges),frozen_genes=len(genes),rna_confirmed_edges=20,rna_robust_edges=149,minimum_complete_pairs_per_edge=40,source='CPTAC-LUAD PDC000153',header_status={x['Source']:x['Status'] for x in records},header_columns={k:len(v) for k,v in heads.items()},source_archive_hashes={k:v[1] for k,v in LOCKS.items()},script_sha256=sha(Path(__file__).read_bytes()),patient_pairing_verified=False,numeric_protein_values_parsed=False,protein_correlations_computed=False,algorithm_changed=False,output_hashes={f.name:sha(f.read_bytes()) for f in sorted(out.iterdir()) if f.is_file()})
 (out/'Step95A_Report.json').write_text(json.dumps(rep,indent=2),encoding='utf-8');zpath=base/'Step95A_Protein_Preflight_Review_Package.zip'
 with zipfile.ZipFile(zpath,'w',zipfile.ZIP_DEFLATED) as z:
  for f in sorted(out.iterdir()):z.write(f,f.name)
 print(json.dumps(rep,indent=2));print('UPLOAD:',zpath);print('STOP: source and patient pairing review before protein numeric analysis')
if __name__=='__main__':main()
