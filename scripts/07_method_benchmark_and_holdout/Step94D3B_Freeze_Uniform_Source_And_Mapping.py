"""Technical amendment, source acquisition and identifier-only mapping. No numeric count parsing.
Run in phase 13/Scripts; keep Step94D3A script and previous archives.
"""
import argparse,csv,datetime,gzip,hashlib,io,json,re,zipfile
from pathlib import Path
from urllib.request import Request,urlopen
from Step94D3A_Preflight_Uniform_Gene_Counts import audit,rows,check,sha,PHASE,LOCKS
A='Step94D3A_Uniform_Source_Preflight_Review_Package.zip'
A_SHA='da16472f51d478243a7c2c2ae0465be3965f81f0f596d9405886bcefbfa772f9'
MAP='Step90B_Module_Mapping_Review_Package.zip'
MAP_SHA='bbbbe179ba47f172d1746a85026d125f9842f403c659cd28307603cff92f3fe4'
COUNTS='https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE140nnn/GSE140343_raw_counts_GRCh38.p13_NCBI.tsv.gz'
ANNOT='https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz'
DESIGN='''# Step94D3B — Technical source amendment v1
Original GTF source fails comparability: no gene FPKM; condition-dependent annotation. Select NCBI GRCh38.p13 gene-level raw counts, first-priority source in Step94D3A with all 49 pairs. Preserve originals. No numeric abundance examined to select source. NCBI pipeline documentation: https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html . Uniform processing does not remove biological or sequencing batch, tissue composition, or compositional bias.
Mapping: preserve frozen 1,000 genes and order. Use unique positive Entrez GeneID from the previously archived HGNC-supported identity table (Step90B), independent of its GSE40419 expression-feature support status; no outcome-based selection. Require unique row ID in the count matrix and matching GeneID in the NCBI release annotation. Report annotation symbol differences for identity review before authorizing numeric QC. No symbol-only substitution or multiple-feature summation. Missing IDs unavailable; no replacement.
Normalization for subsequent technical QC: log2(1 + 1e6 * raw_count / sum of raw counts across ALL unique gene rows in that sample). Require nonnegative finite integer counts and positive total per matched sample. No filtering before library totals, no condition-specific scaling, no missing-as-zero imputation, no patient selection, no DEG or low-expression filtering; exclude genes only for missing identity, nonfinite or constant expression within a condition (same eligibility across methods). No correlation calculation in this step. Count values are not parsed or exported. Gene-level counts are not FPKM; no claim of equivalence. CPM does not correct compositional bias. Preserve all frozen edges, modules, lambda, density, seeds and original denominators. Apply original Step94B 80% coverage gates per gene universe and method/sign. No re-ranking, re-clustering or new inference; holdout remains evaluation-only. This amendment precedes any numeric count parsing and all holdout correlations. Review mapping and annotation differences before proceeding to numeric technical QC.
'''
def archive(path,digest,report):
 b=path.read_bytes();check(sha(b)==digest,'Archive hash mismatch: '+path.name)
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  check(len(z.namelist())==len(set(z.namelist())),'Duplicate member')
  d={n:z.read(n) for n in z.namelist()}
 r=json.loads(d[report]);check(all(sha(d[n])==h for n,h in r['output_hashes'].items()),'Output hash mismatch '+path.name);return d,r

def audit_inputs(base,meta,mapbase):
 pairs=audit(base,meta)
 a,r=archive(base/A,A_SHA,'Step94D3A_Report.json')
 check(r['algorithm_frozen'] and not r['numeric_expression_values_parsed'] and not r['correlations_computed'] and not r['source_selected'],'Preflight gate mismatch')
 coverage=rows(a['NCBI_Pair_Coverage.csv']);check(len(coverage)==98,'Coverage count')
 for x,y in zip(pairs,coverage):
  check(all(str(x[k])==y[k] for k in ('Pair_Index','Condition','GSM','SRX')) and y['Expected_Columns']==x['GSM'] and y['Complete']=='1','NCBI coverage mismatch')
 runs=rows(a['ENA_Matched_Run_Metadata.csv']);check(len(runs)==98 and len({x['run_accession'] for x in runs})==98 and {x['experiment_accession'] for x in runs}=={x['SRX'] for x in pairs},'ENA identities')
 probe=json.loads(a['Source_Probe.json'])['NCBI'];check(probe['Final_URL']==COUNTS and probe['Header_Columns']==101 and probe['Status']=='HEADER_READ','Source mismatch')
 b,_=archive(base/'Step94B_Algorithm_Freeze_Review_Package.zip',LOCKS['Step94B_Algorithm_Freeze_Review_Package.zip'],'Step94B_Report.json')
 genes=[x['Gene'] for x in rows(b['Step94B_Frozen_Genes.csv'])]
 m,mr=archive(mapbase/MAP,MAP_SHA,'Step90B_Report.json')
 mapping=rows(m['Module_Gene_Mapping_REVIEW_ONLY.csv']);check(len(genes)==len(set(genes))==len(mapping)==1000,'Gene count')
 check({x['Frozen_Gene'] for x in mapping}==set(genes),'Mapping universe mismatch')
 check(all(re.fullmatch(r'[1-9]\d*',x['Entrez_ID']) and re.fullmatch(r'HGNC:[1-9]\d*',x['HGNC_ID']) and x['Approved_Symbol']==x['Frozen_Gene'] for x in mapping),'Mapping identity invalid')
 check(len({x['Entrez_ID'] for x in mapping})==len({x['HGNC_ID'] for x in mapping})==1000,'Nonunique IDs')
 return pairs,genes,{x['Frozen_Gene']:x for x in mapping},probe,mr['hgnc_snapshot_sha256']

def acquire(url,path,limit=100_000_000,expected=None):
 check(not path.exists(),'Existing source; preserve prior file before rerun: '+str(path))
 tmp=path.with_suffix(path.suffix+'.part');check(not tmp.exists(),'Partial file exists: '+str(tmp))
 with urlopen(Request(url,headers={'User-Agent':'LUAD reproducibility technical audit/1.0','Accept-Encoding':'identity'}),timeout=90) as f, tmp.open('xb') as w:
  final=f.geturl();total=0
  while True:
   data=f.read(1024*1024)
   if not data:break
   total+=len(data);check(total<=limit,'Download size cap');w.write(data)
 check(expected is None or total==expected,'Source size differs from preflight; review required')
 with tmp.open('rb') as f:check(f.read(2)==b'\x1f\x8b','Not a gzip file')
 tmp.rename(path);return dict(URL=url,Final_URL=final,Bytes=total,SHA256=sha(path.read_bytes()),Local_Path=str(path.relative_to(PHASE)))

def count_ids(path,pairs):
 wanted={x['GSM'] for x in pairs}
 with gzip.open(path,'rb') as f:
  header=f.readline().decode('utf-8-sig').rstrip('\r\n').split('\t');check(header[0]=='GeneID' and len(header)==101 and len(set(header))==101 and wanted<=set(header[1:]) and all(re.fullmatch(r'GSM\d+',v) for v in header[1:]),'Count header mismatch')
  ids=set()
  for line in f:
   # Extract first field only; count separators for rectangularity, never convert counts.
   key=line.split(b'\t',1)[0].decode('ascii');check(re.fullmatch(r'[1-9]\d*',key) and key not in ids,'Invalid/duplicate GeneID');check(line.count(b'\t')==100,'Ragged count row');ids.add(key)
 check(bool(ids),'No genes');return header,ids

def annotation(path):
 with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
  reader=csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE);check({'GeneID','Symbol'}<=set(reader.fieldnames or []),'Annotation header mismatch');out={}
  for x in reader:
   k=x['GeneID'];check(re.fullmatch(r'[1-9]\d*',k) and k not in out,'Invalid/duplicate annotation GeneID');out[k]=x['Symbol']
 return out

def project(genes,mapping,ids,ann):
 result=[]
 for g in genes:
  x=mapping[g];k=x['Entrez_ID'];sym=ann.get(k,'');status='SUPPORTED_ID' if k in ids and k in ann and sym==g else 'SYMBOL_REVIEW_REQUIRED' if k in ids and k in ann else 'UNAVAILABLE_ID'
  result.append(dict(Gene=g,Entrez_ID=k,HGNC_ID=x['HGNC_ID'],NCBI_Symbol=sym,Count_Row_Present=int(k in ids),Annotation_Row_Present=int(k in ann),Status=status))
 return result

def writecsv(path,data):
 with path.open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

def selftest():
 import tempfile
 with tempfile.TemporaryDirectory() as t:
  p=Path(t)/'counts.gz';h=['GeneID']+[f'GSM{i}' for i in range(1,101)]
  with gzip.open(p,'wt') as f:f.write('\t'.join(h)+'\n1\t'+'\t'.join(['NOT_PARSED']*100)+'\n')
  assert count_ids(p,[{'GSM':'GSM1'}])[1]=={'1'}
  m={'A':{'Entrez_ID':'1','HGNC_ID':'HGNC:1'},'B':{'Entrez_ID':'2','HGNC_ID':'HGNC:2'}}
  assert [x['Status'] for x in project(['A','B'],m,{'1'},{'1':'OLD'})]==['SYMBOL_REVIEW_REQUIRED','UNAVAILABLE_ID']
  with gzip.open(p,'at') as f:f.write('1\t'+'\t'.join(['0']*100)+'\n')
  try:count_ids(p,[{'GSM':'GSM1'}]);raise AssertionError('duplicate accepted')
  except ValueError:pass
 print('PASS: identifier-only inventory, symbol mismatch, missing ID and duplicate rejection tests',flush=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--attest-no-holdout-correlations',action='store_true');ap.add_argument('--reviewed-preflight-sha',required=True);args=ap.parse_args();check(args.attest_no_holdout_correlations and args.reviewed_preflight_sha==A_SHA,'Attestation/review hash required')
 selftest();base=PHASE/'Results'/'Step94';pairs,genes,mapping,probe,hgnc=audit_inputs(base,PHASE.parent/'phase 11'/'Results',PHASE.parent/'phase 12'/'Results'/'Step90');print('PASS: frozen lineage, 98 matched samples, 1000 distinct stable gene identities',flush=True)
 stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out=base/('Step94D3B_Run_'+stamp);out.mkdir(parents=True)
 zpath=base/'Step94D3B_Uniform_Mapping_Review_Package.zip';check(not zpath.exists(),'Review archive exists')
 # Write the immutable amendment before acquiring or reading count content.
 (out/'Step94D3B_Technical_Amendment.md').write_text(DESIGN,encoding='utf-8');print('Amendment recorded:',sha((out/'Step94D3B_Technical_Amendment.md').read_bytes()),flush=True)
 local=PHASE/'Data'/'GSE140343'/('Uniform_Counts_LOCAL_ONLY_'+stamp);local.mkdir(parents=True)
 cp=local/COUNTS.rsplit('/',1)[1];an=local/ANNOT.rsplit('/',1)[1]
 sources=[acquire(COUNTS,cp,expected=int(probe['Content_Length'])),acquire(ANNOT,an)]
 header,ids=count_ids(cp,pairs);ann=annotation(an);mp=project(genes,mapping,ids,ann)
 writecsv(out/'Step94D3B_Gene_Mapping_REVIEW_ONLY.csv',mp);writecsv(out/'Step94D3B_Sample_Order.csv',[dict(x,Column_Index=header.index(x['GSM'])) for x in pairs]);writecsv(out/'Step94D3B_Source_Manifest.csv',sources)
 from collections import Counter
 counts=dict(Counter(x['Status'] for x in mp));report=dict(status='TECHNICAL_MAPPING_REVIEW_REQUIRED_NO_CORRELATIONS',pairs=49,genes=1000,count_gene_rows=len(ids),annotation_gene_rows=len(ann),mapping_status_counts=counts,source_selected='NCBI_RAW_COUNTS',normalization='log2(CPM+1), all gene rows in library total',preflight_sha256=A_SHA,freeze_sha256=LOCKS['Step94B_Algorithm_Freeze_Review_Package.zip'],identity_archive_sha256=MAP_SHA,hgnc_snapshot_sha256=hgnc,algorithm_frozen=True,numeric_expression_values_parsed=False,correlations_computed=False,mapping_frozen=False,performance_claim_authorized=False,script_sha256=sha(Path(__file__).read_bytes()),output_hashes={p.name:sha(p.read_bytes()) for p in sorted(out.iterdir())})
 (out/'Step94D3B_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
 with zipfile.ZipFile(zpath,'x',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(out.iterdir()):z.write(p,p.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',zpath);print('STOP: mapping and technical amendment review before numeric QC')
if __name__=='__main__':main()
