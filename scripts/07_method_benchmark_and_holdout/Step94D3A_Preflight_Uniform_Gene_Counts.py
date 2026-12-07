"""Metadata/header-only rescue feasibility; no numeric abundance values parsed.
Run from phase 13/Scripts; retain frozen algorithm and all preceding archives.
"""
import argparse, csv, datetime, gzip, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode, urlparse
from urllib.error import HTTPError
from collections import Counter, defaultdict

PHASE = Path(__file__).resolve().parent.parent
LOCKS = {
 'Step94D2_Holdout_Schema_Review_Package.zip':'3db32b8e7301e65f91f199f8c125978b644a89896f8b2364caa5bb305e021b5e',
 'Step94D1_Holdout_Metadata_Review_Package.zip':'b160826e54b3d8c4a1a5e995c9cd675a24874694e744ba71697730d68f60f9cb',
 'Step94B_Algorithm_Freeze_Review_Package.zip':'342f4dde7c6d595e491f59b335d16e0efe566761b6c69dc67dc1ad42ccba6ad9',
 'Step94C_Fresh_Simulation_Review_Package.zip':'5642c5e37f694026fdcd56d40f624814595a39a78a759a8f44e2a4517e4530dc',
 'Step84_Metadata_Package.zip':'6fa5b7663995b8b27e58110bb7c11301fe978593031e78c85ae588a40c4016d3'}
NCBI='https://www.ncbi.nlm.nih.gov/geo/download/?'+urlencode({'type':'rnaseq_counts','acc':'GSE140343','format':'file','file':'GSE140343_raw_counts_GRCh38.p13_NCBI.tsv.gz'})
RECOUNT='https://duffel.rail.bio/recount3/human/data_sources/sra/gene_sums/47/SRP229747/sra.gene_sums.SRP229747.G026.gz'
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urlencode({'accession':'SRP229747','result':'read_run','fields':'run_accession,experiment_accession,study_accession,library_strategy,library_layout,fastq_bytes','format':'tsv','limit':0})

def check(x,msg):
 if not x: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def readzip(path):
 data=path.read_bytes(); check(sha(data)==LOCKS[path.name], 'Archive hash mismatch: '+path.name)
 with zipfile.ZipFile(io.BytesIO(data)) as z:
  names=[n.replace('\\','/') for n in z.namelist()];check(len(names)==len(set(names)), 'Duplicate archive members')
  return {n:z.read(o) for n,o in zip(names,z.namelist())}
def rows(b,sep=','): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter=sep))
def audit(base,meta):
 d=readzip(base/'Step94D2_Holdout_Schema_Review_Package.zip'); a=readzip(base/'Step94D1_Holdout_Metadata_Review_Package.zip'); b=readzip(base/'Step94B_Algorithm_Freeze_Review_Package.zip'); c=readzip(base/'Step94C_Fresh_Simulation_Review_Package.zip'); m=readzip(meta/'Step84_Metadata_Package.zip')
 for archive,report in [(d,'Step94D2_Report.json'),(a,'Step94D1_Report.json'),(b,'Step94B_Report.json'),(c,'Step94C_Report.json')]:
  r=json.loads(archive[report]);check(all(sha(archive[n])==h for n,h in r['output_hashes'].items()),'Output hash mismatch '+report)
 r=json.loads(d['Step94D2_Report.json']);check(r['status']=='TECHNICAL_AMENDMENT_REQUIRED_NO_CORRELATIONS' and r['algorithm_frozen'] and not r['correlations_computed'] and not r['numeric_expression_values_parsed'],'Schema gate mismatch')
 pairs=rows(a['Step94D1_Frozen_File_Pairs.csv']); expected=[(i,cond,p[cond+'_GSM'],p[cond+'_File']) for i,p in enumerate(pairs,1) for cond in ('Tumor','Normal')]; check(len(expected)==98 and len({x[2] for x in expected})==98,'Pair count mismatch')
 for name in ('Step94D2_Source_Manifest.csv','Step94D2_Sample_Schema.csv'):
  rr=rows(d[name]);check([(int(x['Pair_Index']),x['Condition'],x['GSM'],x['Filename']) for x in rr]==expected,'Frozen identity mismatch '+name)
 s=rows(d['Step94D2_Sample_Schema.csv']);check(all(int(x['Gene_Rows_With_FPKM'])==0 and int(x['Transcript_Rows_With_FPKM'])==(116601 if x['Condition']=='Tumor' else 282914) for x in s),'Schema mismatch')
 soft=m['Raw/GSE140343_gsm_brief.soft'].decode(); gm={}
 for block in soft.split('^SAMPLE = ')[1:]:
  gsm=block.splitlines()[0].strip(); hits=re.findall(r'^!Sample_relation = SRA: .*?\b(SRX\d+)\s*$',block,re.M);check(len(hits)==1,'Ambiguous SRX '+gsm); gm[gsm]=hits[0]
 check(len(gm)==100 and len(set(gm.values()))==100 and all(x[2] in gm for x in expected),'SRA map mismatch')
 return [dict(Pair_Index=i,Condition=cond,GSM=gsm,SRX=gm[gsm]) for i,cond,gsm,_ in expected]

def request(url):
 return urlopen(Request(url,headers={'User-Agent':'LUAD reproducibility metadata audit/1.0','Accept-Encoding':'identity'}),timeout=45)
def probe_header(url,source):
 """Only first decompressed header line; network buffering can read some compressed payload."""
 rec=dict(Source=source,URL=url,Status='UNVERIFIED',Detail='',Final_URL='',Content_Length='',Header_Columns=0)
 try:
  with request(url) as f:
   rec['Final_URL']=f.geturl();rec['Content_Length']=f.headers.get('Content-Length','')
   with gzip.GzipFile(fileobj=f) as gz:
    h=gz.readline(262145);check(len(h)<=262144 and h.endswith(b'\n'),'Header absent or too long')
  cols=h.decode('utf-8-sig').strip('\r\n').split('\t');check(len(cols)>1 and len(cols)==len(set(cols)),'Invalid header columns')
  prefix='GSM' if source=='NCBI_RAW_COUNTS' else 'SRR|ERR|DRR'
  check(sum(bool(re.fullmatch('(?:'+prefix+')\\d+',x)) for x in cols[1:])==len(cols)-1,'Unexpected sample header identifiers')
  rec.update(Status='HEADER_READ',Header_Columns=len(cols));return rec,cols[1:]
 except Exception as e:
  rec['Detail']=str(e);return rec,[]
def ena_runs():
 try:
  with request(ENA) as f: b=f.read(4_000_001)
  check(len(b)<=4_000_000,'Metadata exceeds cap');r=rows(b,'\t');check(bool(r) and {'run_accession','experiment_accession','study_accession','library_strategy','library_layout','fastq_bytes'}<=set(r[0]),'ENA schema mismatch')
  check(len({x['run_accession'] for x in r})==len(r),'Duplicate ENA run');return r,'PASS',''
 except Exception as e:return [],'UNVERIFIED',str(e)
def coverage(pairs,cols,runmap=None):
 out=[]; keys=set(cols)
 for p in pairs:
  available=[p['GSM']] if runmap is None else sorted(runmap.get(p['SRX'],[]))
  present=bool(available) and all(k in keys for k in available)
  out.append(dict(p,Expected_Columns=';'.join(available),Complete=int(present)))
 by=defaultdict(list)
 for x in out:by[x['Pair_Index']].append(x['Complete'])
 return out,sum(len(v)==2 and all(v) for v in by.values())
def selftest():
 p=[dict(Pair_Index=1,Condition='Tumor',GSM='GSM1',SRX='SRX1'),dict(Pair_Index=1,Condition='Normal',GSM='GSM2',SRX='SRX2')]
 check(coverage(p,['GSM1','GSM2'])[1]==1 and coverage(p,['GSM1'])[1]==0,'GSM test')
 check(coverage(p,['SRR1','SRR2'],{'SRX1':['SRR1'],'SRX2':['SRR2','SRR3']})[1]==0,'Incomplete multi-run test')
 check(coverage(p,['SRR1','SRR2','SRR3'],{'SRX1':['SRR1'],'SRX2':['SRR2','SRR3']})[1]==1,'Run map test')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--attest-no-holdout-correlations',action='store_true');args=ap.parse_args();check(args.attest_no_holdout_correlations,'Attestation required')
 selftest();base=PHASE/'Results'/'Step94';meta=PHASE.parent/'phase 11'/'Results'; pairs=audit(base,meta);print('PASS: five archive hashes, reported output hashes, 49 frozen pairs, schema and GSM-to-SRX mapping',flush=True)
 out=base/('Step94D3A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True)
 print('Checking NCBI count matrix header',flush=True);n,ncols=probe_header(NCBI,'NCBI_RAW_COUNTS');print(n,flush=True)
 print('Checking ENA run metadata and recount3 gene-sum header',flush=True);runs,es,ed=ena_runs();q,qcols=probe_header(RECOUNT,'RECOUNT3_G026');print(q,flush=True)
 runmap=defaultdict(list); wanted={x['SRX'] for x in pairs}; selected=[x for x in runs if x['experiment_accession'] in wanted]
 for x in selected:
  if x['library_strategy']=='RNA-Seq':runmap[x['experiment_accession']].append(x['run_accession'])
 nc,np=coverage(pairs,ncols);rc,rp=coverage(pairs,qcols,runmap)
 for name,data in [('NCBI_Pair_Coverage.csv',nc),('Recount3_Pair_Coverage.csv',rc),('ENA_Matched_Run_Metadata.csv',selected)]:
  with (out/name).open('w',newline='',encoding='utf-8') as f:
   keys=list(data[0]) if data else ['run_accession','experiment_accession','study_accession','library_strategy','library_layout','fastq_bytes'];w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
 (out/'Source_Probe.json').write_text(json.dumps({'NCBI':n,'recount3':q,'ENA_status':es,'ENA_detail':ed,'ENA_URL':ENA},indent=2),encoding='utf-8')
 report=dict(status='TECHNICAL_SOURCE_PREFLIGHT_REVIEW_REQUIRED',frozen_pairs=49,ncbi_complete_pairs=np,recount3_complete_pairs=rp,ena_status=es,ena_matched_runs=len(selected),ena_mapped_experiments=len(runmap),algorithm_frozen=True,numeric_expression_values_parsed=False,correlations_computed=False,source_selected=False,performance_claim_authorized=False,script_sha256=sha(Path(__file__).read_bytes()),schema_archive_sha256=LOCKS['Step94D2_Holdout_Schema_Review_Package.zip'],output_hashes={p.name:sha(p.read_bytes()) for p in sorted(out.iterdir())})
 (out/'Step94D3A_Report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');z=base/'Step94D3A_Uniform_Source_Preflight_Review_Package.zip';check(not z.exists(),'Review archive already exists; preserve earlier run before retry')
 with zipfile.ZipFile(z,'x',zipfile.ZIP_DEFLATED) as f:
  for p in sorted(out.iterdir()):f.write(p,p.name)
 print(json.dumps(report,indent=2));print('UPLOAD:',z);print('STOP: source and normalization amendment must be reviewed before numeric expression analysis.')
if __name__=='__main__':main()
