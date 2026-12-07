"""Step 84: metadata-only GEO eligibility inventory; no expression or eligibility claims.
Place in phase 11/Scripts. Requires exact Step83 protocol in phase 10/References.
"""
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter
from urllib.request import Request, urlopen
from urllib.parse import urlencode
from html.parser import HTMLParser
import csv, json, hashlib, re, time

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
PROTOCOL = PROJECT/'phase 10'/'References'/'Step83_Statistical_Protocol_v1.md'
EXPECTED = '68f7ec77864637598d703a308061baddce01578da655877267acd0ea05d53e42'
CANDIDATES = {'GSE75037': ('PRIMARY',166), 'GSE140343': ('SECONDARY',100)}
EXISTING = ('GSE19804','GSE32863','GSE31210')
BASE='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'

def check(ok,msg):
    if not ok: raise RuntimeError(msg)

def sha(data): return hashlib.sha256(data).hexdigest()
def dump(p,obj): p.write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf-8')
def write(p,rows,fields):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

class Pre(HTMLParser):
    def __init__(self): super().__init__(convert_charrefs=True); self.depth=0; self.parts=[]
    def handle_starttag(self,t,a):
        if t=='pre': self.depth+=1
    def handle_endtag(self,t):
        if t=='pre' and self.depth: self.depth-=1
    def handle_data(self,d):
        if self.depth: self.parts.append(d)

def soft_text(raw):
    s=raw.decode('utf-8-sig',errors='strict')
    if re.match(r'\s*<',s):
        h=Pre();h.feed(s);s=''.join(h.parts)
    check(re.search(r'^\^(SERIES|SAMPLE)\s*=',s,re.M),'No SOFT metadata records (possible access block)')
    check(not re.search(r'^!\w+_table_(begin|end)',s,re.M|re.I),'Unexpected data table; do not process expression')
    # Reject any tabular data rows; retain attributes only.
    check(all(not x.strip() or x.startswith(('^','!','#')) for x in s.splitlines()),'Nonmetadata rows returned')
    return s

def parse(s):
    rows=[];cur=None
    for line in s.splitlines():
        m=re.match(r'^\^(\w+)\s*=\s*(.*)$',line)
        if m:
            cur={'type':m[1],'id':m[2].strip(),'attrs':{}};rows.append(cur);continue
        m=re.match(r'^!(\w+)\s*=\s*(.*)$',line)
        if m and cur is not None:cur['attrs'].setdefault(m[1],[]).append(m[2].strip())
    return rows

def fetch(acc,target,kind,out,ledger):
    url=BASE+'?'+urlencode({'acc':acc,'targ':target,'form':'text','view':'brief'})
    err='';name=f'{acc}_{target}_brief.soft'
    for i in range(3):
        try:
            time.sleep(0.5)
            with urlopen(Request(url,headers={'User-Agent':'Python academic GEO metadata audit (brief only)'}),timeout=90) as r:
                raw=r.read(15_000_001)
            check(len(raw)<=15_000_000,'Metadata response exceeds limit')
            s=soft_text(raw);rec=[x for x in parse(s) if x['type']==kind]
            check(rec and len({x['id'] for x in rec})==len(rec),'Missing or duplicate records')
            if kind=='SERIES':check(len(rec)==1 and rec[0]['id']==acc,'Series mismatch')
            else:check(all(re.fullmatch(r'GSM\d+',x['id']) for x in rec),'Invalid GSM')
            (out/'Raw'/name).write_bytes(raw)
            ledger.append(dict(Accession=acc,Target=target,URL=url,Status='RETRIEVED',Records=len(rec),File='Raw/'+name,SHA256=sha(raw),Error=''))
            print(acc,target,'RETRIEVED',len(rec),flush=True);return rec
        except Exception as e:
            err=f'{type(e).__name__}: {e}';time.sleep(2**i)
    ledger.append(dict(Accession=acc,Target=target,URL=url,Status='FAILED',Records=0,File='',SHA256='',Error=err));print(acc,target,'FAILED',err,flush=True);return []

def main():
    check(PHASE.name.lower()=='phase 11','Place script in phase 11/Scripts')
    check(PROTOCOL.is_file(),'Missing Step83 protocol in phase 10/References')
    # Permit newline-only changes by normalizing CRLF; pin original content.
    raw=PROTOCOL.read_bytes();canonical=raw.replace(b'\r\n',b'\n')
    check(sha(canonical)==EXPECTED,'Protocol differs from distributed v1; review amendment before proceeding')
    out=PHASE/'Results'/'Step84'/('Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'))
    (out/'Raw').mkdir(parents=True,exist_ok=False)
    (out/'Step84_Frozen_Protocol.md').write_bytes(raw)
    print('STEP 84 - GEO METADATA ONLY (NO EXPRESSION OUTCOMES)',flush=True)
    print('PASS: Step83 protocol content hash',flush=True)
    ledger=[];series={};sample_records={};samples=[];summary=[];sets={}
    for acc in (*CANDIDATES,*EXISTING):
        r=fetch(acc,'self','SERIES',out,ledger)
        series[acc]=r[0]['attrs'] if r else {}
        sets[acc]=set(re.findall(r'GSM\d+', ' '.join(series[acc].get('Series_sample_id',[]))))
    for acc,(role,n) in CANDIDATES.items():
        r=fetch(acc,'gsm','SAMPLE',out,ledger);sample_records[acc]=r
        ids={x['id'] for x in r};a=series[acc]
        for x in r:
            b=x['attrs']; get=lambda k:' | '.join(b.get(k,[]))
            samples.append(dict(Series=acc,GSM=x['id'],Title=get('Sample_title'),Source=get('Sample_source_name_ch1'),Organism=get('Sample_organism_ch1'),Platform=get('Sample_platform_id'),Characteristics_JSON=json.dumps(b.get('Sample_characteristics_ch1',[]),ensure_ascii=False),Description_JSON=json.dumps(b.get('Sample_description',[]),ensure_ascii=False),Relations_JSON=json.dumps(b.get('Sample_relation',[]),ensure_ascii=False),Other_Series_JSON=json.dumps(b.get('Sample_series_id',[])),Patient_ID_REVIEW='',Condition_REVIEW='',Histology_REVIEW='',Review_Status='PENDING'))
        overlaps={other:sorted(ids&sets[other]) for other in sets if other!=acc}
        summary.append(dict(Series=acc,Role=role,Expected_Samples=n,Series_Declared_GSMs=len(sets[acc]),Sample_Metadata_Records=len(r),Exact_GSM_Inventory_Match=bool(ids) and ids==sets[acc] and len(ids)==n,Title=' | '.join(a.get('Series_title',[])),Platform=' | '.join(a.get('Series_platform_id',[])),PubMed_ID=' | '.join(a.get('Series_pubmed_id',[])),Declared_Design=' | '.join(a.get('Series_overall_design',[])),Supplementary_File_URLs_JSON=json.dumps(a.get('Series_supplementary_file',[])),Other_Series_GSM_Overlaps_JSON=json.dumps(overlaps),Eligibility='PENDING_MANUAL_REVIEW'))
    write(out/'Step84_Series_Inventory.csv',summary,list(summary[0]))
    fields=['Series','GSM','Title','Source','Organism','Platform','Characteristics_JSON','Description_JSON','Relations_JSON','Other_Series_JSON','Patient_ID_REVIEW','Condition_REVIEW','Histology_REVIEW','Review_Status']
    write(out/'Step84_Sample_Metadata_REVIEW.csv',samples,fields)
    write(out/'Step84_Request_Ledger.csv',ledger,['Accession','Target','URL','Status','Records','File','SHA256','Error'])
    dump(out/'Step84_Series_Attributes.json',series)
    report={'status':'PASS_METADATA_INVENTORY_ONLY' if all(x['Status']=='RETRIEVED' for x in ledger) and all(x['Exact_GSM_Inventory_Match'] for x in summary) and all(sets[a] for a in EXISTING) else 'REVIEW_INCOMPLETE_METADATA', 'summary':{'series_requested':5,'sample_metadata_requests':2,'request_status_counts':dict(Counter(x['Status'] for x in ledger)),'candidate_sample_counts':{a:len(r) for a,r in sample_records.items()},'candidate_declared_GSM_counts':{a:len(sets[a]) for a in CANDIDATES},'exact_GSM_overlaps':{a:{b:len(sets[a]&sets[b]) for b in sets if a!=b} for a in CANDIDATES},'verified_pairs':0,'accepted_cohorts':0,'expression_data_downloaded':False}, 'protocol_canonical_sha256':EXPECTED,'protocol_local_sha256':sha(raw),'script_sha256':sha(Path(__file__).read_bytes()),'output_hashes':{p.relative_to(out).as_posix():sha(p.read_bytes()) for p in sorted(out.rglob('*')) if p.is_file()},'limitations':['Metadata retrieval only. Pair IDs, LUAD histology, independent patients, provenance, coverage and technical covariates require review.','Exact GSM overlap is not sufficient to establish patient independence; compare study sources and donor identifiers including TCGA.','No expression files or supplementary files retrieved; availability and mapping are pending.','No confirmation or method evaluation outcomes accessed.']}
    dump(out/'Step84_Report.json',report)
    print('\n=== STEP 84 METADATA REPORT ===');print(json.dumps(report['summary'],indent=2));print('Status:',report['status']);print('Output:',out);print('NEXT: ADJUDICATE PAIRING AND COHORT ELIGIBILITY')

if __name__=='__main__':main()
