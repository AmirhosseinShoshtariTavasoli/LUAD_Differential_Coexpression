"""Metadata-only candidate reconciliation. No expression or holdout access.
Requires Python standard library and network access to HGNC and NCBI EFetch.
The report is for review, not a mapping freeze or automatic authorization.
"""
import argparse, csv, io, json, hashlib, zipfile, re, time, datetime as dt
from collections import defaultdict, Counter
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode
import xml.etree.ElementTree as ET
PHASE=Path(__file__).resolve().parent.parent
HGNC='https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'
EFETCH='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
EDGE='882f0b03290995f1c5fe32783a44f195ea6cd216d67b39ab0dfdaa91cbe06eb7'
SOURCE='5a9282117c1566f231074a1b285bf113793d38d26c38336eb05131e598bedecc'
FREEZE='20384bcc7175d4966b9d0d023709dfbaa78abb3c89708b26ee09076f82b49eb9'
def sha(b): return hashlib.sha256(b).hexdigest()
def check(x,m):
    if not x: raise RuntimeError(m)
def csvrows(b,sep=','): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter=sep))
def split(v): return {s.strip() for s in (v or '').split('|') if s.strip()}
def base(v): return re.sub(r'\.\d+$','',v.strip())
def fetch(url,data=None):
    for i in range(3):
        try:
            req=Request(url,data=data,headers={'User-Agent':'GeneIdentifierAudit/1.0','Accept':'*/*'})
            with urlopen(req,timeout=120) as r: return r.read()
        except Exception:
            if i==2: raise
            time.sleep(2**i)
def write_csv(p,rows,fields):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def parse_gene_xml(b):
    root=ET.fromstring(b); out={}
    for g in root.findall('.//Entrezgene'):
        gid=g.findtext('./Entrezgene_track-info/Gene-track/Gene-track_geneid')
        sym=g.findtext('./Entrezgene_gene/Gene-ref/Gene-ref_locus') or ''
        acc={base(x.text) for x in g.findall('.//Gene-commentary_accession') if x.text and re.fullmatch(r'(?:NM|NR|XM|XR)_\d+(?:\.\d+)?',x.text)}
        if gid: out[gid]=(sym,acc)
    return out

def reconcile(rows,genes,hgnc,ncbi):
    official=defaultdict(set); prev=defaultdict(set); aliases=defaultdict(set); hacc=defaultdict(set); nacc=defaultdict(set); records={}
    for h in hgnc:
        if h.get('status')!='Approved': continue
        hid=h['hgnc_id'];records[hid]=h;official[h['symbol']].add(hid)
        for s in split(h.get('prev_symbol')): prev[s].add(hid)
        for s in split(h.get('alias_symbol')): aliases[s].add(hid)
        for a in split(h.get('refseq_accession')): hacc[base(a)].add(hid)
        for a in ncbi.get(h.get('entrez_id',''),('',set()))[1]: nacc[a].add(hid)
    def targets(s): return official.get(s) or prev.get(s) or aliases.get(s) or set()
    global_counts=Counter(base(r['accession']) for r in rows)
    candidates=[];summ=[]; gene_hids={g:targets(g) for g in genes}; hid_count=Counter(h for hs in gene_hids.values() if len(hs)==1 for h in hs)
    for g in genes:
        hs=gene_hids[g]; subset=[]
        if len(hs)==1:
            hid=next(iter(hs)); h=records[hid]; gid=h.get('entrez_id',''); ns=ncbi.get(gid,('',set()))[0]; current=h['symbol']
            for r in rows:
                s=r['gene'];a=base(r['accession']); label=targets(s); hx=hacc.get(a,set());nx=nacc.get(a,set()); acc=hx|nx
                if not (hid in label or hid in acc or s==g): continue
                flags=[]
                if label!={hid}: flags.append('LABEL_UNRESOLVED_OR_CONFLICT')
                if acc!={hid}: flags.append('ACCESSION_UNSUPPORTED_OR_CONFLICT')
                if global_counts[a]!=1: flags.append('ACCESSION_REPEATED_IN_SOURCE')
                if hid_count[hid]!=1: flags.append('FROZEN_SYMBOL_COLLISION')
                if ns!=current: flags.append('NCBI_HGNC_SYMBOL_DISAGREE_OR_MISSING')
                evidence='EXACT_CURRENT' if s==current else 'PREVIOUS_SYMBOL' if hid in prev.get(s,set()) else 'ALIAS' if hid in aliases.get(s,set()) else 'OTHER'
                subset.append(dict(Frozen_Gene=g,Approved_Symbol=current,HGNC_ID=hid,Entrez_ID=gid,NCBI_Symbol=ns,Label_Evidence=evidence,HGNC_Accession_Match=int(hid in hx),NCBI_Accession_Match=int(hid in nx),Global_Accession_Count=global_counts[a],Status='REVIEW_SUPPORTED' if not flags else 'REVIEW_FLAGGED',Flags='|'.join(flags),**r))
            supported=[r for r in subset if r['Status']=='REVIEW_SUPPORTED']; loci={(r['chrom'],r['strand']) for r in supported}
            if len(loci)>1:
                for r in supported: r['Status']='REVIEW_FLAGGED';r['Flags']='MULTIPLE_CHROM_STRAND_LOCI'
            elif supported and max(int(r['start']) for r in supported)>min(int(r['end']) for r in supported):
                for r in supported: r['Status']='REVIEW_FLAGGED';r['Flags']='NO_COMMON_GENOMIC_INTERVAL'
            ok=sum(r['Status']=='REVIEW_SUPPORTED' for r in subset)
            status='REVIEW_SUPPORTED' if ok and ok==len(subset) else 'REVIEW_PARTIAL' if ok else 'REVIEW_UNRESOLVED'
        else:
            current='';hid='|'.join(sorted(hs));gid='';ok=0;status='REVIEW_FROZEN_SYMBOL_AMBIGUOUS_OR_UNKNOWN'
        summ.append(dict(Frozen_Gene=g,Approved_Symbol=current,HGNC_ID=hid,Entrez_ID=gid,Candidate_Rows=len(subset),Supported_Rows=ok,Status=status)); candidates.extend(subset)
    return summ,candidates

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--archive',type=Path,default=PHASE/'Results/Step85C2/Step85C2_Feature_Review_Package.zip');ap.add_argument('--edges',type=Path,default=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv');a=ap.parse_args()
    archive=a.archive.read_bytes();edges=a.edges.read_bytes();check(sha(edges)==EDGE,'Frozen edge hash differs'); graph=csvrows(edges);genes=sorted({r[k] for r in graph for k in ('Gene_A','Gene_B')});check(len(graph)==200 and len(genes)==153,'Unexpected graph size')
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        report=json.loads(z.read('Step85C2_Report.json'));check(report['status']=='PASS_INVENTORY_MAPPING_REVIEW_REQUIRED','Incorrect inventory report');check(report['source_sha256']==SOURCE and report['freeze_report_sha256']==FREEZE and report['edge_sha256']==EDGE,'Lineage mismatch');check(not report['correlations_computed'] and not report['group_summaries_computed'] and not report['holdout_accessed'],'Prior outcome access');check(len(report['output_hashes'])==3,'Unexpected manifest');
        for name,h in report['output_hashes'].items(): check(sha(z.read(name))==h,'Hash mismatch '+name)
        rows=csvrows(z.read('Step85C2_Feature_Inventory.csv'))
    check(len(rows)==36742 and len({r['Row'] for r in rows})==36742,'Inventory row mismatch');print('PASS: inventory hashes, frozen graph and source lineage',flush=True)
    out=PHASE/'Results/Step85C3'/('Run_'+dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False);raw=out/'Raw';raw.mkdir()
    hb=fetch(HGNC);(raw/'hgnc_complete_set.txt').write_bytes(hb);hgnc=csvrows(hb,'\t');check(len(hgnc)>30000 and {'symbol','status','prev_symbol','alias_symbol','refseq_accession','entrez_id','hgnc_id'}<=set(hgnc[0]),'HGNC schema mismatch');print('HGNC records',len(hgnc),flush=True)
    ids=sorted({h['entrez_id'] for h in hgnc if h['status']=='Approved' and h['entrez_id'].isdigit() and set(genes)&({h['symbol']}|split(h.get('prev_symbol'))|split(h.get('alias_symbol')))})
    ncbi={}; ledger=[dict(file='Raw/hgnc_complete_set.txt',url=HGNC,sha256=sha(hb),bytes=len(hb))]
    for i in range(0,len(ids),10):
        batch=ids[i:i+10];data=urlencode(dict(db='gene',id=','.join(batch),retmode='xml',tool='GeneIdentifierAudit')).encode();b=fetch(EFETCH,data); name=f'Raw/NCBI_Gene_{i//10:03}.xml';(out/name).write_bytes(b);parsed=parse_gene_xml(b);check(set(parsed)<=set(batch),'Unexpected NCBI IDs');ncbi.update(parsed);ledger.append(dict(file=name,url=EFETCH,requested_ids=batch,returned_ids=sorted(parsed),sha256=sha(b),bytes=len(b)));print('NCBI',i+len(batch),'/',len(ids),'returned',len(parsed),flush=True);time.sleep(.4)
    summary,candidates=reconcile(rows,genes,hgnc,ncbi);fields=['Frozen_Gene','Approved_Symbol','HGNC_ID','Entrez_ID','NCBI_Symbol','Label_Evidence','HGNC_Accession_Match','NCBI_Accession_Match','Global_Accession_Count','Status','Flags','Row','gene','accession','chrom','start','end','strand'];write_csv(out/'Candidate_Feature_Map_REVIEW_ONLY.csv',candidates,fields);write_csv(out/'Frozen_Gene_Mapping_Summary.csv',summary,list(summary[0]));(out/'Reference_Ledger.json').write_text(json.dumps(ledger,indent=2),encoding='utf-8')
    good={r['Frozen_Gene'] for r in summary if r['Status']=='REVIEW_SUPPORTED'}; partial={r['Frozen_Gene'] for r in summary if r['Supported_Rows']>0}; count=lambda gs:sum(r['Gene_A'] in gs and r['Gene_B'] in gs for r in graph)
    result=dict(status='REVIEW_MAPPING_CANDIDATES_ONLY',gene_status_counts=dict(Counter(r['Status'] for r in summary)),genes_with_supported_rows=len(partial),fully_supported_candidate_genes=len(good),fully_supported_candidate_edges=count(good),edges_with_at_least_one_supported_row_per_endpoint=count(partial),unresolved_genes=sorted(set(genes)-partial),partial_genes=sorted(partial-good),ncbi_requested=len(ids),ncbi_returned=len(ncbi),inventory_archive_sha256=sha(archive),edge_sha256=EDGE,source_sha256=SOURCE,freeze_report_sha256=FREEZE,mapping_frozen=False,expression_accessed=False,holdout_accessed=False,differential_outcome_access_authorized=False,output_hashes={str(p.relative_to(out)).replace('\\','/'):sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'Step85C3_Report.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8'); package=out.parent/'Step85C3_Mapping_Review_Package.zip';check(not package.exists(),'Existing archive; preserve or rename before rerunning')
    with zipfile.ZipFile(package,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob('*')):
            if p.is_file(): z.write(p,p.relative_to(out))
    print(json.dumps({k:v for k,v in result.items() if k!='output_hashes'},indent=2));print('UPLOAD:',package);print('NEXT: review candidates and freeze aggregation; no differential outcomes')
if __name__=='__main__':main()
