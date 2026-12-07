"""Step90B: metadata-only mapping of original 1,000-gene module universe.
Uses same identifier adjudication rules as Step85C3 and the archived HGNC snapshot.
No expression matrices, correlations, or holdout data are opened. Review only.
"""
import argparse, csv, io, json, hashlib, zipfile, time, datetime as dt, importlib.util
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
PHASE=Path(__file__).resolve().parent.parent
SHA90A='f20c49c3ba249cfeded75e6745c15ba9524e2fba33b829ec8b711de39cbdf32e'
SHAINV='2feaaabfce7e72ac305e024735144554dbaaddf87934fa61ceda018d5b06a1f0'
SHAMAP='f275a46ae26681fdadf833f7d3d3338d79db9106bb9a21705a3f73bf50415510'
SHA89='9808022a7a67310eb4f77c7dcd286c1330206b64c1499b9a8bd36da600e08cf9'
SHA46='72d8a045fb4ba52437d6ce580dacbb6ee0999e1f6f8332145e3ee50df63b1522'
MAPPING_SCRIPT_SHA='07c69db7713fdbb7eaea34b22e073b7cef6f77c618c39c7cb6ca3e340b7dce25'
SOURCE='5a9282117c1566f231074a1b285bf113793d38d26c38336eb05131e598bedecc'
FREEZE='20384bcc7175d4966b9d0d023709dfbaa78abb3c89708b26ee09076f82b49eb9'
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def read_rows(b,sep=','): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter=sep))
def csv_bytes(rows,fields):
    b=io.StringIO(newline='');w=csv.DictWriter(b,fieldnames=fields);w.writeheader();w.writerows(rows);return b.getvalue().encode('utf-8')
def js(b): return (json.dumps(b,indent=2)+'\n').encode()
def load(p,expected,report_name,count):
    b=p.read_bytes();check(sha(b)==expected,'Archive hash mismatch: '+str(p))
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=z.namelist();check(len(names)==len(set(names)),'Duplicate ZIP names')
        r=json.loads(z.read(report_name));m=r['output_hashes'];check(len(m)==count and set(names)==set(m)|{report_name},'Archive manifest mismatch')
        o={k:z.read(k) for k in m};check(all(sha(o[k])==v for k,v in m.items()),'Output hash mismatch')
    return r,o

def memberships(o):
    headers=read_rows(o['Candidate_Table_Headers.csv']); index={r['Member']:r for r in headers}
    def source(name):
        h=index[name];b=o[h['Projected_Identifier_File']];rs=read_rows(b);check(len(rs)==int(h['Rows_Projected']),'Projection count mismatch');return rs,h
    focus,h1=source('Results/Step43/Step43_All_Focus_Module_Genes.csv')
    orig,h2=source('Results/Step41/Step41_Discovery_Module_Memberships.csv')
    n,h3=source('Results/Step37C/Step37C_GSE19804_Normal_Raw_Beta10_Membership.csv')
    t,h4=source('Results/Step37C/Step37C_GSE19804_Tumor_Raw_Beta10_Membership.csv')
    k=lambda r:tuple(r[x] for x in ('Method','Condition','Discovery_Module','Gene_Symbol'))
    f=set(map(k,focus));d=set(map(k,orig));check(len(f)==len(focus)==3320 and len(d)==len(orig)==3505 and f<=d,'Focus module membership mismatch')
    mods=defaultdict(set)
    for m,c,l,g in f:mods[(m,c,l)].add(g)
    # Each focus module must match the complete original membership, not a subset.
    for mod,gs in mods.items():check(gs=={x[3] for x in d if x[:3]==mod},'Truncated original module '+str(mod))
    check(Counter(x[:2] for x in mods)=={('Weighted_Leiden_2pct','Normal'):8,('Weighted_Leiden_2pct','Tumor'):8,('WGCNA_Beta10','Normal'):10,('WGCNA_Beta10','Tumor'):8},'Module inventory mismatch')
    genes=sorted({x[3] for x in f});check(len(genes)==1000 and set(genes)=={r['Gene_Symbol'] for r in n}=={r['Gene_Symbol'] for r in t} and len(n)==len(t)==1000,'Universe mismatch')
    return genes,mods,sorted(f),[h1,h2,h3,h4]

def coverage(mods,summary,exact):
    good={r['Frozen_Gene'] for r in summary if int(r['Supported_Rows'])>0}
    full={r['Frozen_Gene'] for r in summary if r['Status']=='REVIEW_SUPPORTED'}
    out=[]
    for (m,c,l),gs in sorted(mods.items()):
        out.append(dict(Method=m,Condition=c,Discovery_Module=l,Original_Size=len(gs),Exact_Symbol_Genes=len(gs&exact),Supported_Genes=len(gs&good),Fully_Supported_Genes=len(gs&full),Supported_Fraction=len(gs&good)/len(gs),Unresolved_Genes='|'.join(sorted(gs-good))))
    return out,good

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--phase90a',type=Path,default=PHASE/'Results/Step90/Step90A_Module_Input_Review_Package.zip');ap.add_argument('--inventory',type=Path,default=PHASE.parent/'phase 11/Results/Step85C2/Step85C2_Feature_Review_Package.zip');ap.add_argument('--mapping',type=Path,default=PHASE.parent/'phase 11/Results/Step85C3/Step85C3_Mapping_Review_Package.zip');ap.add_argument('--mapping-script',type=Path,default=PHASE.parent/'phase 11/Scripts/Step85C3_Reconcile_Gene_Identifiers.py');ap.add_argument('--offline-preview',action='store_true',help='Only verify archived inputs and report initial exact coverage; no output package');a=ap.parse_args()
    r,o=load(a.phase90a,SHA90A,'Step90A_Report.json',26);check(r['phase4_archive_sha256']==SHA46 and r['step89_archive_sha256']==SHA89 and not any(r[k] for k in ('new_expression_accessed','holdout_accessed','module_statistics_computed','module_membership_frozen')),'Step90A lineage mismatch')
    genes,mods,f,headers=memberships(o)
    ir,iv=load(a.inventory,SHAINV,'Step85C2_Report.json',3);mr,mv=load(a.mapping,SHAMAP,'Step85C3_Report.json',21)
    check(ir['source_sha256']==mr['source_sha256']==SOURCE and ir['freeze_report_sha256']==mr['freeze_report_sha256']==FREEZE and mr['inventory_archive_sha256']==SHAINV,'Mapping lineage mismatch')
    check(not ir['correlations_computed'] and not ir['holdout_accessed'] and not mr['expression_accessed'] and not mr['holdout_accessed'],'Prior report flags mismatch')
    rows=read_rows(iv['Step85C2_Feature_Inventory.csv']);check(len(rows)==36742 and len({r['Row'] for r in rows})==36742,'Inventory mismatch')
    exact=set(genes)&{r['gene'] for r in rows};check(len(exact)==944,'Exact coverage changed')
    ledger=json.loads(mv['Reference_Ledger.json']);check(len(ledger)==18 and all(sha(mv[x['file']])==x['sha256'] and len(mv[x['file']])==x['bytes'] for x in ledger),'Original reference ledger mismatch')
    print('PASS: 26 module, 3 inventory, 21 mapping hashes, 18 reference ledger entries; 34 complete focus modules, 3320 memberships, 1000 genes, 944 exact labels',flush=True)
    if a.offline_preview:return
    # Import the exact previously used identifier-reconciliation implementation.
    check(sha(a.mapping_script.read_bytes())==MAPPING_SCRIPT_SHA,'Step85C3 mapping script differs from reviewed implementation')
    spec=importlib.util.spec_from_file_location('mapping85c3',a.mapping_script);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    hb=mv['Raw/hgnc_complete_set.txt'];hgnc=old.csvrows(hb,'\t');check(len(hgnc)==45601,'HGNC snapshot mismatch')
    # Reuse cached records, fetch only new relevant Entrez identifiers. No expression retrieval.
    ncbi={};newfiles={};newledger=[]
    for n,b in mv.items():
        if n.startswith('Raw/NCBI_Gene_') and n.endswith('.xml'):ncbi.update(old.parse_gene_xml(b))
    check(len(ncbi)==161,'Cached NCBI count mismatch')
    gs=set(genes)
    ids={h['entrez_id'] for h in hgnc if h['status']=='Approved' and h['entrez_id'].isdigit() and gs&({h['symbol']}|old.split(h.get('prev_symbol'))|old.split(h.get('alias_symbol')))}
    missing=sorted(ids-set(ncbi));print('NCBI target IDs:',len(ids),'cached:',len(ids&set(ncbi)),'new:',len(missing),flush=True)
    for i in range(0,len(missing),10):
        batch=missing[i:i+10];data=urlencode(dict(db='gene',id=','.join(batch),retmode='xml',tool='ModuleIdentifierAudit')).encode();b=old.fetch(old.EFETCH,data);parsed=old.parse_gene_xml(b);check(set(parsed)==set(batch),'Incomplete or unexpected NCBI records: '+str(batch));ncbi.update(parsed)
        n=f'Raw_New/NCBI_Gene_{i//10:03}.xml';newfiles[n]=b;newledger.append(dict(file=n,url=old.EFETCH,requested_ids=batch,returned_ids=sorted(parsed),sha256=sha(b),bytes=len(b)));print('NCBI new',i+len(batch),'/',len(missing),flush=True);time.sleep(.4)
    check(ids<=set(ncbi),'Incomplete authoritative records')
    summary,candidates=old.reconcile(rows,genes,hgnc,ncbi)
    cov,good=coverage(mods,summary,exact)
    retained=[r for r in candidates if r['Status']=='REVIEW_SUPPORTED'];check(len({r['Row'] for r in retained})==len(retained),'Supported row shared by multiple genes')
    prior=read_rows(mv['Candidate_Feature_Map_REVIEW_ONLY.csv']);prior_set={(r['Frozen_Gene'],r['Row']) for r in prior if r['Status']=='REVIEW_SUPPORTED'};curr_set={(r['Frozen_Gene'],r['Row']) for r in retained};prior_genes={r['Frozen_Gene'] for r in prior};delta=[dict(Frozen_Gene=g,Row=i,Change='REMOVED_FROM_MODULE_MAPPING') for g,i in sorted(prior_set-curr_set)]+[dict(Frozen_Gene=g,Row=i,Change='ADDED_IN_MODULE_MAPPING') for g,i in sorted(curr_set-prior_set) if g in prior_genes]
    out=dict(newfiles);out['New_Reference_Ledger.json']=js(newledger);out['Original_Module_Source_Projections.json']=js(headers)
    out['Original_Focus_Memberships.csv']=csv_bytes([dict(zip(('Method','Condition','Discovery_Module','Gene_Symbol'),x)) for x in f],['Method','Condition','Discovery_Module','Gene_Symbol']);out['Original_Gene_Universe.csv']=csv_bytes([{'Gene_Symbol':g} for g in genes],['Gene_Symbol'])
    out['Module_Gene_Mapping_REVIEW_ONLY.csv']=csv_bytes(summary,list(summary[0]));out['Module_Feature_Map_REVIEW_ONLY.csv']=csv_bytes(candidates,list(candidates[0]));out['Module_Coverage_REVIEW_ONLY.csv']=csv_bytes(cov,list(cov[0]));out['Prior_Edge_Mapping_Differences_REVIEW_ONLY.csv']=csv_bytes(delta,['Frozen_Gene','Row','Change'])
    report=dict(status='COMPLETE_MODULE_MAPPING_REVIEW_REQUIRED',modules=34,original_memberships=3320,universe=1000,exact_symbols=len(exact),genes_with_supported_rows=len(good),supported_feature_rows=len(retained),gene_status_counts=dict(Counter(r['Status'] for r in summary)),unresolved_genes=sorted(gs-good),min_module_coverage=min(r['Supported_Fraction'] for r in cov),modules_full_coverage=sum(r['Supported_Genes']==r['Original_Size'] for r in cov),prior_edge_mapping_differences=len(delta),prior_edge_mapping_unchanged_on_disk=True,ncbi_target_ids=len(ids),ncbi_cached_target_ids=len(ids)-len(missing),ncbi_new_records=len(missing),step90a_archive_sha256=SHA90A,inventory_archive_sha256=SHAINV,prior_mapping_archive_sha256=SHAMAP,hgnc_snapshot_sha256=sha(hb),mapping_script_sha256=MAPPING_SCRIPT_SHA,source_sha256=SOURCE,script_sha256=sha(Path(__file__).read_bytes()),module_mapping_frozen=False,module_analysis_authorized=False,expression_accessed=False,holdout_accessed=False,phase13_tuning_authorized=False,output_hashes={k:sha(v) for k,v in out.items()})
    out['Step90B_Report.json']=js(report);package=PHASE/'Results/Step90/Step90B_Module_Mapping_Review_Package.zip';package.parent.mkdir(parents=True,exist_ok=True);check(not package.exists(),'Existing package; preserve first run')
    with zipfile.ZipFile(package,'x',zipfile.ZIP_DEFLATED) as z:
        for k,v in sorted(out.items()):z.writestr(k,v)
    print(json.dumps({k:v for k,v in report.items() if k!='output_hashes'},indent=2));print('UPLOAD:',package);print('NEXT: adjudicate module coverage and freeze preservation design; no new module outcomes')
if __name__=='__main__':main()
