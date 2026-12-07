"""Outcome-blind GSE40419 feature inventory; no expression summaries or correlations."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, zipfile, datetime, collections, re
import Step85B_Calibrate_Paired_Differential_Correlation as old
import Step85B4_Calibrate_Global_Directional_Replication as global_test

PHASE=Path(__file__).resolve().parent.parent
FIELDS=['gene','accession','chrom','start','end','strand']
FREEZE='20384bcc7175d4966b9d0d023709dfbaa78abb3c89708b26ee09076f82b49eb9'
SOURCE='5a9282117c1566f231074a1b285bf113793d38d26c38336eb05131e598bedecc'

def check(x,m):
    if not x: raise RuntimeError(m)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def write_csv(p,fields,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def inventory(source,headers):
    check(len(headers)==len(set(headers)),'Duplicate header')
    idx=[headers.index(k) for k in FIELDS]
    result=[]
    with gzip.open(source,'rt',encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f,delimiter='\t'); actual=[v.strip().strip('"') for v in next(r)]
        check(actual==headers,'Header differs from structural report')
        for i,row in enumerate(r,1):
            check(len(row)==len(headers),f'Row width mismatch at {i}')
            result.append(dict(Row=i,**{k:row[j].strip() for k,j in zip(FIELDS,idx)}))
    return result

def summarize(rows,genes):
    by=collections.defaultdict(list); ac=collections.Counter(); base=collections.Counter(); empty=collections.Counter(); loci=collections.defaultdict(set)
    for r in rows:
        for k in FIELDS:
            if r[k].lower() in ('','na','nan','---','null'): empty[k]+=1
        by[r['gene']].append(r); ac[r['accession']]+=1; base[re.sub(r'\.\d+$','',r['accession'])]+=1
        loci[r['gene']].add((r['chrom'],r['strand']))
    counts=[]
    for g in genes:
        hits=by.get(g,[])
        counts.append(dict(Frozen_Gene=g,Exact_Symbol_Rows=len(hits),Unique_Accessions=len({r['accession'] for r in hits}),Chromosome_Strand_Loci=len(loci[g]),Status='NO_EXACT_MATCH' if not hits else 'SINGLE_ROW' if len(hits)==1 else 'MULTIPLE_ROWS_REVIEW'))
    return counts,dict(feature_rows=len(rows),distinct_nonempty_gene_labels=len({r['gene'] for r in rows if r['gene'].lower() not in ('','na','nan','---','null')}),distinct_accessions=len(ac),duplicate_accession_labels=sum(v>1 for v in ac.values()),duplicate_unversioned_accessions=sum(v>1 for v in base.values()),gene_labels_with_multiple_rows=sum(len(v)>1 for v in by.values()),missing_annotation_fields=dict(empty),frozen_genes=len(genes),exact_symbol_covered=sum(c['Exact_Symbol_Rows']>0 for c in counts),exact_symbol_single_row=sum(c['Exact_Symbol_Rows']==1 for c in counts),exact_symbol_multiple_rows=sum(c['Exact_Symbol_Rows']>1 for c in counts),missing_exact_symbols=[c['Frozen_Gene'] for c in counts if not c['Exact_Symbol_Rows']])

def provenance(meta):
    with zipfile.ZipFile(meta) as z:
        n=[x for x in z.namelist() if x.endswith('GSE40419_gsm_brief.soft')]; check(len(n)==1,'Metadata file missing')
        raw=z.read(n[0]).decode('utf-8-sig')
    blocks=re.split(r'(?m)^\^SAMPLE = ',raw)[1:]; lines=[]; n=0
    for b in blocks:
        p=[s.split(' = ',1)[1] for s in b.splitlines() if s.startswith('!Sample_data_processing = ')]
        check(any('file includes RPKM values for each sample' in s for s in p) and any('normalized by RPKM' in s for s in p),'RPKM semantics not confirmed for '+b.splitlines()[0])
        n+=1;lines.extend(p)
    check(n==164,'Unexpected sample metadata count')
    return {'records_confirmed':n,'processing_statements':sorted(set(lines)),'source':'GSE40419 archived GEO GSM metadata','scale':'RPKM as deposited; log2(RPKM+1) frozen for later processing','geo_reference':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM993751'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--run',type=Path,required=True);a=ap.parse_args()
    run=a.run if a.run.is_absolute() else PHASE/a.run
    links=old.verify(); fp=PHASE/'Results/Step85B5/Step85B5_Report.json'; fr=read(fp)
    check(sha(fp)==FREEZE and fr['status']=='PASS_METHOD_FREEZE_TECHNICAL_QC_ONLY','Frozen report mismatch')
    check(all(fr[k]==v for k,v in links.items()),'Source lineage mismatch')
    check(sha(fp.parent/'Step85B5_Frozen_Statistical_Amendment.md')==fr['amendment_sha256'],'Amendment mismatch')
    qpath=run/'Step85C_Structure_Report.json'; q=read(qpath)
    check(q['status']=='PASS_STRUCTURE_MAPPING_REVIEW_REQUIRED' and q['frozen_method_report_sha256']==FREEZE and q['source_sha256']==SOURCE,'Structural report lineage mismatch')
    check(q['matched_sample_columns']==q['unique_matched_samples']==164 and q['data_rows']==36742 and q['row_width_counts']=={'170':36742},'Structural inventory mismatch')
    check(q['gzip_payload_read_to_eof'] and q['numeric_counts_evaluated'] and not any(q[k] for k in ['invalid_numeric_cells','missing_cells','nonfinite_cells','negative_cells','correlations_computed','group_summaries_computed','holdout_accessed']),'QC or access mismatch')
    source=PHASE/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz';check(sha(source)==SOURCE,'Source hash mismatch')
    edges=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv';genes=global_test.graph(edges)[0];check(sha(edges)==fr['edge_sha256'],'Graph hash mismatch')
    meta=PHASE/'Results/Step84_Final_Review_Package.zip'; role=read(PHASE/'Results/Step84D/Step84D_Report.json'); check(sha(meta)==role['source_archive_sha256'],'Metadata archive mismatch')
    prov=provenance(meta)
    headers=q['header_fields'];check(len(headers)==170 and q['non_sample_headers']==FIELDS,'Feature header mismatch')
    rows=inventory(source,headers);check(len(rows)==36742,'Unexpected feature row count')
    coverage,summary=summarize(rows,genes)
    out=PHASE/'Results/Step85C2'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    write_csv(out/'Step85C2_Feature_Inventory.csv',['Row']+FIELDS,rows)
    write_csv(out/'Step85C2_Frozen_Gene_Coverage.csv',list(coverage[0]),coverage)
    (out/'Step85C2_Scale_Provenance.json').write_text(json.dumps(prov,indent=2)+'\n',encoding='utf-8')
    report=dict(status='PASS_INVENTORY_MAPPING_REVIEW_REQUIRED',**summary,scale_metadata_records=prov['records_confirmed'],source_sha256=SOURCE,freeze_report_sha256=FREEZE,structural_report_sha256=sha(qpath),edge_sha256=sha(edges),expression_values_exported=False,group_summaries_computed=False,correlations_computed=False,holdout_accessed=False,technical_QC_complete=False,differential_outcome_access_authorized=False,output_hashes={p.name:sha(p) for p in out.iterdir()})
    (out/'Step85C2_Report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    package=out.parent/'Step85C2_Feature_Review_Package.zip';check(not package.exists(),'Review archive already exists; preserve or rename prior archive')
    with zipfile.ZipFile(package,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2));print('Output:',out);print('UPLOAD:',package);print('NEXT: reconcile RefSeq identifiers and freeze gene-level aggregation; NO DIFFERENTIAL OUTCOMES')
if __name__=='__main__':main()
