"""Metadata-only holdout gate. No expression retrieval, parsing or analysis."""
import argparse, csv, io, json, hashlib, re, zipfile, datetime
from pathlib import Path
import numpy as np
import Step94B_Freeze_Algorithm_And_Evaluation as B
PHASE=Path(__file__).resolve().parent.parent
C_SHA='5642c5e37f694026fdcd56d40f624814595a39a78a759a8f44e2a4517e4530dc'
B_SHA='342f4dde7c6d595e491f59b335d16e0efe566761b6c69dc67dc1ad42ccba6ad9'
META_SHA='6fa5b7663995b8b27e58110bb7c11301fe978593031e78c85ae588a40c4016d3'
FINAL_SHA='afcfd641bd8742422b21e0e2c0fb56a9c6a9cf8cb736fd701cf41130d686847d'
LOCK_SHA='d2c97aa67fcd1abbdc39112809e2ae4a57fb3e133af56097d853e7f339a71a23'
require=B.require
sha=B.A.sha
digest=B.A.digest
rows=B.A.rows

def members(p,h):
    require(sha(p)==h,'Archive hash mismatch: '+p.name)
    with zipfile.ZipFile(p) as z:
        names=[n.replace('\\','/') for n in z.namelist()];require(len(names)==len(set(names)),'Duplicate members')
        return {n:z.read(o) for n,o in zip(names,z.namelist())}

def unique_member(d,suffix):
    k=[k for k in d if k.endswith(suffix)];require(len(k)==1,'Ambiguous member '+suffix);return k[0]

def verify_report(d,suffix):
    k=unique_member(d,suffix);r=json.loads(d[k]);prefix=k[:-len(suffix)]
    for name,h in r['output_hashes'].items():require(digest(d[prefix+name])==h,'Metadata hash mismatch '+name)
    for row in rows(d[prefix+'Step'+suffix.split('_')[0][4:]+'_Request_Ledger.csv']):
        require(row['Status']=='RETRIEVED' and digest(d[prefix+row['File']])==row['SHA256'],'Ledger mismatch')
    return r

def attrs(text,tag):
    return re.findall(r'^!'+re.escape(tag)+r' = (.+)$',text,re.M)

def one(text,tag):
    x=attrs(text,tag);require(len(x)==1,'Missing or ambiguous '+tag);return x[0]

def audit(base,meta,final,lock=None):
    c,cf=B.read_archive(base/'Step94C_Fresh_Simulation_Review_Package.zip',C_SHA,'Step94C_Report.json')
    b,bf=B.read_archive(base/'Step94B_Algorithm_Freeze_Review_Package.zip',B_SHA,'Step94B_Report.json')
    require(c['freeze_sha256']==B_SHA and c['code_hashes']==b['code_hashes']==B.code_hashes(),'Frozen code mismatch')
    require(bf['Step94B_Frozen_Protocol.md'].decode()==B.PROTOCOL,'Protocol mismatch')
    for r in (b,c):
        require(r['algorithm_frozen'] and not r['holdout_accessed'] and not r['primary_cohort_used_for_tuning'] and not r['performance_claim_authorized'],'Firewall violation')
    require(c['replicates']==700 and c['rows']==14000 and c['seed']==9403026,'Fresh simulation count mismatch')
    require(b['genes']==1000 and b['reference_graphs']==12 and b['selected_edge_records']==59940 and b['community_records']==12000,'Frozen graph count mismatch')
    a=members(meta,META_SHA);f=members(final,FINAL_SHA)
    ar=verify_report(a,'Step84_Report.json');br=verify_report(f,'Step84B_Report.json');cr=verify_report(f,'Step84C_Report.json')
    require(all(not r['summary']['expression_data_downloaded'] for r in (ar,br,cr)),'Metadata firewall mismatch')
    require(br['archive_sha256']==META_SHA and br['step84_report_sha256']==digest(a['Step84_Report.json']) and cr['step84B_report_sha256']==digest(f[unique_member(f,'Step84B_Report.json')]),'Metadata lineage mismatch')
    prior=[r for r in rows(f[unique_member(f,'Step84B_Candidate_Pair_Map_REVIEW_ONLY.csv')]) if r['Series']=='GSE140343']
    require(len(prior)==49,'Frozen pair count mismatch')
    if lock is not None:
        lp=lock/'Step84D_Report.json';require(sha(lp)==LOCK_SHA,'Step84D report mismatch');lr=json.loads(lp.read_text(encoding='utf-8'))
        require(lr['holdout']=='GSE140343' and lr['holdout_pairs']==49 and lr['prior_non_use_investigator_attested'] and not lr['expression_content_accessed'],'Prior freeze mismatch')
        for k,h in lr['output_hashes'].items():require(sha(lock/k)==h,'Step84D output mismatch '+k)
        frozen=rows((lock/'Step84D_GSE140343_Frozen_Pairs.csv').read_bytes())
        require([(x['Patient_Label'],x['Tumor_GSM'],x['Normal_GSM']) for x in frozen]==[(x['Patient_Label'],x['Tumor_GSM'],x['Normal_GSM']) for x in prior],'Pair lock differs')
    series=a['Raw/GSE140343_self_brief.soft'].decode().replace('\r\n','\n');sample=a['Raw/GSE140343_gsm_brief.soft'].decode().replace('\r\n','\n')
    require(one(series,'Series_pubmed_id')=='32649877' and one(series,'Series_platform_id')=='GPL20795','Provenance mismatch')
    records={}; by={}; filenames=set()
    for s in sample.split('^SAMPLE = ')[1:]:
        gsm=s.splitlines()[0];require(gsm not in records and gsm==one(s,'Sample_geo_accession'),'Duplicate or invalid GSM')
        title=one(s,'Sample_title');m=re.fullmatch(r'RNA-seq_(LADC|normal_lung)(\d+)',title);require(m is not None,'Unexpected title '+title)
        condition='T' if m[1]=='LADC' else 'N';label=m[2];url=one(s,'Sample_supplementary_file_1');name=url.rsplit('/',1)[1];fm=re.fullmatch(re.escape(gsm)+r'_(\d+)([TN])\.gtf\.gz',name)
        require(fm is not None and fm[2]==condition,'File identity mismatch '+gsm)
        require(one(s,'Sample_source_name_ch1')==('LUAD' if condition=='T' else 'Clinical normal lung tissue') and one(s,'Sample_platform_id')=='GPL20795' and one(s,'Sample_organism_ch1')=='Homo sapiens','Sample provenance mismatch '+gsm)
        require(one(s,'Sample_series_id')=='GSE140343' and one(s,'Sample_data_row_count')=='0','Unexpected sample source')
        require(name not in filenames and (label,condition) not in by,'Duplicate filename or title label');filenames.add(name)
        rec=dict(Patient_Label=label,File_Patient_Label=fm[1],Condition=condition,GSM=gsm,Title=title,Filename=name,URL=url.replace('ftp://','https://',1));records[gsm]=rec;by[label,condition]=rec
    require(len(records)==100 and set(records)==set(attrs(series,'Series_sample_id')),'Sample universe mismatch')
    require(sum(x['Condition']=='T' for x in records.values())==51,'Tumor count mismatch')
    out=[];used=set();ids=set()
    for p in prior:
        label=p['Patient_Label'];t=by[label,'T'];n=by[label,'N'];require(t['GSM']==p['Tumor_GSM'] and n['GSM']==p['Normal_GSM'] and t['File_Patient_Label']==n['File_Patient_Label'],'Dual-label pairing mismatch '+label)
        require(t['File_Patient_Label'] not in ids,'Repeated file patient label');ids.add(t['File_Patient_Label']);used.update([t['GSM'],n['GSM']]);out.append(dict(Patient_Label=label,File_Patient_Label=t['File_Patient_Label'],Tumor_GSM=t['GSM'],Normal_GSM=n['GSM'],Tumor_File=t['Filename'],Normal_File=n['Filename'],Tumor_URL=t['URL'],Normal_URL=n['URL']))
    unmatched=[x for k,x in records.items() if k not in used];require(len(used)==98 and len(unmatched)==2 and all(x['Condition']=='T' and (x['Patient_Label'],'N') not in by for x in unmatched),'Unmatched sample mismatch')
    old=set()
    for key in ('GSE19804','GSE32863','GSE31210','GSE75037'):
        old.update(attrs(a[f'Raw/{key}_self_brief.soft'].decode().replace('\r\n','\n'),'Series_sample_id'))
    old.update(attrs(f[unique_member(f,'GSE40419_self_brief.soft')].decode().replace('\r\n','\n'),'Series_sample_id'))
    require(not set(records)&old,'GSM overlap')
    print('PASS: frozen algorithm and simulations; metadata hashes and ledgers; 49 dual-label pairs, 2 unmatched tumors, zero exact GSM overlap',flush=True)
    return out,unmatched,one(series,'Series_supplementary_file')

def main():
    p=argparse.ArgumentParser();p.add_argument('--attest-holdout-unused',action='store_true');p.add_argument('--audit-upload-directory');a=p.parse_args()
    if a.audit_upload_directory:
        q=Path(a.audit_upload_directory);audit(q,q/'Step84_Metadata_Package.zip',q/'Step84_Final_Review_Package.zip');return
    require(a.attest_holdout_unused,'Confirm holdout expression and outcomes have not previously been used')
    base=PHASE/'Results/Step94';meta=PHASE.parent/'phase 11/Results';pack=base/'Step94D1_Holdout_Metadata_Review_Package.zip';require(not pack.exists(),'Preserve earlier archive')
    pairs,unmatched,url=audit(base,meta/'Step84_Metadata_Package.zip',meta/'Step84_Final_Review_Package.zip',meta/'Step84D')
    out=base/('Step94D1_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    B.B.write_csv(out/'Step94D1_Frozen_File_Pairs.csv',pairs);B.B.write_csv(out/'Step94D1_Unmatched_Samples.csv',unmatched)
    (out/'Step94D1_Design.md').write_text('Metadata only. GSE140343, Xu et al. PMID 32649877, Shanghai Institute of Materia Medica; 49 dual-label matched pairs. Separate study provenance and no exact GSM overlap are not proof of donor independence. GTF files may contain transcript-level features only; inspect schema and stop for technical amendment if gene-level FPKM is absent. No expression acquisition, differential correlations, mapping changes, or algorithm tuning in this step. Next gate: opaque acquisition and technical schema inventory.\n',encoding='utf-8')
    B.package(out,pack,'Step94D1_Report.json',dict(status='PASS_HOLDOUT_METADATA_REVIEW_REQUIRED',pairs=len(pairs),unmatched_tumors=len(unmatched),dual_label_pairs=len(pairs),exact_gsm_overlap=0,source_format='GTF.gz',series_source_url=url,freeze_sha256=B_SHA,fresh_archive_sha256=C_SHA,metadata_archive_sha256=META_SHA,final_metadata_archive_sha256=FINAL_SHA,role_lock_report_sha256=LOCK_SHA,script_sha256=sha(Path(__file__)),algorithm_frozen=True,holdout_expression_accessed=False,holdout_expression_downloaded=False,primary_cohort_used_for_tuning=False,performance_claim_authorized=False,prior_nonuse_attested=True))
if __name__=='__main__':main()
