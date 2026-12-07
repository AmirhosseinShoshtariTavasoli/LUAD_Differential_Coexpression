"""Step84B: metadata-only pair audit and shared-provenance overlap check.
Requires Step84_Metadata_Package.zip in phase 11/Results. No expression data.
"""
from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict, Counter
import argparse, csv, hashlib, io, json, re, zipfile
import Step84_Audit_Independent_Cohort_Metadata as prev

PHASE = Path(__file__).resolve().parent.parent
REPORT_SHA = '32f75a52d02eecb8dfcf38ca410e14a96ca2ae447e92c9a8ad55536486f4ab13'
check, sha = prev.check, prev.sha

def load_archive(path):
    with zipfile.ZipFile(path) as z:
        check(z.testzip() is None,'ZIP CRC failure')
        names=[n.replace('\\','/') for n in z.namelist() if not n.endswith(('/','\\'))]
        check(len(names)==len(set(names)) and all(not n.startswith('/') and '..' not in n.split('/') for n in names),'Unsafe/duplicate archive members')
        f={n.replace('\\','/'):z.read(n) for n in z.namelist() if not n.endswith(('/','\\'))}
    check(sha(f['Step84_Report.json'])==REPORT_SHA,'Unexpected Step84 report')
    r=json.loads(f['Step84_Report.json']); check(r['status']=='PASS_METADATA_INVENTORY_ONLY','Wrong upstream status')
    check(set(f)==set(r['output_hashes'])|{'Step84_Report.json'},'Archive inventory mismatch')
    for n,h in r['output_hashes'].items(): check(sha(f[n])==h,'Hash mismatch: '+n)
    ledger=list(csv.DictReader(io.StringIO(f['Step84_Request_Ledger.csv'].decode('utf-8-sig'))))
    check(len(ledger)==7 and all(x['Status']=='RETRIEVED' and sha(f[x['File']])==x['SHA256'] for x in ledger),'Ledger mismatch')
    check(sha(f['Step84_Frozen_Protocol.md'].replace(b'\r\n',b'\n'))==prev.EXPECTED,'Protocol mismatch')
    return f,r

def chars(a):
    return {k.strip().lower():v.strip() for x in a.get('Sample_characteristics_ch1',[]) if ':' in x for k,v in [x.split(':',1)]}

def single(a,k):
    v=a.get(k,[]);check(len(v)==1,'Expected single attribute: '+k);return v[0]

def pair_candidates(f):
    samples=[]; pairs=[]; unmatched=[]; cov=[]
    series=json.loads(f['Step84_Series_Attributes.json'])
    for g,platform,n in [('GSE75037','GPL6884',166),('GSE140343','GPL20795',100)]:
        raw=prev.soft_text(f['Raw/'+g+'_gsm_brief.soft']);records=prev.parse(raw)
        ids={x['id'] for x in records}; declared=set(re.findall(r'GSM\d+',' '.join(series[g]['Series_sample_id'])))
        check(len(records)==len(ids)==n and ids==declared and all(x['type']=='SAMPLE' for x in records),'Sample inventory mismatch: '+g)
        groups=defaultdict(dict); tally=Counter()
        for x in records:
            a=x['attrs']; t=single(a,'Sample_title'); src=single(a,'Sample_source_name_ch1'); c=chars(a)
            check(single(a,'Sample_platform_id')==platform and single(a,'Sample_organism_ch1')=='Homo sapiens','Platform/organism mismatch')
            if g=='GSE75037':
                m=re.fullmatch(r'([A-Za-z0-9]+)_([NT])',t);check(m is not None,'Unexpected title '+t); pid,condition=m.groups()
                check((src,c.get('histology'))==(('Lung cancer','Adenocarcinoma') if condition=='T' else ('Non-malignant lung','Non-malignant')),'Histology/source mismatch '+t)
            else:
                m=re.fullmatch(r'RNA-seq_(LADC|normal_lung)(\d+)',t);check(m is not None,'Unexpected title '+t); kind,pid=m.groups();condition='T' if kind=='LADC' else 'N'
                desc=single(a,'Sample_description');check((src,desc)==(('LUAD','lung adenocarcinoma') if condition=='T' else ('Clinical normal lung tissue','paired normal for sample LADC_'+pid)),'Pair description mismatch '+t)
            check(condition not in groups[pid],'Duplicate condition for '+pid)
            row=dict(Series=g,Patient_Label=pid,Condition=condition,GSM=x['id'],Title=t,Source=src,Characteristics_JSON=json.dumps(c,sort_keys=True),Histology='LUAD' if condition=='T' else 'ADJACENT_NON_TUMOR')
            groups[pid][condition]=(row,c);samples.append(row);tally.update(c.keys())
        for pid,d in sorted(groups.items()):
            if set(d)!={'N','T'}:
                unmatched.append(dict(Series=g,Patient_Label=pid,Condition=next(iter(d)),GSM=next(iter(d.values()))[0]['GSM'],Reason='NO_MATCHED_PARTNER'));continue
            normal,nc=d['N'];tumor,tc=d['T'];fields=['age (yrs)','gender','race','smoker'] if g=='GSE75037' else ['age']
            check(all(nc.get(k)==tc.get(k) for k in fields),'Paired covariate discrepancy: '+g+' '+pid)
            pairs.append(dict(Series=g,Patient_Label=pid,Tumor_GSM=tumor['GSM'],Normal_GSM=normal['GSM'],Tumor_Title=tumor['Title'],Normal_Title=normal['Title'],Age=tc.get('age (yrs)',tc.get('age','')),Sex=tc.get('gender',''),Smoking=tc.get('smoker',''),Race=tc.get('race',''),Stage=tc.get('stage',''),Overlap_Status='PENDING_INDEPENDENCE_REVIEW'))
        cov.extend(dict(Series=g,Covariate=k,Sample_Records_With_Field=v,Total_Sample_Records=n) for k,v in sorted(tally.items()))
    check(Counter(x['Series'] for x in pairs)=={'GSE75037':83,'GSE140343':49},'Pair count mismatch')
    check({(x['Series'],x['Patient_Label']) for x in unmatched}=={('GSE140343','43'),('GSE140343','58')},'Unexpected unmatched labels')
    return samples,pairs,unmatched,cov

def compare_32863(records, f, pairs):
    declared=set(re.findall(r'GSM\d+',' '.join(json.loads(f['Step84_Series_Attributes.json'])['GSE32863']['Series_sample_id'])))
    check(len(records)==len(declared) and {x['id'] for x in records}==declared,'GSE32863 sample inventory mismatch')
    old=[]; groups=defaultdict(list)
    for x in records:
        a=x['attrs'];t=single(a,'Sample_title');m=re.fullmatch(r'(Lung adenocarcinoma|Adjacent non-tumor lung tissue)\s+(.+?)_([NT])\s*\(expression\)',t,re.I)
        check(m is not None,'Unrecognized GSE32863 title: '+t)
        label=m[2].strip().upper(); cond=m[3].upper();check((cond=='T')==(m[1].lower()=='lung adenocarcinoma'),'Old title condition conflict')
        old.append(dict(GSM=x['id'],Title=t,Patient_Label=label,Condition=cond,Characteristics_JSON=json.dumps(chars(a),sort_keys=True)))
        groups[label].append((cond,x['id'],t))
    overlap=[]
    for p in pairs:
        if p['Series']!='GSE75037':continue
        hits=groups.get(p['Patient_Label'].upper(),[])
        if hits:
            p['Overlap_Status']='SHARED_LABEL_AND_PROVENANCE_EXCLUDE_PENDING_REVIEW'
            overlap.append(dict(Patient_Label=p['Patient_Label'],GSE75037_Tumor=p['Tumor_GSM'],GSE75037_Normal=p['Normal_GSM'],GSE32863_Matches_JSON=json.dumps(hits),Interpretation='Potential shared donor; not verified unique patient ID'))
        else:p['Overlap_Status']='NO_EXACT_LABEL_MATCH_IN_GSE32863_NOT_PROOF_OF_INDEPENDENCE'
    return old,overlap

def save(out,name,rows,fields=None):
    prev.write(out/('Step84B_'+name+'.csv'),rows,fields or list(rows[0]))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--offline',action='store_true',help='Test archived pairing only; not eligibility');ap.add_argument('--archive',type=Path,default=PHASE/'Results'/'Step84_Metadata_Package.zip');ap.add_argument('--out-root',type=Path,default=PHASE/'Results'/'Step84B');args=ap.parse_args()
    print('STEP 84B - METADATA PAIRING AND PROVENANCE OVERLAP AUDIT (NO EXPRESSION)',flush=True)
    f,r=load_archive(args.archive);samples,pairs,unmatched,cov=pair_candidates(f)
    print('PASS: 12 manifest hashes, 7 ledger hashes, 83 + 49 matched pairs, 2 unmatched tumors',flush=True)
    out=args.out_root/('Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));(out/'Raw').mkdir(parents=True,exist_ok=False)
    ledger=[];old=[];overlap=[];compared=False;error=None
    if not args.offline:
        records=prev.fetch('GSE32863','gsm','SAMPLE',out,ledger)
        if records:
            try:old,overlap=compare_32863(records,f,pairs);compared=True
            except RuntimeError as e:error=str(e);print('REVIEW:',error)
    save(out,'Candidate_Sample_Map',samples);save(out,'Candidate_Pair_Map_REVIEW_ONLY',pairs);save(out,'Unmatched_Samples',unmatched);save(out,'Covariate_Inventory',cov)
    save(out,'GSE32863_Patient_Label_Inventory',old,['GSM','Title','Patient_Label','Condition','Characteristics_JSON'])
    save(out,'Shared_Patient_Labels_REVIEW_ONLY',overlap,['Patient_Label','GSE75037_Tumor','GSE75037_Normal','GSE32863_Matches_JSON','Interpretation'])
    save(out,'Request_Ledger',ledger,['Accession','Target','URL','Status','Records','File','SHA256','Error'])
    notes='''# Cohort provenance review\nGSE75037: British Columbia Cancer Research Centre / EDRN / Canary Foundation, processed at UT Southwestern (Girard et al. 2016, PMID 27354471, https://pmc.ncbi.nlm.nih.gov/articles/PMC5492382/).\nGSE32863: Vancouver General Hospital and British Columbia Cancer Agency Tumor Tissue Repository, EDRN (Selamat et al. 2012, PMID 22613842, https://pmc.ncbi.nlm.nih.gov/articles/PMC3396362/).\nGSE140343: Chinese LUAD cohort, Xu et al. 2020, PMID 32649877 (https://pubmed.ncbi.nlm.nih.gov/32649877/); associated proteomics are not independent patients.\nShared source and patient labels are strong evidence of possible donor reuse; lack of identical GSM IDs is not evidence of independence. No exact-label match is not proof of independence either. Full GSE32863 metadata comparison is required; other original cohorts and TCGA donor-level independence not established. No expression downloaded or inspected. Candidate roles must remain pending until adjudication; any replacement must be frozen by dated protocol amendment before outcome access.\n'''
    (out/'Step84B_Provenance_Review.md').write_text(notes,encoding='utf-8')
    summary={'metadata_pairs':dict(Counter(p['Series'] for p in pairs)),'unmatched_samples':len(unmatched),'GSE32863_metadata_records':len(old),'GSE32863_comparison_complete':compared,'shared_patient_labels':len(overlap) if compared else None,'GSE75037_pairs_without_exact_label_match':83-len(overlap) if compared else None,'GSE140343_pairs':49,'cohorts_accepted':0,'expression_data_downloaded':False,'comparison_error':error}
    report={'status':'PASS_PAIRING_OVERLAP_REVIEW_REQUIRED' if compared else 'REVIEW_COMPARISON_INCOMPLETE','summary':summary,'step84_report_sha256':REPORT_SHA,'archive_sha256':sha(args.archive.read_bytes()),'protocol_sha256':prev.EXPECTED,'script_sha256':sha(Path(__file__).read_bytes()),'output_hashes':{p.relative_to(out).as_posix():sha(p.read_bytes()) for p in sorted(out.rglob('*')) if p.is_file()}}
    prev.dump(out/'Step84B_Report.json',report)
    print('\n=== STEP 84B REPORT ===');print(json.dumps(summary,indent=2));print('Status:',report['status']);print('Output:',out);print('NEXT: COHORT INDEPENDENCE ADJUDICATION AND PROTOCOL AMENDMENT IF REQUIRED; NO EXPRESSION YET')
if __name__=='__main__':main()
