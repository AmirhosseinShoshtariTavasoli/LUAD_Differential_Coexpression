"""Metadata-only replacement candidate audit. No expression retrieval or eligibility certification."""
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter, defaultdict
import argparse, csv, json, re
import Step84_Audit_Independent_Cohort_Metadata as a
import Step84B_Resolve_Cohort_Pairing_And_Overlap as b

PHASE=Path(__file__).resolve().parent.parent
check,sha=a.check,a.sha

def audit_prior(root,archive):
    f,r=b.load_archive(archive)
    p=root/'Step84B_Report.json'; rr=json.loads(p.read_text(encoding='utf-8'))
    check(rr['status']=='PASS_PAIRING_OVERLAP_REVIEW_REQUIRED','Step84B not accepted')
    check(rr['archive_sha256']==sha(archive.read_bytes()) and rr['step84_report_sha256']==b.REPORT_SHA and rr['protocol_sha256']==a.EXPECTED,'Upstream lineage mismatch')
    check(rr['script_sha256']==sha(Path(b.__file__).read_bytes()),'Step84B script changed')
    for name,h in rr['output_hashes'].items():
        q=(root/name).resolve();check(q.is_relative_to(root.resolve()) and q.is_file() and sha(q.read_bytes())==h,'Step84B output hash mismatch: '+name)
    s=rr['summary'];check(s['shared_patient_labels']==59 and s['GSE75037_pairs_without_exact_label_match']==24 and s['GSE140343_pairs']==49 and s['GSE32863_comparison_complete'] and not s['expression_data_downloaded'],'Unexpected prior summary')
    check(sha(a.PROTOCOL.read_bytes().replace(b'\r\n',b'\n'))==a.EXPECTED,'Original protocol changed')
    return f,rr,p

def parse_new(series,records):
    ids={x['id'] for x in records};declared=set(re.findall(r'GSM\d+',' '.join(series['Series_sample_id'])))
    check(len(records)==len(ids)==164 and ids==declared,'GSE40419 sample inventory mismatch')
    groups=defaultdict(dict);samples=[];pairs=[];unmatched=[];discrepancies=[]
    for x in records:
        attr=x['attrs']; t=b.single(attr,'Sample_title'); src=b.single(attr,'Sample_source_name_ch1');c=b.chars(attr)
        m=re.fullmatch(r'(LC_[CS]\d+)(_nor)?',t,re.I);check(m is not None,'Unexpected sample title: '+t)
        pid=m[1].upper();cond='N' if m[2] else 'T'
        check(b.single(attr,'Sample_organism_ch1')=='Homo sapiens' and b.single(attr,'Sample_platform_id')=='GPL11154','Unexpected organism/platform')
        check(src.casefold()==('adjacent lung normal cells' if cond=='N' else 'lung cancer cells'),'Source mismatch: '+t)
        check(cond not in groups[pid],'Duplicate condition: '+pid)
        row=dict(Patient_Label=pid,Condition=cond,GSM=x['id'],Title=t,Source=src,Characteristics_JSON=json.dumps(c,sort_keys=True),Relations_JSON=json.dumps(attr.get('Sample_relation',[])))
        groups[pid][cond]=(row,c);samples.append(row)
    for pid,d in sorted(groups.items()):
        if set(d)!={'T','N'}:
            unmatched.append(dict(Patient_Label=pid,Condition=next(iter(d)),GSM=next(iter(d.values()))[0]['GSM']));continue
        t,tc=d['T'];n,nc=d['N']; issues=[]
        for k in ('age_at_diagnosis','gender','smoking_status'):
            if not tc.get(k) or not nc.get(k):issues.append(k+': missing')
            elif tc[k].casefold()!=nc[k].casefold():issues.append(k+': mismatch')
        if issues:discrepancies.append(dict(Patient_Label=pid,Issues_JSON=json.dumps(issues)))
        pairs.append(dict(Patient_Label=pid,Tumor_GSM=t['GSM'],Normal_GSM=n['GSM'],Age=tc.get('age_at_diagnosis',''),Sex=tc.get('gender',''),Smoking=tc.get('smoking_status',''),Stage=tc.get('stage',''),Review_Status='COVARIATE_REVIEW' if issues else 'PENDING_PROVENANCE_REVIEW'))
    check(Counter(x['Condition'] for x in samples)=={'T':87,'N':77},'Unexpected group counts')
    check(len(pairs)==77 and len(unmatched)==10 and all(x['Condition']=='T' for x in unmatched),'Unexpected pairing count')
    return samples,pairs,unmatched,discrepancies

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);args=p.parse_args()
    root=args.run.resolve();archive=PHASE/'Results'/'Step84_Metadata_Package.zip';f,rr,prior=audit_prior(root,archive)
    out=PHASE/'Results'/'Step84C'/('Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));(out/'Raw').mkdir(parents=True,exist_ok=False)
    print('STEP 84C - REPLACEMENT COHORT METADATA AUDIT (NO EXPRESSION)',flush=True)
    print('PASS: original protocol, Step84 archive and Step84B hashes; 59 shared labels',flush=True)
    ledger=[];sr=a.fetch('GSE40419','self','SERIES',out,ledger);rec=a.fetch('GSE40419','gsm','SAMPLE',out,ledger)
    samples=[];pairs=[];unmatched=[];issues=[];overlaps={};error=None
    try:
        check(bool(sr and rec),'Incomplete retrieval')
        samples,pairs,unmatched,issues=parse_new(sr[0]['attrs'],rec)
        old=json.loads(f['Step84_Series_Attributes.json']);ids={x['GSM'] for x in samples}
        overlaps={g:len(ids&set(re.findall(r'GSM\d+',' '.join(v.get('Series_sample_id',[]))))) for g,v in old.items()}
    except (RuntimeError,KeyError,ValueError) as e:error=str(e);print('REVIEW:',error,flush=True)
    for name,rows,fields in [('Sample_Map',samples,['Patient_Label','Condition','GSM','Title','Source','Characteristics_JSON','Relations_JSON']),('Pair_Map_REVIEW_ONLY',pairs,['Patient_Label','Tumor_GSM','Normal_GSM','Age','Sex','Smoking','Stage','Review_Status']),('Unmatched_Samples',unmatched,['Patient_Label','Condition','GSM']),('Covariate_Discrepancies',issues,['Patient_Label','Issues_JSON'])]:a.write(out/f'Step84C_{name}.csv',rows,fields)
    a.write(out/'Step84C_Request_Ledger.csv',ledger,['Accession','Target','URL','Status','Records','File','SHA256','Error'])
    notes='''# Metadata-only proposed role amendment (pending freeze)\nOriginal protocol retained unmodified. Exclude GSE75037 from confirmatory roles because 59 shared patient labels and related collection provenance imply possible donor reuse; remaining 24 below threshold. Candidate replacement: GSE40419 (87 tumors, 77 adjacent normals; Korean cohort, Seo et al. 2012, https://pmc.ncbi.nlm.nih.gov/articles/PMC3483540/). Proposed primary role: confirmatory frozen 200-edge family; GSE140343 (49 pairs, Xu et al. 2020, https://pubmed.ncbi.nlm.nih.gov/32649877/) reserved as separate untouched algorithm holdout. Roles subject to provenance, pairing, assay and prior-use review before expression access. Exact GSM checks do not prove donor independence. Retain all other protocol endpoints, error controls and simulation requirements. No expression download.\n'''
    (out/'Step84C_Proposed_Amendment_REVIEW_ONLY.md').write_text(notes,encoding='utf-8')
    summary=dict(replacement_candidate='GSE40419',samples=len(samples),metadata_pairs=len(pairs),unmatched_samples=len(unmatched),pairs_with_covariate_review=len(issues),exact_GSM_overlaps=overlaps,accepted_cohorts=0,expression_data_downloaded=False,error=error)
    report=dict(status='PASS_REPLACEMENT_METADATA_REVIEW_REQUIRED' if error is None else 'REVIEW_INCOMPLETE',summary=summary,step84B_report_sha256=sha(prior.read_bytes()),protocol_sha256=a.EXPECTED,script_sha256=sha(Path(__file__).read_bytes()),output_hashes={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in sorted(out.rglob('*')) if p.is_file()})
    a.dump(out/'Step84C_Report.json',report);print('\n=== STEP 84C REPORT ===');print(json.dumps(summary,indent=2));print('Status:',report['status']);print('Output:',out);print('NEXT: FINAL PROVENANCE REVIEW AND FREEZE; NO EXPRESSION YET')
if __name__=='__main__':main()
