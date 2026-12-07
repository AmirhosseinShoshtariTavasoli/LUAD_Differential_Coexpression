"""Step91A: archive-only clinical metadata audit. No expression/holdout I/O.
Run in phase 12; --audit-only --archive-dir supports offline verification.
"""
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone
import argparse, csv, hashlib, io, json, zipfile, statistics
PHASE=Path(__file__).resolve().parent.parent
NAMES={
 'module':('Step90E_Final_Module_Review_Package.zip','e252b55024054fb3331693892bcca74341f71719c076a00b49fb83f68ba0b2b8'),
 'metadata':('Step84_Final_Review_Package.zip','afcfd641bd8742422b21e0e2c0fb56a9c6a9cf8cb736fd701cf41130d686847d'),
 'lock':('Step86_Input_Lock_Review_Package.zip','fd0728def2171a38f8f0def7a1d2ad0aa8ecc647b5b0f041f78ed2e16a2e31ae')}
def check(ok,msg):
 if not ok: raise RuntimeError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def unpack(p,expected):
 b=p.read_bytes();check(sha(b)==expected,'Archive hash mismatch: '+p.name)
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  d={}
  for n in z.namelist():
   if n.endswith(('/','\\')):continue
   n2=n.replace('\\','/');check(n2 not in d and '..' not in n2.split('/'),'Unsafe/duplicate archive member');d[n2]=z.read(n)
 return d
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def csv_bytes(rr):
 s=io.StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(rr[0]),lineterminator='\n');w.writeheader();w.writerows(rr);return s.getvalue().encode()
def audit_manifest(d,name):
 r=json.loads(d[name]);prefix=name.rpartition('/')[0];prefix=prefix+'/' if prefix else ''
 for n,h in r['output_hashes'].items():check(sha(d[prefix+n])==h,'Manifest mismatch '+n)
 return r,prefix

def audit(paths):
 d={k:unpack(paths[k],h) for k,(n,h) in NAMES.items()}
 e,_=audit_manifest(d['module'],'Step90E_Report.json');check(e['status']=='PASS_FINAL_MODULE_ARCHIVE_AUDIT' and e['modules']==34 and e['both_reject']==29 and not e['holdout_accessed'],'Unexpected Step90E state')
 l,_=audit_manifest(d['lock'],'Step86_Report.json');check(l['status']=='PASS_PRIMARY_INPUTS_LOCKED' and l['pairs']==77 and l['primary_edges']==198 and not l['holdout_accessed'],'Unexpected Step86 state')
 m=d['metadata'];c,base=audit_manifest(m,next(n for n in m if n.endswith('/Step84C_Report.json')))
 check(c['summary']['metadata_pairs']==77 and not c['summary']['expression_data_downloaded'],'Metadata report mismatch')
 pairs=rows(m[base+'Step84C_Pair_Map_REVIEW_ONLY.csv']);samples=rows(m[base+'Step84C_Sample_Map.csv']);locked=rows(d['lock']['Paired_Sample_Order.csv'])
 check(len(pairs)==len(locked)==77 and len(samples)==164,'Unexpected sample counts')
 bypid={r['Patient_Label']:r for r in pairs};bysample={r['GSM']:r for r in samples}
 check(len(bypid)==77 and len(bysample)==164,'Duplicate identifiers')
 out=[];used=set();ids=set()
 for i,p in enumerate(locked,1):
  pid=p['Patient_Label'];check(int(p['Pair_Index'])==i and pid not in ids,'Pair ordering/duplicate mismatch');ids.add(pid);q=bypid[pid]
  meta={}
  for cond,key in [('N','Normal_GSM'),('T','Tumor_GSM')]:
   g=p[key];check(g==q[key] and g not in used,'Sample identity mismatch');used.add(g);s=bysample[g]
   check(s['Patient_Label']==pid and s['Condition']==cond,'Sample condition mismatch');meta[cond]=json.loads(s['Characteristics_JSON'])
  for src,dst in [('age_at_diagnosis','Age'),('gender','Sex'),('smoking_status','Smoking')]:
   check(meta['N'][src]==meta['T'][src]==q[dst],'Covariate mismatch '+pid+' '+src)
  check(meta['T']['stage']==q['Stage'] and meta['N']['stage']=='NA','Stage metadata mismatch')
  age=int(q['Age']);sex=q['Sex'];sm=q['Smoking'];stage=q['Stage']
  check(0<age<120 and sex in ('male','female') and sm in ('never smoker','smoker','current smoker','NA') and stage in ('1A','1B','2A','2B','3A','3B','4','NA'),'Unexpected covariate encoding')
  out.append(dict(Pair_Index=i,Patient_Label=pid,Normal_GSM=p['Normal_GSM'],Tumor_GSM=p['Tumor_GSM'],Age=age,Sex=sex,Smoking_Original=sm,Smoking_Binary=('NEVER' if sm=='never smoker' else 'MISSING' if sm=='NA' else 'REPORTED_SMOKER'),Tumor_Stage=stage,Complete_Age_Sex_Smoking=str(sm!='NA')))
 check(len(used)==154 and ids==set(bypid),'Pair inventory mismatch')
 fields=['Age','Sex','Smoking_Original','Tumor_Stage'];counts=[]
 for field in fields:
  missing=sum(r[field]=='NA' for r in out);counts.append(dict(Covariate=field,Available=77-missing,Missing=missing,Total=77,Completeness=(77-missing)/77))
 for f in ('Tumor_Purity','Cell_Type_Composition','Technical_Batch'):
  counts.append(dict(Covariate=f,Available=0,Missing=77,Total=77,Completeness=0.0))
 cats=[dict(Covariate=k,Category=v,Count=n) for k in ('Sex','Smoking_Original','Smoking_Binary','Tumor_Stage') for v,n in sorted(Counter(r[k] for r in out).items())]
 a=[r['Age'] for r in out];rep=dict(status='PASS_COVARIATE_INVENTORY_REVIEW_REQUIRED',pairs=77,age_available=77,age_min=min(a),age_max=max(a),age_mean=statistics.mean(a),age_median=statistics.median(a),sex_counts=dict(Counter(r['Sex'] for r in out)),smoking_counts=dict(Counter(r['Smoking_Original'] for r in out)),stage_counts=dict(Counter(r['Tumor_Stage'] for r in out)),complete_age_sex_smoking=sum(r['Complete_Age_Sex_Smoking']=='True' for r in out),complete_all_four=sum(r['Smoking_Original']!='NA' and r['Tumor_Stage']!='NA' for r in out),paired_age_sex_smoking_disagreements=0,normal_stage_not_applicable=True,source_archives={k:h for k,(n,h) in NAMES.items()},expression_accessed=False,holdout_accessed=False,adjusted_analysis_performed=False,phase13_tuning_authorized=False)
 return out,counts,cats,rep
DESIGN='''# Proposed Step91 sensitivity design (review required)
No changes to frozen primary or secondary decisions. Post-primary analyses are descriptive sensitivity checks; the original n=77 cutoffs are not applicable to residual correlations or reduced samples without new calibration.
Age and sex: condition-specific linear residualization on the same matched patients, with intercept, centered/scaled age and sex indicator. Smoking: add a binary reported-smoker versus never-smoker indicator using complete cases only; retain original labels in the local covariate table. Do not equate unspecified smoker with current smoker. Report unadjusted effects on the identical complete-case subset to distinguish missingness from adjustment. No imputation. Check design rank and residual variances; report failures, do not selectively remove edges. Compare fixed edge signed mean and direction descriptively. Stage is a tumor-specific disease characteristic, not a baseline confounder; if used, label as descriptive stratification, not a causal adjustment. Small strata limit interpretation. Tumor purity, cell composition and batch identifiers not present in the archived sample characteristics; residual confounding remains. Matched patient leave-one-pair influence and alternative correlation/aggregation sensitivities follow separately. Do not tune Phase13 from these results. Holdout remains sealed.
'''
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);args=ap.parse_args()
 check(args.archive_dir is None or args.audit_only,'Custom archive directory requires audit-only')
 loc={'module':PHASE/'Results/Step90','metadata':PHASE.parent/'phase 11/Results','lock':PHASE.parent/'phase 11/Results/Step86'}
 paths={k:(args.archive_dir or loc[k])/n for k,(n,h) in NAMES.items()}
 rr,cc,cat,rep=audit(paths);print('PASS: three archive hashes, manifests, 77 frozen pairs and source covariates')
 if not args.audit_only:
  root=PHASE/'Results/Step91';root.mkdir(parents=True,exist_ok=True);pack=root/'Step91A_Covariate_Review_Package.zip';check(not pack.exists(),'Existing archive; do not overwrite')
  out=root/('Step91A_Run_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir()
  payload={'Covariate_Completeness.csv':csv_bytes(cc),'Covariate_Category_Counts.csv':csv_bytes(cat),'Proposed_Sensitivity_Design.md':DESIGN.encode()}
  local=csv_bytes(rr);(out/'Patient_Covariates_LOCAL_ONLY.csv').write_bytes(local);rep['local_covariate_sha256']=sha(local);rep['local_covariate_path']=str((out/'Patient_Covariates_LOCAL_ONLY.csv').relative_to(PHASE));rep['script_sha256']=sha(Path(__file__).read_bytes());rep['output_hashes']={n:sha(b) for n,b in payload.items()};payload['Step91A_Report.json']=json.dumps(rep,indent=2,allow_nan=False).encode()
  for n,b in payload.items():(out/n).write_bytes(b)
  with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
   for n,b in payload.items():z.writestr(n,b)
  print('UPLOAD:',pack)
 print(json.dumps(rep,indent=2));print('NEXT: review covariate design before descriptive adjustment; no holdout access')
if __name__=='__main__':main()
