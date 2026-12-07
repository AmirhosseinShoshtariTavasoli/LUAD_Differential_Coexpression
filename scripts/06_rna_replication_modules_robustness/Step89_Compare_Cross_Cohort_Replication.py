"""Step89: descriptive comparison of archived Step44 and frozen Step88 edges.
No expression matrices, new p-values, module analysis, or holdout access.
"""
from pathlib import Path
import argparse, csv, io, json, zipfile, hashlib, datetime
from collections import Counter
import numpy as np
from scipy.stats import rankdata
PHASE=Path(__file__).resolve().parent.parent
SHA44='882f0b03290995f1c5fe32783a44f195ea6cd216d67b39ab0dfdaa91cbe06eb7'
SHA87='071e45b8c2ffd6ba7edd771456d155730e41059f1cc918c00af523ca1ab88bfa'
SHA88='d1a83ef7f253f1a749f06344eede0d08ef580207cab37e3133e0e5cc60593f00'
SHA88_REPORT='0ef7665e00dad4848e2520a2cb10d6a9e3225b37ba5cc9b14d7b66bc119383e7'
COLS={'GSE32863_RAW':'Validation_Raw_Delta_R','GSE32863_BATCH':'Validation_Batch_Delta_R','GSE32863_BATCH_BEADCHIP':'Validation_Batch_x_Beadchip_Delta_R'}
def req(c,m):
    if not c: raise ValueError(m)
def digest(b):return hashlib.sha256(b).hexdigest()
def sha(p):return digest(p.read_bytes())
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def close(a,b):return np.allclose(a,b,rtol=1e-10,atol=1e-12)
def archive(p,h,report):
    req(sha(p)==h,'Archive hash mismatch: '+str(p))
    with zipfile.ZipFile(p) as z:
        req(z.testzip() is None and len(z.namelist())==len(set(z.namelist())),'Bad zip')
        d={k:z.read(k) for k in z.namelist()}
    r=json.loads(d[report]);req(set(d)==set(r['output_hashes'])|{report},'Inventory mismatch')
    req(all(digest(d[k])==v for k,v in r['output_hashes'].items()),'Output hash mismatch')
    return r,d

def audit(p44,p87,p88):
    req(sha(p44)==SHA44,'Discovery archive changed')
    a=rows(p44.read_bytes());r87,d87=archive(p87,SHA87,'Step87_Report.json');r,d=archive(p88,SHA88,'Step88_Report.json')
    req(digest(d['Step88_Report.json'])==SHA88_REPORT and r['step87_archive_sha256']==sha(p87),'Report lineage mismatch')
    req(r['local_matrix_sha256']==r87['local_matrix_sha256'] and r['global_decision']==r87['global_decision']=='REJECT_H0','Frozen result mismatch')
    req(not any(r[k] for k in ('holdout_accessed','module_analysis_performed','phase13_tuning_authorized','decisions_changed','p_values_computed')),'Firewall violation')
    b=rows(d['Step88_All_Edge_Uncertainty.csv']);old=rows(d87['Step87_Frozen_Edge_Results.csv']);conf=rows(d['Step88_Confirmed_Edges.csv'])
    req(len(a)==len(b)==len(old)==200 and [int(q['Discovery_Rank']) for q in a]==list(range(1,201)),'Family count/order mismatch')
    req(len({tuple(sorted((q['Gene_A'],q['Gene_B']))) for q in a})==200,'Duplicate edge')
    req(all(all(q[k]==e[k] for k in e) for q,e in zip(b,old)),'Step87 values changed')
    req(all(all(q[k]==e[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R')) for q,e in zip(a,b)),'Discovery identity mismatch')
    req(Counter(q['Secondary_Status'] for q in b)=={'CONFIRMED':20,'NOT_CONFIRMED':178,'UNTESTABLE_MAPPING':2},'Unexpected decision counts')
    req([int(q['Discovery_Rank']) for q in b if q['Secondary_Status']=='UNTESTABLE_MAPPING']==[21,26],'Unexpected exclusions')
    req(conf==sorted([q for q in b if q['Secondary_Status']=='CONFIRMED'],key=lambda q:-float(q['Directional_T'])),'Confirmed subset mismatch')
    for q,e in zip(a,b):
        x=float(q['Discovery_Delta_R']);v=np.array([float(q[c]) for c in COLS.values()]);sg=int(e['Discovery_Sign'])
        req(np.isfinite(v).all() and np.all(abs(v)<=2) and sg in (-1,1) and sg==np.sign(x),'Invalid archived effect')
        req((q['Direction_Agrees_All_Validation_Variants']=='True')==bool(np.all(sg*v>0)),'Historical direction flag mismatch')
        if e['Secondary_Status']=='UNTESTABLE_MAPPING':continue
        lo,hi=map(float,(e['Aligned_Delta_R_Descriptive_L95'],e['Aligned_Delta_R_Descriptive_U95']));delta=float(e['Delta_R']);t=float(e['Directional_T'])
        req(close(sg*delta,float(e['Aligned_Delta_R'])) and -2<=lo<=hi<=2 and 19800<=int(e['Bootstrap_Valid'])<=20000,'Invalid uncertainty record')
        req(e['Secondary_Status']==('CONFIRMED' if t>=r['secondary_cutoff'] else 'NOT_CONFIRMED'),'Secondary threshold mismatch')
    print('PASS: archive hashes, lineage, 200 edge identities, all Step87 fields and all 20 confirmed edges')
    return a,b,r

def pearson(a,b):
    a=np.asarray(a);b=np.asarray(b)
    if len(a)<2 or np.std(a)==0 or np.std(b)==0:return None
    return float(np.corrcoef(a,b)[0,1])
def compare(a,b):
    merged=[]
    for q,e in zip(a,b):
        o=dict(e);o.update({k:q[v] for k,v in COLS.items()});o['Old_Raw_Pointwise_CI_Low']=q['Validation_Raw_CI_Low'];o['Old_Raw_Pointwise_CI_High']=q['Validation_Raw_CI_High'];o['Old_Raw_Pointwise_CI_Support']=q['Validation_Pointwise_CI_Excludes_Zero_Same_Direction'];o['Old_All_Variants_Agree']=q['Direction_Agrees_All_Validation_Variants'];o['All_Validation_Variants_And_New_Agree']='UNTESTABLE_MAPPING' if e['Secondary_Status']=='UNTESTABLE_MAPPING' else str(o['Old_All_Variants_Agree']=='True' and float(e['Aligned_Delta_R'])>0);merged.append(o)
    good=[q for q in merged if q['Secondary_Status']!='UNTESTABLE_MAPPING'];n=len(good)
    data={'GSE19804_DISCOVERY':np.array([float(q['Discovery_Delta_R']) for q in good]),**{k:np.array([float(q[k]) for q in good]) for k in COLS},'GSE40419':np.array([float(q['Delta_R']) for q in good])};sg=np.sign(data['GSE19804_DISCOVERY']);summary=[]
    for k,v in data.items():
        summary.append(dict(Cohort_Variant=k,Common_Edges=n,Aligned_Mean=float(np.mean(sg*v)),Direction_Agrees=int(sum(sg*v>0)),Direction_Opposes=int(sum(sg*v<0)),Direction_Zero=int(sum(v==0)),Agreement_Fraction=float(np.mean(sg*v>0))))
    pairwise=[]
    names=list(data)
    for i,k in enumerate(names):
        for l in names[i+1:]:
            x,y=data[k],data[l];pairwise.append(dict(Cohort_Variant_A=k,Cohort_Variant_B=l,Common_Edges=n,Same_Nonzero_Direction=int(sum(x*y>0)),Pearson_Delta_R=pearson(x,y),Spearman_Delta_R=pearson(rankdata(x),rankdata(y)),Pearson_Aligned_Delta_R=pearson(sg*x,sg*y),Spearman_Aligned_Delta_R=pearson(rankdata(sg*x),rankdata(sg*y))))
    conf=[q for q in good if q['Secondary_Status']=='CONFIRMED'];report=dict(common_edges=n,original_family=len(merged),old_all_variants_and_new_agree=sum(q['All_Validation_Variants_And_New_Agree']=='True' for q in good),confirmed_edges=len(conf),confirmed_old_all_variants_agree=sum(q['Old_All_Variants_Agree']=='True' for q in conf),confirmed_old_raw_pointwise_CI_support=sum(q['Old_Raw_Pointwise_CI_Support']=='True' for q in conf),new_pointwise_intervals_support=sum(float(q['Aligned_Delta_R_Descriptive_L95'])>0 for q in good),new_pointwise_intervals_oppose=sum(float(q['Aligned_Delta_R_Descriptive_U95'])<0 for q in good),holdout_accessed=False,phase13_tuning_authorized=False,p_values_computed=False,module_analysis_performed=False,notes='Common eligible discovery-selected edge set; descriptive comparisons only. Shared genes induce dependence; no independent-edge p-values. Old GSE32863 variants reuse patients and are not independent replications. Signed effect concordance may reflect frozen direction mix; aligned-magnitude correlations reported separately. Earlier pointwise intervals not multiplicity adjusted. No changes to Step87/88 decisions.')
    req(n==198 and report['old_all_variants_and_new_agree']==143 and report['confirmed_old_all_variants_agree']==17 and report['confirmed_old_raw_pointwise_CI_support']==13,'Unexpected cross-cohort comparison')
    return merged,summary,pairwise,conf,report

def write(p,rr):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test-dir',type=Path);args=ap.parse_args();p=args.self_test_dir
    p44=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv';p87=PHASE/'Results/Step87/Step87_Edge_Inference_Review_Package.zip';p88=PHASE/'Results/Step88/Step88_Uncertainty_Review_Package.zip'
    if p:p44,p87,p88=[p/q.name for q in (p44,p87,p88)]
    a,b,r=audit(p44,p87,p88);m,s,pw,c,r89=compare(a,b)
    req(close(pearson([1,2,3],[3,2,1]),-1) and close(pearson(rankdata([1,1,3]),rankdata([2,2,4])),1),'Correlation smoke failure')
    r89.update(status='COMPLETE_CROSS_COHORT_REPLICATION_REVIEW_REQUIRED',step44_sha256=sha(p44),step87_archive_sha256=sha(p87),step88_archive_sha256=sha(p88),script_sha256=sha(Path(__file__)),cohort_summary=s,pairwise_summary=pw)
    if not p:
        out=PHASE/'Results/Step89';out.mkdir(parents=True,exist_ok=True);pack=out/'Step89_Cross_Cohort_Review_Package.zip';req(not pack.exists(),'Existing package; preserve first run')
        run=out/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir()
        for name,rr in [('Step89_All_Edges.csv',m),('Step89_Cohort_Summary.csv',s),('Step89_Pairwise_Concordance.csv',pw),('Step89_Confirmed_Edges.csv',c)]:write(run/name,rr)
        r89['output_hashes']={q.name:sha(q) for q in run.iterdir()};(run/'Step89_Report.json').write_text(json.dumps(r89,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
            for q in sorted(run.iterdir()):z.write(q,q.name)
        print('UPLOAD:',pack)
    print(json.dumps(r89,indent=2,allow_nan=False));print('NEXT: Step90 module input lock; keep holdout sealed and preserve Phase13 firewall')
if __name__=='__main__':main()
