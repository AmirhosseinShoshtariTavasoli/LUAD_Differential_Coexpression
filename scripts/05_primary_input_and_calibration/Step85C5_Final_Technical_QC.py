"""Final GSE40419 technical QC only. No correlations, no outcome tests, no holdout I/O."""
from pathlib import Path
from collections import defaultdict
import argparse, csv, gzip, hashlib, io, json, zipfile, datetime, tempfile
import numpy as np
from scipy.stats import beta
import Step85C4_Freeze_Mapping_And_Recalibrate as previous

PHASE=Path(__file__).resolve().parent.parent
ARCHIVE='1e36a80bcb71fc94e199c117bfd06ef6afb30f26a0ac3658e294285da3fbac4a'
REPORT='65007649b5301fea5e60425602e47a1985fbaecb0b64a1f63afe388fb88a3a39'
FIELDS=('gene','accession','chrom','start','end','strand')
CUTOFF=2.0256474173366197
check=previous.check
sha=previous.sha
rows=previous.rows

def digest(b):return hashlib.sha256(b).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
def write(p,rr):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)

def audit(package,mapping,inventory,edges):
    r,d=previous.unpack(package,'Step85C4',ARCHIVE)
    check(digest(d['Step85C4_Report.json'])==REPORT,'Report hash mismatch')
    check(r['status']=='PASS_REDUCED_GRAPH_CALIBRATION_REVIEW_REQUIRED' and not any(r[k] for k in ('expression_accessed','holdout_accessed','differential_outcome_access_authorized','technical_QC_complete')),'Unexpected prior access or status')
    good,bad,eligible,excluded=previous.audit(mapping,inventory,edges)
    for key,expected in [('Frozen_Supported_Features.csv',good),('Excluded_Unsupported_Features.csv',bad),('Reduced_Frozen_Edges.csv',eligible),('Excluded_Frozen_Edges.csv',excluded)]:
        check(rows(d[key])==expected,'Frozen mapping/graph mismatch: '+key)
    des=json.loads(d['Frozen_Simulation_Design.json']); c=json.loads(d['Frozen_Cutoff.json']); fit=rows(d['Fit.csv'])
    check(c['design_sha256']==digest(d['Frozen_Simulation_Design.json']) and c['fit_sha256']==digest(d['Fit.csv']),'Cutoff lineage mismatch')
    check(des['reduced_graph_sha256']==digest(d['Reduced_Frozen_Edges.csv']) and des['feature_map_sha256']==digest(d['Frozen_Supported_Features.csv']) and des['amendment_sha256']==digest(d['Technical_Coverage_Amendment.md']),'Design lineage mismatch')
    check(des['n']==77 and des['edges']==198 and des['genes']==152 and des['alpha']==.05,'Design dimensions mismatch')
    check([x['Scenario'] for x in fit]==des['fit_scenarios'] and all(int(x['Replicates'])==des['fit_reps'] for x in fit),'Fit design mismatch')
    check(c['cutoff']==r['cutoff']==CUTOFF==max(c['native_cutoff'],max(float(x['Fit_Quantile']) for x in fit)),'Cutoff changed')
    max_upper=0.
    for name,isnull in [('Independent_Null.csv',True),('Power.csv',False)]:
        rr=rows(d[name]);expected=des['validation_scenarios' if isnull else 'power_scenarios'];check([x['Scenario'] for x in rr]==expected,'Scenario mismatch')
        tail=.05/(2*len(rr))
        for x in rr:
            k,n=int(x['Rejections']),int(x['Replicates']);check(n==des['validation_reps' if isnull else 'power_reps'] and 0<=k<=n,'Replicate mismatch')
            lo=0. if k==0 else float(beta.ppf(tail,k,n-k+1));hi=1. if k==n else float(beta.ppf(1-tail,k+1,n-k))
            check(np.allclose([lo,hi,k/n],[float(x['MC_Lower']),float(x['MC_Upper']),float(x['Rate'])],rtol=1e-10,atol=1e-12),'Monte Carlo calculation mismatch')
            if isnull:
                check(float(x['True_A'])<=0 and hi<=.05 and x['Gate']=='PASS','Null gate failed');max_upper=max(max_upper,hi)
            elif x['Scenario'] in des['power_targets']:
                check(lo>=des['power_targets'][x['Scenario']] and x['Gate']=='PASS','Power gate failed')
            if not isnull:check(k/n==r['power'][x['Scenario']],'Power report mismatch')
    check(abs(max_upper-r['max_null_upper'])<1e-12 and r['null_pass']==r['null_total']==14,'Null report mismatch')
    return r,d,good,eligible

def extract(source,features,samples,pairs,expected_rows):
    aliases={}
    for s in samples:
        for key in ('GSM','Title'):
            v=s[key];check(v not in aliases or aliases[v]==s['GSM'],'Ambiguous alias');aliases[v]=s['GSM']
    expected={s['GSM'] for s in samples};check(len(expected)==len(samples),'Duplicate GSM')
    lookup={s['GSM']:s for s in samples}
    check(len({p['Patient_Label'] for p in pairs})==len(pairs),'Duplicate patient')
    ordered=[p[k] for k in ('Normal_GSM','Tumor_GSM') for p in pairs]
    check(len(set(ordered))==len(ordered) and set(ordered)<=expected,'Invalid pair inventory')
    for p in pairs:
        for k,cond in [('Normal_GSM','N'),('Tumor_GSM','T')]:
            s=lookup[p[k]];check(s['Condition']==cond and s['Patient_Label']==p['Patient_Label'],'Pair identity mismatch')
    target={int(x['Row']):x for x in features};check(len(target)==len(features),'Duplicate feature row')
    by=defaultdict(list);seen=set();count=0
    with gzip.open(source,'rt',encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,delimiter='\t');header=[v.strip().strip('"') for v in next(reader)]
        check(len(header)==len(set(header)) and len(header)==len(expected)+len(FIELDS),'Header length/uniqueness mismatch')
        cols={aliases[h]:i for i,h in enumerate(header) if h in aliases}
        check(set(cols)==expected and sum(h in aliases for h in header)==len(expected),'Sample column mapping mismatch')
        check(set(h for h in header if h not in aliases)==set(FIELDS),'Annotation header mismatch')
        idx=[cols[x] for x in ordered];ann={k:header.index(k) for k in FIELDS}
        for count,row in enumerate(reader,1):
            check(len(row)==len(header),'Row width mismatch')
            if count not in target:continue
            hit=target[count];check(all(row[j].strip()==hit[k] for k,j in ann.items()),'Feature identity changed at row '+str(count))
            values=np.array([float(row[j]) for j in idx],dtype=np.float64)
            check(np.all(np.isfinite(values)) and np.all(values>=0),'Invalid RPKM at supported feature row '+str(count))
            by[hit['Frozen_Gene']].append(np.log2(1+values));seen.add(count)
    check(count==expected_rows and seen==set(target),'Source row coverage mismatch')
    genes=sorted(by);matrix=np.stack([np.median(np.stack(by[g]),axis=0) for g in genes])
    check(np.all(np.isfinite(matrix)),'Nonfinite aggregated expression')
    return genes,matrix,{g:len(by[g]) for g in genes}

def variance_gate(matrix,n):
    check(matrix.ndim==2 and matrix.shape[1]==2*n and n>=3,'Invalid paired matrix')
    # Separate conditions solely to verify the locked nonzero variance requirement.
    # No correlations or differential summaries; report only technical pass/fail.
    ok=np.ones(matrix.shape[0],dtype=bool)
    for part in (matrix[:,:n],matrix[:,n:]):
        v=np.var(part,axis=1);ok &= np.isfinite(v)&(v>0)&(np.ptp(part,axis=1)>0)
        for i in range(n):
            sub=np.delete(part,i,axis=1);v=np.var(sub,axis=1);ok &= np.isfinite(v)&(v>0)&(np.ptp(sub,axis=1)>0)
    return ok

def smoke():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.gz';s=[];pairs=[]
        for i in range(4):
            pairs.append({'Patient_Label':str(i),'Normal_GSM':f'GSM{i+10}','Tumor_GSM':f'GSM{i+20}'})
            for k,cond in [('Normal_GSM','N'),('Tumor_GSM','T')]:
                s.append(dict(GSM=pairs[-1][k],Title=cond+str(i),Patient_Label=str(i),Condition=cond))
        ann=dict(gene='old',accession='NM_test',chrom='1',start='1',end='5',strand='+')
        with gzip.open(p,'wt',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(list(FIELDS)+[x['Title'] for x in s]);w.writerow(list(ann.values())+[0,1,2,3,4,5,6,7]);w.writerow(list(ann.values())+[2,3,4,5,6,7,8,9])
        g,m,c=extract(p,[dict(ann,Row='1',Frozen_Gene='A'),dict(ann,Row='2',Frozen_Gene='A')],s,pairs,2)
        a=np.array([0,2,4,6,1,3,5,7]);check(g==['A'] and c=={'A':2} and np.allclose(m[0],(np.log2(1+a)+np.log2(3+a))/2),'Aggregation smoke failure')
        check(variance_gate(m,4).all(),'Variance smoke failure');check(not variance_gate(np.array([[0,0,0,1,1,2,3,4.]]),4).any(),'Leave-one variance failure undetected')
    print('PASS: synthetic sample identity, median log aggregation and leave-one-pair QC tests')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive-dir',type=Path);ap.add_argument('--edges',type=Path);a=ap.parse_args()
    root=a.archive_dir or PHASE/'Results';ep=a.edges or PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv'
    def package(sub,name):return root/name if a.archive_dir else root/sub/name
    rp=package('Step85C4','Step85C4_Reduced_Graph_Review_Package.zip')
    r,d,features,edges=audit(rp,package('Step85C3','Step85C3_Mapping_Review_Package.zip'),package('Step85C2','Step85C2_Feature_Review_Package.zip'),ep)
    print('PASS: 10 reduced-graph hashes, mapping lineage, graph identity, cutoff and independent Monte Carlo gates');smoke()
    if a.self_test:return
    check(a.archive_dir is None,'Custom archive directory permitted only for offline self-test')
    links=previous.cal.old.verify();check(all(r[k]==v for k,v in links.items()),'Local source lineage mismatch')
    fp=root/'Step85B5/Step85B5_Report.json';fr=read(fp);check(sha(fp)==r['freeze_report_sha256']==previous.FREEZE_SHA and sha(fp.parent/'Step85B5_Frozen_Statistical_Amendment.md')==fr['amendment_sha256'] and not fr['differential_outcome_access_authorized'],'Method freeze mismatch')
    role=read(root/'Step84D/Step84D_Report.json');meta=root/'Step84_Final_Review_Package.zip';check(sha(meta)==role['source_archive_sha256'],'Metadata archive mismatch')
    with zipfile.ZipFile(meta) as z:
        names=[n for n in z.namelist() if n.endswith('Step84C_Sample_Map.csv')];check(len(names)==1,'Sample map unavailable');samples=rows(z.read(names[0]))
    pp=root/'Step84D/Step84D_GSE40419_Frozen_Pairs.csv';pairs=rows(pp.read_bytes());check(len(pairs)==77 and len(samples)==164,'Cohort size changed')
    source=PHASE/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz';check(sha(source)==r['sealed_compressed_sha256'],'Source changed')
    genes,matrix,counts=extract(source,features,samples,pairs,36742)
    check(len(genes)==152 and sum(counts.values())==250 and set(genes)=={e[k] for e in edges for k in ('Gene_A','Gene_B')} and matrix.shape==(152,154),'Final coverage mismatch')
    ok=variance_gate(matrix,77);failed=[g for g,v in zip(genes,ok) if not v]
    out=root/'Step85C5'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    write(out/'Gene_Technical_QC.csv',[dict(Gene=g,Supported_Features=counts[g],Variance_Gate='PASS' if v else 'FAIL') for g,v in zip(genes,ok)])
    write(out/'Paired_Sample_Order.csv',[dict(Pair_Index=i+1,Patient_Label=p['Patient_Label'],Normal_GSM=p['Normal_GSM'],Tumor_GSM=p['Tumor_GSM']) for i,p in enumerate(pairs)])
    for name in ('Reduced_Frozen_Edges.csv','Technical_Coverage_Amendment.md','Frozen_Cutoff.json'):(out/name).write_bytes(d[name])
    # Local-only data. Never include it in the uploaded review package.
    matrix_path=out/'GSE40419_Gene_Expression_LOCAL_ONLY.npz'
    if not failed:
        np.savez_compressed(matrix_path,genes=np.array(genes),patient_labels=np.array([p['Patient_Label'] for p in pairs]),normal_gsm=np.array([p['Normal_GSM'] for p in pairs]),tumor_gsm=np.array([p['Tumor_GSM'] for p in pairs]),normal=matrix[:,:77],tumor=matrix[:,77:])
        with np.load(matrix_path,allow_pickle=False) as m:check(np.array_equal(m['normal'],matrix[:,:77]) and np.array_equal(m['tumor'],matrix[:,77:]),'Matrix roundtrip mismatch')
    hashes={p.name:sha(p) for p in out.iterdir() if p!=matrix_path}
    report=dict(status='PASS_FINAL_TECHNICAL_QC_REVIEW_REQUIRED' if not failed else 'REVIEW_VARIANCE_GATE_FAILED',technical_QC_complete=not failed,genes=152,edges=198,secondary_family=200,pairs=77,unmatched_tumors_excluded=10,supported_features=250,matrix_shape=list(matrix.shape),variance_pass_genes=int(ok.sum()),variance_failed_genes=failed,leave_one_pair_checks_per_gene=154,global_cutoff=CUTOFF,aggregation='median(log2(RPKM+1))',reduced_archive_sha256=ARCHIVE,reduced_report_sha256=REPORT,freeze_report_sha256=sha(fp),pair_file_sha256=sha(pp),source_sha256=sha(source),script_sha256=sha(Path(__file__)),local_matrix_sha256=sha(matrix_path) if not failed else None,local_matrix_exported=not failed,expression_values_in_review_archive=False,correlations_computed=False,differential_outcomes_computed=False,differential_outcome_access_authorized=False,holdout_accessed=False,output_hashes=hashes)
    dump(out/'Step85C5_Report.json',report)
    pack=out.parent/'Step85C5_Technical_QC_Review_Package.zip'
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for name in sorted(list(hashes)+['Step85C5_Report.json']):z.write(out/name,name)
    print(json.dumps(report,indent=2));print('Output:',out);print('UPLOAD:',pack);print('NEXT: Step86 harmonization and final input lock; no differential outcomes')
if __name__=='__main__':main()
