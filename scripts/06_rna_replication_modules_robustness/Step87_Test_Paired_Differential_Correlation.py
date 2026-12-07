"""Step87: frozen GSE40419 global and secondary paired tests; no module or holdout access."""
from pathlib import Path, PureWindowsPath
import argparse, csv, io, json, zipfile, hashlib, datetime
import numpy as np

PHASE=Path(__file__).resolve().parent.parent
LOCK_SHA='fd0728def2171a38f8f0def7a1d2ad0aa8ecc647b5b0f041f78ed2e16a2e31ae'
REPORT_SHA='e3e36854276d4467538455d02195950c927c8cad82beb4fef82b32c507caed1f'
GLOBAL=2.0256474173366197
SECONDARY=4.8055403543250925

def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def digest(b):return hashlib.sha256(b).hexdigest()
def sha(p):return digest(p.read_bytes())
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def write(p,rr):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def audit(p,original):
    require(sha(p)==LOCK_SHA,'Step86 archive hash mismatch')
    with zipfile.ZipFile(p) as z:
        require(z.testzip() is None,'ZIP CRC failure');d={k:z.read(k) for k in z.namelist()}
        require(len(d)==len(z.namelist())==8,'Unexpected archive contents')
    require(digest(d['Step86_Report.json'])==REPORT_SHA,'Lock report hash mismatch')
    r=json.loads(d['Step86_Report.json']);require(set(d)==set(r['output_hashes'])|{'Step86_Report.json'},'Manifest mismatch')
    require(all(digest(d[k])==v for k,v in r['output_hashes'].items()),'Output hash mismatch')
    require(r['status']=='PASS_PRIMARY_INPUTS_LOCKED' and r['outcome_firewall_attested'] and r['primary_secondary_edge_analysis_authorized'],'Primary authorization missing')
    require(not any(r[k] for k in ('module_analysis_authorized','holdout_access_authorized','holdout_accessed','correlations_computed','differential_outcomes_computed')),'Unexpected freeze state')
    require((r['pairs'],r['genes'],r['primary_edges'],r['secondary_family'],r['secondary_eligible'])==(77,152,198,200,198),'Wrong frozen dimensions')
    require(r['global_cutoff']==GLOBAL==json.loads(d['Frozen_Cutoff.json'])['cutoff'] and r['secondary_cutoff']==SECONDARY,'Cutoff changed')
    require(sha(original)==r['discovery_edge_sha256'],'Original edge file changed')
    genes=rows(d['Frozen_Gene_Order.csv']);require([int(g['Index0']) for g in genes]==list(range(152)),'Bad gene order');genes=[g['Gene'] for g in genes]
    require(len(set(genes))==152,'Repeated gene')
    pairs=rows(d['Paired_Sample_Order.csv']);require([int(x['Pair_Index']) for x in pairs]==list(range(1,78)) and len({x['Patient_Label'] for x in pairs})==77 and len({x[k] for x in pairs for k in ('Normal_GSM','Tumor_GSM')})==154,'Bad patient ordering')
    family=rows(d['Frozen_Edge_Family.csv']);old=rows(original.read_bytes());require(len(family)==len(old)==200,'Wrong family size')
    reduced=rows(d['Reduced_Frozen_Edges.csv']);eligible=[]
    for i,(e,o) in enumerate(zip(family,old),1):
        require(int(e['Discovery_Rank'])==i and all(e[k]==o[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R')),'Original edge mismatch')
        delta=float(e['Discovery_Delta_R']);require(np.isfinite(delta) and 0<abs(delta)<=2 and int(e['Discovery_Sign'])==np.sign(delta),'Wrong frozen direction')
        use=e['Gene_A'] in genes and e['Gene_B'] in genes
        require(e['Primary_Eligible']==e['Secondary_Eligible']==str(int(use)),'Eligibility changed')
        if use:
            require(genes[int(e['Gene_A_Index0'])]==e['Gene_A'] and genes[int(e['Gene_B_Index0'])]==e['Gene_B'],'Index mismatch');eligible.append(e)
    require([int(e['Discovery_Rank']) for e in family if e not in eligible]==[21,26] and len(eligible)==198,'Unexpected excluded ranks')
    require(reduced==[{k:e[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R')} for e in eligible],'Reduced edge list mismatch')
    return r,d,genes,pairs,family,eligible

def corr_loo(x,a,b):
    # x: patients x genes. Algebra identical to Step85B4 and Step85B3.
    n=len(x);z=x-x.mean(axis=0);ss=np.sum(z*z,axis=0);v=ss[None,:]-n/(n-1)*z*z
    require(np.all(ss>0) and np.all(v>0),'Variance gate failed')
    prod=z[:,a]*z[:,b];cross=prod.sum(axis=0)
    r=cross/np.sqrt(ss[a]*ss[b]);loo=(cross[None,:]-n/(n-1)*prod)/np.sqrt(v[:,a]*v[:,b])
    require(np.all(np.isfinite(r)) and np.all(np.isfinite(loo)) and np.max(np.abs(r))<=1+1e-12 and np.max(np.abs(loo))<=1+1e-12,'Invalid Pearson correlations')
    return r,loo

def jackse(j):
    n=len(j);return np.sqrt((n-1)/n*np.sum((j-j.mean(axis=0))**2,axis=0))

def infer(x,y,a,b,s):
    rn,ln=corr_loo(x,a,b);rt,lt=corr_loo(y,a,b)
    delta=rt-rn;aligned=delta*s
    # Match the calibrated aggregate operation order, separate condition means.
    effect=float(np.mean(rt*s)-np.mean(rn*s));j=np.mean(lt*s,axis=1)-np.mean(ln*s,axis=1);se=float(jackse(j))
    require(np.isfinite(effect) and np.isfinite(se) and se>0,'Global statistic undefined; no automatic reduction')
    # Exact Fisher-scale estimator; no clipping or ad hoc regularization of perfect correlations.
    with np.errstate(divide='ignore',invalid='ignore'):
        f=np.arctanh(rt)-np.arctanh(rn);fj=np.arctanh(lt)-np.arctanh(ln);fs=jackse(fj);t=s*f/fs
    valid=np.isfinite(f)&np.isfinite(fs)&(fs>0)&np.isfinite(t)&np.all(np.isfinite(fj),axis=0)
    return effect,se,effect/se,rn,rt,aligned,f,fs,t,valid

def smoke():
    rng=np.random.default_rng(8701);x=rng.normal(size=(77,8));y=.4*x+rng.normal(size=x.shape);a=np.array([0,1,2,0]);b=np.array([1,2,3,7]);s=np.array([1,-1,1,-1]);o=infer(x,y,a,b,s)
    def direct(v):return np.corrcoef(v,rowvar=False)[a,b]
    rn,rt=direct(x),direct(y);jn=np.array([direct(np.delete(x,k,0)) for k in range(len(x))]);jt=np.array([direct(np.delete(y,k,0)) for k in range(len(y))]);j=(jt-jn)@s/len(s)
    require(np.allclose(o[3],rn) and np.allclose(o[4],rt) and np.isclose(o[0],np.mean(s*(rt-rn))) and np.isclose(o[1],jackse(j)),'Direct global test mismatch')
    fj=np.arctanh(jt)-np.arctanh(jn);require(np.allclose(o[8],s*(np.arctanh(rt)-np.arctanh(rn))/jackse(fj)) and o[9].all(),'Direct secondary test mismatch')
    swapped=infer(y,x,a,b,s);scaled=infer(2*x+4,.3*y-1,a,b,s);require(np.isclose(swapped[2],-o[2]) and np.isclose(scaled[2],o[2]) and np.allclose(swapped[8],-o[8]),'Sign/scale invariance failed')
    print('PASS: direct leave-one-pair global and Fisher statistics, sign and scale checks')

def load_matrix(p,r,genes,pairs):
    require(sha(p)==r['local_matrix_sha256'],'Matrix hash mismatch')
    with np.load(p,allow_pickle=False) as m:
        require(set(m.files)=={'genes','patient_labels','normal_gsm','tumor_gsm','normal','tumor'},'Matrix inventory mismatch')
        require(m['genes'].tolist()==genes,'Matrix gene order mismatch')
        for k,f in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]:require(m[k].tolist()==[q[f] for q in pairs],'Pair order mismatch: '+k)
        x,y=m['normal'],m['tumor']
        for v in (x,y):require(v.shape==(152,77) and v.dtype==np.float64 and np.isfinite(v).all() and (v>=0).all(),'Invalid expression matrix')
    return x.T,y.T

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive',type=Path);ap.add_argument('--edges',type=Path);args=ap.parse_args()
    prev=PHASE.parent/'phase 11';lock=args.archive or prev/'Results/Step86/Step86_Input_Lock_Review_Package.zip';original=args.edges or PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv'
    r,d,genes,pairs,family,eligible=audit(lock,original);print('PASS: 7 lock hashes, 200 original edges, 198 frozen directions, 77 pairs and cutoffs');smoke()
    if args.self_test:return
    require(args.archive is None and args.edges is None,'Custom paths permitted only for self-test')
    for k,v in d.items():require(sha(prev/'Results/Step86/Frozen_Inputs'/k)==digest(v),'Local lock file changed: '+k)
    p=prev.joinpath(*PureWindowsPath(r['local_matrix_path']).parts);x,y=load_matrix(p,r,genes,pairs);print('PASS: actual frozen expression matrix hash and ordering')
    a,b=np.array([(int(e['Gene_A_Index0']),int(e['Gene_B_Index0'])) for e in eligible]).T;s=np.array([int(e['Discovery_Sign']) for e in eligible]);effect,se,T,rn,rt,aligned,f,fs,t,valid=infer(x,y,a,b,s)
    result=[];j=0
    for e in family:
        q={k:e[k] for k in ('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R','Discovery_Sign')}
        q.update(N_Pairs=77,Normal_R='',Tumor_R='',Delta_R='',Aligned_Delta_R='',Fisher_Difference='',Fisher_Jackknife_SE='',Directional_T='',Secondary_Status='UNTESTABLE_MAPPING')
        if e['Primary_Eligible']=='1':
            q.update(Normal_R=float(rn[j]),Tumor_R=float(rt[j]),Delta_R=float(rt[j]-rn[j]),Aligned_Delta_R=float(aligned[j]),Secondary_Status='UNTESTABLE_FISHER_STATISTIC')
            if valid[j]:q.update(Fisher_Difference=float(f[j]),Fisher_Jackknife_SE=float(fs[j]),Directional_T=float(t[j]),Secondary_Status='CONFIRMED' if t[j]>=SECONDARY else 'NOT_CONFIRMED')
            j+=1
        result.append(q)
    report=dict(status='COMPLETE_FROZEN_EDGE_INFERENCE_REVIEW_REQUIRED',cohort='GSE40419',pairs=77,genes=152,primary_edges=198,secondary_family=200,global_aligned_mean=effect,global_paired_jackknife_SE=se,global_T=T,global_cutoff=GLOBAL,global_decision='REJECT_H0' if T>=GLOBAL else 'DO_NOT_REJECT_H0',secondary_cutoff=SECONDARY,secondary_confirmed=sum(q['Secondary_Status']=='CONFIRMED' for q in result),secondary_not_confirmed=sum(q['Secondary_Status']=='NOT_CONFIRMED' for q in result),secondary_untestable_mapping=2,secondary_untestable_statistic=int((~valid).sum()),positive_aligned_edges=int((aligned>0).sum()),zero_aligned_edges=int((aligned==0).sum()),negative_aligned_edges=int((aligned<0).sum()),p_values_computed=False,module_analysis_performed=False,holdout_accessed=False,phase13_tuning_with_primary_results_authorized=False,input_lock_archive_sha256=sha(lock),input_lock_report_sha256=REPORT_SHA,local_matrix_sha256=sha(p),script_sha256=sha(Path(__file__)))
    out=PHASE/'Results/Step87';out.mkdir(parents=True,exist_ok=True);require(not (out/'Step87_Edge_Inference_Review_Package.zip').exists(),'Existing Step87 package: preserve first result; no automatic rerun')
    run=out/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));run.mkdir(exist_ok=False)
    write(run/'Step87_Frozen_Edge_Results.csv',result);report['output_hashes']={'Step87_Frozen_Edge_Results.csv':sha(run/'Step87_Frozen_Edge_Results.csv')};(run/'Step87_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    pack=out/'Step87_Edge_Inference_Review_Package.zip'
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for fpath in sorted(run.iterdir()):z.write(fpath,fpath.name)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: Step88 error control and uncertainty review; no module or holdout access; no Phase13 tuning from these outcomes')

if __name__=='__main__':main()
