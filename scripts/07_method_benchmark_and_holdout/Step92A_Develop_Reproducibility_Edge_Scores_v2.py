"""Step 92A: old-cohort-only prototype. No new cohort access. Scores are not p-values."""
import argparse, csv, datetime, hashlib, io, json, zipfile, time
from pathlib import Path
import numpy as np

PHASE = Path(__file__).resolve().parent.parent
ARCHIVE_SHA = '72d8a045fb4ba52437d6ce580dacbb6ee0999e1f6f8332145e3ee50df63b1522'
COHORTS = {'GSE19804': 60, 'GSE32863': 57}
PREFIX = 'Results/Step32C/Step32C_'
METADATA_SHA = 'afcfd641bd8742422b21e0e2c0fb56a9c6a9cf8cb736fd701cf41130d686847d'
METADATA_MEMBER_SHA = 'fb5befba91875c2137656de23d1ee38227d48d652664d353c02f4613bbb20c1d'
LAMBDA = 1.0  # prototype default only; not a confidence bound

def require(ok, msg):
    if not ok: raise ValueError(msg)

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def digest(b): return hashlib.sha256(b).hexdigest()
def rows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'),newline='')))
def matrix(b):
    it=csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''))
    h=next(it); require(h[0]=='Gene_Symbol' and len(set(h[1:]))==len(h)-1 and all(h[1:]),'Invalid sample headers')
    gg=[]; xx=[]
    for r in it:
        require(len(r)==len(h) and r[0], 'Malformed matrix row')
        gg.append(r[0]); xx.append([float(x) for x in r[1:]])
    a=np.asarray(xx,dtype=np.float64)
    require(len(gg)==len(set(gg)) and np.isfinite(a).all(),'Invalid genes or values')
    return gg,h[1:],a

def old_pair_metadata(path):
    require(sha(path)==METADATA_SHA,'Step84 metadata archive SHA-256 mismatch')
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if n.replace('\\','/').endswith('/Step84B_GSE32863_Patient_Label_Inventory.csv')]
        require(len(names)==1,'Old patient inventory missing or ambiguous')
        b=z.read(names[0]); require(digest(b)==METADATA_MEMBER_SHA,'Old patient inventory hash mismatch')
    rs=rows(b); by={}; gsm=set()
    for r in rs:
        patient=r['Patient_Label']; cond=r['Condition']; g=r['GSM']
        require(patient and cond in ('N','T') and g and g not in gsm,'Invalid GEO sample metadata')
        gsm.add(g); require(cond not in by.setdefault(patient,{}),'Duplicate patient-condition in metadata')
        by[patient][cond]=r
    complete={p:v for p,v in by.items() if set(v)=={'N','T'}}
    unmatched={p:sorted(v) for p,v in by.items() if p not in complete}
    require(len(rs)==116 and len(complete)==57 and unmatched=={'3023':['T'],'3035':['N']},'Unexpected complete/unmatched patient inventory')
    return complete,unmatched

def verify_old_pairs(pm, complete):
    require({r['Patient_ID'] for r in pm}==set(complete),'GSE32863 patient IDs differ from 57 complete GEO pairs')
    for r in pm:
        p=r['Patient_ID']
        for field,c in [('Normal','N'),('Tumor','T')]:
            v=complete[p][c]; char=json.loads(v['Characteristics_JSON'])
            aliases={v['GSM'],v['Title'],char.get('sample id',''),p+'_'+c}
            aliases.discard('')
            require(r[field] in aliases, f'GSE32863 sample identity mismatch: patient {p}, {field}, archived value {r[field]!r}; expected one of {sorted(aliases)}')

def load_dev(path, complete):
    require(sha(path)==ARCHIVE_SHA,'Original Phase4 archive SHA-256 mismatch')
    used={}; data={}
    with zipfile.ZipFile(path) as z:
        require(len(z.namelist())==len(set(z.namelist())),'Duplicate archive paths')
        def read(n):
            b=z.read(PREFIX+n); used[PREFIX+n]=digest(b); return b
        selected=[r['Gene_Symbol'] for r in rows(read('Selected_1000_Genes.csv'))]
        require(len(selected)==len(set(selected))==1000 and all(selected),'Selected gene universe invalid')
        # Deterministic canonical order independent of expression outcomes.
        genes=sorted(selected)
        seen=set()
        for cohort,n in COHORTS.items():
            pm=rows(read(cohort+'_Patient_Map.csv'))
            ids=[r['Patient_ID'] for r in pm]
            samples=[r[k] for r in pm for k in ('Normal','Tumor')]
            require(len(ids)==len(set(ids))==n and all(ids) and len(set(samples))==2*n and all(samples),f'Patient map invalid: {cohort}; expected {n} pairs, rows={len(ids)}, unique patients={len(set(ids))}, unique samples={len(set(samples))}, blank patients={sum(not x for x in ids)}, blank samples={sum(not x for x in samples)}')
            if cohort=='GSE32863': verify_old_pairs(pm,complete)
            require(not (seen & set(samples)), 'Exact sample overlap between development cohorts'); seen.update(samples)
            mats=[]
            for cond in ('Normal','Tumor'):
                g,s,x=matrix(read(cohort+'_'+cond+'_1000.csv'))
                require(x.shape==(1000,n) and set(g)==set(genes) and set(s)==set(ids),'Source identity mismatch: '+cohort+' '+cond)
                gi={v:i for i,v in enumerate(g)}; si={v:i for i,v in enumerate(s)}
                x=x[np.ix_([gi[v] for v in genes],[si[v] for v in ids])]
                require(np.all(np.ptp(x,axis=1)>0),'Full-sample constant gene: '+cohort+' '+cond)
                mats.append(x)
            data[cohort]=(mats[0],mats[1])
    return genes,data,used

def corr_from_cross(c):
    v=np.diag(c); good=np.isfinite(v)&(v>0)
    sd=np.sqrt(np.where(good,v,1.0)); den=sd[:,None]*sd[None,:]
    r=np.clip(c/den,-1.,1.)
    valid=good[:,None]&good[None,:]
    return np.where(valid,r,np.nan)

def paired_delta_jackknife(normal,tumor):
    """All upper-triangle raw Pearson differences and paired delete-one SEs.
    A nonpositive variance in any deletion marks that edge's SE undefined.
    """
    require(normal.shape==tumor.shape and normal.ndim==2 and normal.shape[1]>=4,'Paired shape mismatch')
    require(np.isfinite(normal).all() and np.isfinite(tumor).all(),'Nonfinite input')
    g,n=normal.shape; idx=np.triu_indices(g,1)
    a=normal-normal.mean(axis=1,keepdims=True); b=tumor-tumor.mean(axis=1,keepdims=True)
    aa=a@a.T; bb=b@b.T
    delta=(corr_from_cross(bb)-corr_from_cross(aa))[idx]
    require(np.isfinite(delta).all(),'Undefined full-sample correlation')
    avg=np.zeros_like(delta); m2=np.zeros_like(delta); valid=np.ones(delta.shape,dtype=bool)
    # Centered sum-of-products downdate; for near-zero variances, check exact
    # remaining centered data to avoid floating-point cancellation.
    def drop_cross(x,c,k):
        out=c-(n/(n-1))*np.outer(x[:,k],x[:,k])
        dg=np.diag(out); base=np.diag(c)
        if np.any(dg<=np.maximum(base,1e-300)*1e-12):
            xx=np.delete(x,k,axis=1); constant=np.ptp(xx,axis=1)==0
            xx=xx-xx.mean(axis=1,keepdims=True); xx[constant]=0.
            out=xx@xx.T
        return out
    for k in range(n):
        v=(corr_from_cross(drop_cross(b,bb,k))-corr_from_cross(drop_cross(a,aa,k)))[idx]
        finite=np.isfinite(v); valid &= finite
        v=np.where(finite,v,0.)
        d=v-avg; avg+=d/(k+1); m2+=d*(v-avg)
    se=np.sqrt(np.maximum(m2,0.)*(n-1)/n); se[~valid]=np.nan
    return delta,se

def score(d1,d2,s1,s2,lam=LAMBDA):
    require(lam>=0 and np.isfinite(lam),'Invalid shrinkage')
    d1,d2,s1,s2=map(np.asarray,(d1,d2,s1,s2))
    require(d1.shape==d2.shape==s1.shape==s2.shape,'Score shape mismatch')
    require(np.isfinite(d1).all() and np.isfinite(d2).all() and np.all(s1[np.isfinite(s1)]>=0) and np.all(s2[np.isfinite(s2)]>=0),'Invalid scores')
    same=(np.sign(d1)==np.sign(d2))&(d1!=0)&(d2!=0)
    valid=np.isfinite(s1)&np.isfinite(s2)
    sign=np.where(same,np.sign(d1),0).astype(np.int8)
    weakest=np.where(same,np.minimum(np.abs(d1),np.abs(d2)),0.)
    robust=np.where(same&valid,np.maximum(0.,np.minimum(np.abs(d1)-lam*s1,np.abs(d2)-lam*s2)),0.)
    return sign,valid,weakest,robust

def selftest():
    rng=np.random.default_rng(9202026); a=rng.normal(size=(8,13)); b=.4*a+rng.normal(size=a.shape)
    d,s=paired_delta_jackknife(a,b); ix=np.triu_indices(8,1)
    def direct(a,b): return (np.corrcoef(b)-np.corrcoef(a))[ix]
    loo=np.stack([direct(np.delete(a,k,axis=1),np.delete(b,k,axis=1)) for k in range(a.shape[1])])
    expected=np.sqrt(12/13*np.sum((loo-loo.mean(0))**2,axis=0))
    require(np.allclose(d,direct(a,b),atol=1e-12) and np.allclose(s,expected,atol=1e-12),'Direct jackknife mismatch')
    dd,ss=paired_delta_jackknife(b,a); require(np.allclose(dd,-d) and np.allclose(ss,s),'Sign test failed')
    dd,ss=paired_delta_jackknife(a*3+5,b*2-4); require(np.allclose(dd,d) and np.allclose(ss,s),'Scale test failed')
    aa=a.copy(); aa[0]=0.; aa[0,0]=1.; _,ss=paired_delta_jackknife(aa,b); require(np.isnan(ss[ix[0]==0]).all(),'Undefined deletion test failed')
    x=np.array([.5,-.5,.4,.1,.4]); y=np.array([.4,-.7,-.4,.2,.3]); u=np.array([.1,.1,.1,.2,np.nan]); v=np.array([.2,.1,.1,.1,.1]); sign,valid,w,r=score(x,y,u,v)
    require(np.array_equal(sign,[1,-1,0,1,1]) and np.allclose(w,[.4,.5,0,.1,.3]) and np.allclose(r,[.2,.4,0,0,0]) and not valid[-1],'Score rule test failed')
    require(np.allclose(score(y,x,v,u)[3],r) and np.allclose(score(x,y,u,v,0)[3][valid],w[valid]),'Cohort symmetry or ablation failed')
    g,h,m=matrix(b'Gene_Symbol,P2,P1\nB,1,2\nA,3,4\n'); require(g==['B','A'] and h==['P2','P1'] and m.shape==(2,2),'CSV test failed')
    print('PASS: direct paired jackknife, scale/sign invariance, zero-variance deletion, cohort symmetry, ablation and CSV tests',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--attest-development-only',action='store_true');args=ap.parse_args();selftest()
    if args.self_test: return
    require(args.attest_development_only,'Confirm use of old cohorts/simulations only; no GSE40419 or GSE140343 tuning')
    start=time.perf_counter(); archive=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip'
    metadata=PHASE.parent/'phase 11/Results/Step84_Final_Review_Package.zip'
    complete,unmatched=old_pair_metadata(metadata)
    print('PASS: archived GEO metadata: 116 sample records, 57 complete pairs, 2 unmatched samples',flush=True)
    genes,data,used=load_dev(archive,complete); print('PASS: original archive hash, 1000 genes and paired identity in both old cohorts',flush=True)
    arrays=[]; summary={}
    for cohort,(a,b) in data.items():
        d,s=paired_delta_jackknife(a,b); arrays.extend((d,s)); summary[cohort]={'pairs':a.shape[1],'edges':len(d),'valid_jackknife_edges':int(np.isfinite(s).sum())};print('SCORES',cohort,summary[cohort],flush=True)
    d1,s1,d2,s2=arrays; sign,valid,weakest,robust=score(d1,d2,s1,s2); e=len(d1)
    require(e==499500 and np.all(robust<=weakest+1e-12),'Unexpected score output')
    out=PHASE/'Results/Step92'/('Step92A_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    local=out/'Development_Edge_Scores_LOCAL_ONLY.npz'
    i,j=np.triu_indices(len(genes),1)
    np.savez_compressed(local,genes=np.array(genes),i=i,j=j,delta1=d1,se1=s1,delta2=d2,se2=s2,sign=sign,se_valid=valid,weakest=weakest,robust=robust)
    design='''# Step 92A — Reproducibility-aware edge-weight prototype\n\nDevelopment sources: raw paired Step32C matrices from the original Phase4 archive only. GSE19804 has 60 complete pairs; GSE32863 has 57 complete pairs (116 sample records, two unmatched patients 3023 and 3035). Patient counts were corrected by matching archived GEO metadata and Step32C patient identities before scoring. The 1,000-gene universe was previously selected using old data, including an availability/nonconstant gate across both cohorts; it is not an unbiased genome-wide universe.\n\nFor each edge and cohort, delta is tumor Pearson r minus adjacent-normal Pearson r. SE is the delete-one-patient-pair jackknife standard error of raw delta. For concordant nonzero directions, the prototype weight is max(0, min(|delta1|-lambda*SE1, |delta2|-lambda*SE2)); discordant or undefined-SE edges receive zero weight and retain their status. Direction is stored separately. Lambda=1 is a development default, not a significance threshold or confidence bound.\n\nThe unpenalized weakest-cohort score is a required ablation; additional equal-information comparisons will include absolute mean signed effect and established differential network methods, with graph density and clustering matched where possible. Community detection, simulation benchmarks and parameter locking follow in Steps 92B–94. Compare sign-specific weighted networks using a common clustering engine; do not claim new clustering optimization solely from edge reweighting. If positive-weight edges are fewer than the target density, report the shortfall rather than insert zero-weight edges.\n\nNo primary-cohort outcomes were used as numerical inputs; GSE40419 outcomes were already seen in Phase12, so this is not a blinded development exercise. GSE140343 remains the distinct untouched evaluation cohort. No new expression data, no holdout access, no inferential decisions, no performance or novelty claim.\n'''
    (out/'Step92A_Prototype_Design.md').write_text(design,encoding='utf-8')
    report={'status':'COMPLETE_DEVELOPMENT_EDGE_PROTOTYPE_REVIEW_REQUIRED','genes':len(genes),'candidate_edges':e,'cohorts':summary,'lambda_prototype':LAMBDA,'same_nonzero_direction_edges':int((sign!=0).sum()),'valid_jackknife_both_edges':int(valid.sum()),'unpenalized_positive_weight_edges':int((weakest>0).sum()),'prototype_positive_weight_edges':int((robust>0).sum()),'prototype_positive_direction_edges':int(((robust>0)&(sign==1)).sum()),'prototype_negative_direction_edges':int(((robust>0)&(sign==-1)).sum()),'source_archive_sha256':ARCHIVE_SHA,'old_pair_metadata_archive_sha256':METADATA_SHA,'old_pair_metadata_member_sha256':METADATA_MEMBER_SHA,'GSE32863_unmatched_patients':unmatched,'source_member_hashes':used,'local_scores_sha256':sha(local),'local_scores_path':str(local.relative_to(PHASE)),'script_sha256':sha(Path(__file__)),'numpy_version':np.__version__,'runtime_seconds':time.perf_counter()-start,'primary_cohort_used_for_tuning':False,'holdout_accessed':False,'algorithm_frozen':False,'communities_computed':False,'performance_claim_authorized':False,'output_hashes':{'Step92A_Prototype_Design.md':sha(out/'Step92A_Prototype_Design.md')}}
    (out/'Step92A_Report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    pack=out.parent/'Step92A_Development_Review_Package.zip';require(not pack.exists(),'Review package exists; preserve previous run')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for n in ('Step92A_Prototype_Design.md','Step92A_Report.json'):z.write(out/n,n)
    print(json.dumps(report,indent=2)); print('UPLOAD:',pack);print('NEXT: development-only community construction and benchmark design; no holdout access')

if __name__=='__main__':main()
