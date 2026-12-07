"""Step90D: complementary DESCRIPTIVE differential connectivity, no new hypothesis tests.
Keep Step90C2_Test_Module_Preservation.py beside this script (exact frozen version).
Run with --accept-descriptive-design; --audit-only --archive-dir PATH verifies packages without local expression.
"""
from pathlib import Path, PureWindowsPath
from collections import Counter, defaultdict
import argparse, csv, datetime, io, json, platform, zipfile
import numpy as np
import Step90C2_Test_Module_Preservation as prev

PHASE = Path(__file__).resolve().parent.parent
PRES_ARCHIVE = '22232b6d8fe678b3c277c8b35e344011f47cb783c6aee2809344b0cdaf1c40a3'
PRES_REPORT = '26e77a4f3e607b40d710e8cb11d8a93c9293bbb763b22af2668c5ce1758d70f5'
PRES_SCRIPT = '99fe31e3d1f9fae1acf13a0df95effc5471ef708349944cce7928579e755a6bf'
QC_NAME = 'Step90C1B_Amended_Module_QC_Review_Package.zip'
PRES_NAME = 'Step90C2_Preservation_Review_Package.zip'
B, SEED, BATCH, MIN_VALID = 20000, 9012026, 16, .95
KEY = prev.KEY
check, sha, rows = prev.check, prev.sha, prev.rows

def same(a,b):
    return bool(np.isclose(float(a),float(b),rtol=0,atol=1e-12))

def audit(root):
    q, d, genes, pairs, modules, cov = prev.audit(root/QC_NAME)
    check(sha(Path(prev.__file__))==PRES_SCRIPT,'Frozen preservation script changed')
    path=root/PRES_NAME; check(sha(path)==PRES_ARCHIVE,'Preservation archive hash mismatch')
    with zipfile.ZipFile(path) as z:
        names=z.namelist(); check(len(names)==len(set(names))==5,'Preservation archive inventory mismatch')
        data={n:z.read(n) for n in names}
    check(sha(data['Step90C2_Report.json'])==PRES_REPORT,'Preservation report hash mismatch')
    r=json.loads(data['Step90C2_Report.json']); lock=json.loads(data['Step90C2_Analysis_Lock.json'])
    check(len(r['output_hashes'])==4 and set(r['output_hashes'])==set(data)-{'Step90C2_Report.json'} and all(sha(data[n])==h for n,h in r['output_hashes'].items()),'Preservation manifest mismatch')
    check(r['status']=='COMPLETE_COMPETITIVE_PRESERVATION_REVIEW_REQUIRED' and r['qc_archive_sha256']==prev.ARCHIVE and r['local_matrix_sha256']==prev.MATRIX and r['reference_archive_sha256']==prev.REF and r['script_sha256']==PRES_SCRIPT,'Preservation lineage mismatch')
    check(r['genes']==994 and r['pairs']==77 and r['modules']==34 and r['hypotheses']==68 and r['permutations_per_module']==20000 and r['seed']==9002026 and r['testable']==68,'Preservation configuration mismatch')
    check(not any(r[k] for k in ('holdout_accessed','differential_module_analysis_performed','phase13_tuning_authorized')),'Prior access flags invalid')
    for k, expected in [('qc_archive_sha256',prev.ARCHIVE),('qc_report_sha256',prev.REPORT),('reference_archive_sha256',prev.REF),('local_matrix_sha256',prev.MATRIX),('design_sha256',sha(d['Module_Design.md'])),('script_sha256',PRES_SCRIPT),('seed',9002026),('permutations_per_module',20000),('alpha',.05),('holm_family',68)]:
        check(lock[k]==expected,'Preservation lock mismatch: '+k)
    ordered=sorted(modules); check(lock['ordered_modules']==[list(k) for k in ordered] and lock['module_analysis_authorized'] and not lock['holdout_access_authorized'] and not lock['phase13_tuning_authorized'],'Prior authorization or module order mismatch')
    check(data['Module_Design.md']==d['Module_Design.md'],'Module design changed')
    tests=rows(data['Step90C2_All_Tests.csv']); summaries=rows(data['Step90C2_Module_Summary.csv'])
    check(len(tests)==68 and len(summaries)==34,'Unexpected preservation table size')
    lookup={}; raw=[]
    for x in tests:
        k=tuple(x[j] for j in KEY); kk=k+(x['Statistic'],)
        check(k in modules and kk not in lookup and x['Statistic'] in ('Signed_Density','Pattern_Concordance') and int(x['Genes'])==len(modules[k]),'Invalid preservation test identity')
        check(int(x['Within_Module_Pairs'])==len(modules[k])*(len(modules[k])-1)//2 and int(x['Permutations'])==20000 and int(x['Invalid_Null'])==0 and x['Testable']=='True','Invalid test definition')
        count=int(x['Exceedances']); check(0<=count<=20000,'Invalid exceedance count')
        val=(1+count)/20001; check(same(x['Monte_Carlo_P'],val) and same(x['P_For_Holm'],val),'Monte Carlo p-value mismatch')
        raw.append(val); lookup[kk]=x
    # Independent Holm step-down calculation (sorted ranks, running maximum).
    adj=np.ones(68); running=0.
    for rank,i in enumerate(sorted(range(68),key=lambda j:raw[j])):
        running=max(running,min(1.,(68-rank)*raw[i])); adj[i]=running
    for x,a in zip(tests,adj):
        check(same(x['Holm_Adjusted_P'],a) and (x['Reject']=='True')==(a<=.05),'Holm decision mismatch')
    seen=set(); den=pat=both=either=0
    for x in summaries:
        k=tuple(x[j] for j in KEY); check(k in modules and k not in seen and int(x['Genes'])==len(modules[k]),'Summary module mismatch'); seen.add(k)
        a=lookup[k+('Signed_Density',)]; b=lookup[k+('Pattern_Concordance',)]
        for field,y,pr in [('Signed_Density',a,'Density'),('Pattern_Concordance',b,'Pattern')]:
            check(same(x[field],y['Observed']) and same(x[pr+'_Holm_P'],y['Holm_Adjusted_P']) and x[pr+'_Reject']==y['Reject'],'Preservation summary inconsistent')
        aa=a['Reject']=='True'; bb=b['Reject']=='True'
        check((x['Both_Reject']=='True')==(aa and bb) and x['Both_Testable']=='True','Joint preservation summary mismatch')
        den+=aa;pat+=bb;both+=aa and bb;either+=aa or bb
    check((den,pat,both,either)==(r['density_reject'],r['pattern_reject'],r['both_reject'],r['either_reject'])==(30,32,29,33) and sum(adj<=.05)==62,'Preservation totals mismatch')
    return q,d,genes,pairs,modules,ordered,lookup

def module_means(R,indices):
    return np.array([(R[np.ix_(ids,ids)].sum()-np.trace(R[np.ix_(ids,ids)]))/(len(ids)*(len(ids)-1)) for ids in indices])

def sample_module_means(x,draws,indices):
    """x gene x patient; same draws used across tissues. No edge independence assumption.
    Identity: average off-diagonal Pearson r = (||sum standardized gene vectors||² - k)/(k(k-1)).
    Invalid variance in any module gene makes that module/draw undefined, not silently zero.
    """
    sampled=np.ascontiguousarray(x[:,draws].transpose(1,0,2),dtype=np.float64)
    sampled-=sampled.mean(axis=2,keepdims=True)
    norm=np.sqrt(np.einsum('bgn,bgn->bg',sampled,sampled))
    # ptp on raw draws ensures an exactly constant resample is invalid despite rounding.
    ok=np.isfinite(norm)&(norm>0)&(np.ptp(x[:,draws],axis=2).T>0)
    np.divide(sampled,norm[:,:,None],out=sampled,where=ok[:,:,None]); sampled[~ok]=0.
    out=np.full((len(draws),len(indices)),np.nan)
    for j,ids in enumerate(indices):
        good=ok[:,ids].all(axis=1); s=sampled[:,ids,:].sum(axis=1); k=len(ids)
        v=(np.einsum('bn,bn->b',s,s)-k)/(k*(k-1)); out[good,j]=v[good]
    return out

def paired_deltas(normal,tumor,draws,indices):
    return sample_module_means(tumor,draws,indices)-sample_module_means(normal,draws,indices)

def bootstrap(normal,tumor,indices,B=B,seed=SEED,batch=BATCH,progress=False):
    rng=np.random.default_rng(seed); n=normal.shape[1]; out=np.empty((B,len(indices)))
    for i in range(0,B,batch):
        count=min(batch,B-i); draw=rng.integers(0,n,size=(count,n));out[i:i+count]=paired_deltas(normal,tumor,draw,indices)
        if progress and ((i+count)%2000==0 or i+count==B): print('PAIRED BOOTSTRAP',i+count,'/',B,flush=True)
    return out

def smoke():
    rng=np.random.default_rng(42); n=rng.normal(size=(8,12)); t=.5*n+rng.normal(size=n.shape); idx=[np.array([0,2,4,7]),np.array([1,4,5])]
    draws=np.vstack([np.arange(12),rng.integers(0,12,12),rng.integers(0,12,12)])
    vals=paired_deltas(n,t,draws,idx)
    for i,d in enumerate(draws):
        direct=module_means(np.corrcoef(t[:,d]),idx)-module_means(np.corrcoef(n[:,d]),idx)
        check(np.allclose(vals[i],direct,rtol=0,atol=1e-12),'Direct mean correlation check failed')
    check(np.allclose(vals,-paired_deltas(t,n,draws,idx),atol=1e-12),'Paired sign check failed')
    check(np.allclose(vals,paired_deltas(n*3+2,t*7-1,draws,idx),atol=1e-12),'Scale/shift check failed')
    a=bootstrap(n,t,idx,B=37,seed=5,batch=3); b=bootstrap(n,t,idx,B=37,seed=5,batch=11)
    check(np.allclose(a,b,equal_nan=True,atol=1e-12),'Seed/batch check failed')
    z=n.copy(); z[0]=0; z[0,0]=1; bad=sample_module_means(z,np.array([[1,2,3,4,5,6,7,8,9,10,11,1]]),idx)
    check(np.isnan(bad[0,0]) and np.isfinite(bad[0,1]),'Module-specific invalid resample handling failed')
    leave=np.array([np.delete(np.arange(12),i) for i in range(12)]); v=paired_deltas(n,t,leave,idx)
    for i,d in enumerate(leave): check(np.allclose(v[i],module_means(np.corrcoef(t[:,d]),idx)-module_means(np.corrcoef(n[:,d]),idx),atol=1e-12),'Delete-one-pair check failed')

def js(x):return json.dumps(x,indent=2,allow_nan=False).encode('utf-8')
def tab(rr):
    f=io.StringIO(newline='');w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr);return f.getvalue().encode('utf-8')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--accept-descriptive-design',action='store_true');ap.add_argument('--audit-only',action='store_true');ap.add_argument('--archive-dir',type=Path);a=ap.parse_args()
    root=PHASE/'Results/Step90';q,d,genes,pairs,modules,ordered,prior=audit(a.archive_dir or root);smoke()
    print('PASS: 4 preservation hashes, 12 QC hashes, 9 pre-QC hashes, all 68 Monte Carlo/Holm decisions and 34 module summaries; paired resampling, direct correlation and jackknife smoke tests',flush=True)
    if a.audit_only:return
    check(a.archive_dir is None and a.accept_descriptive_design,'Explicit acceptance of descriptive-only design required; custom archive directory audit-only')
    # Record the design before opening the local expression file for this analysis.
    out=root/('Step90D_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    pack=root/'Step90D_Connectivity_Review_Package.zip';check(not pack.exists(),'Existing result archive: do not overwrite')
    def write(n,b):(out/n).write_bytes(b)
    design='''# Step90D — Complementary descriptive differential module connectivity
Retain all 34 originally frozen mapped modules in their original method/condition/label identity, regardless of Step90C2 preservation outcomes. Shared universe 994 genes, 77 paired GSE40419 patients. Mean signed Pearson correlation over all unordered within-module gene pairs, separately for tumor and adjacent normal, and tumor minus normal; not absolute correlation or adjacency strength. Reference GSE19804 mean correlation differences are descriptive only. No raw tissue-label swaps.
Design amendment: Step90D is descriptive, not a separately calibrated confirmatory hypothesis test. The originally proposed inferential module-change analysis is not implemented. Report paired delete-one-patient jackknife standard errors and 20,000 paired percentile bootstrap resamples (seed 9012026; identical resampled patient indices for tumor, normal and all modules). Percentiles 2.5/97.5 on valid module-specific draws, reported only if >=95% valid; record invalid counts. These are descriptive intervals conditional on valid draws, not validated coverage, simultaneous intervals, or multiplicity-controlled evidence. No p-values, no significance decisions, no selection based on preservation or intervals. Fixed seed and validity threshold are pragmatic analysis choices. Previous edge and preservation decisions unchanged. GSE140343 sealed; GSE40419 results not for Phase13 tuning.
'''
    write('Step90D_Descriptive_Design.md',design.encode());write('Step90D_Analysis_Lock.json',js(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),preservation_archive_sha256=PRES_ARCHIVE,qc_archive_sha256=prev.ARCHIVE,local_matrix_sha256=prev.MATRIX,reference_archive_sha256=prev.REF,script_sha256=sha(Path(__file__)),design_sha256=sha(out/'Step90D_Descriptive_Design.md'),modules=[list(k) for k in ordered],bootstrap_replicates=B,seed=SEED,min_valid_fraction=MIN_VALID,mode='DESCRIPTIVE_ONLY',holdout_access_authorized=False,phase13_tuning_authorized=False,python=platform.python_version(),numpy=np.__version__)))
    local=PHASE.joinpath(*PureWindowsPath(q['local_matrix_path']).parts);check(sha(local)==prev.MATRIX,'Local matrix hash mismatch')
    with np.load(local,allow_pickle=False) as m:
        check(m['genes'].tolist()==genes,'Gene order mismatch')
        for key,field in [('patient_labels','Patient_Label'),('normal_gsm','Normal_GSM'),('tumor_gsm','Tumor_GSM')]:check(m[key].tolist()==[x[field] for x in pairs],'Pair order mismatch: '+key)
        n=m['normal'].astype(float);t=m['tumor'].astype(float)
    check(n.shape==t.shape==(994,77) and np.isfinite(n).all() and np.isfinite(t).all(),'Expression matrix mismatch')
    ref=prev.load_reference(PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip',json.loads(d['Reference_Matrix_Schema.json']),genes)
    val={'Normal':np.corrcoef(n),'Tumor':np.corrcoef(t)}
    for R in val.values():prev.validate_corr(R,994)
    gidx={g:i for i,g in enumerate(genes)};indices=[np.array([gidx[g] for g in modules[k]]) for k in ordered]
    for k,ids in zip(ordered,indices):
        i,j=np.triu_indices(len(ids),1); u=ref[k[1]][ids[i],ids[j]];v=val[k[1]][ids[i],ids[j]]
        observed=prev.stats(u,v)[0]
        for s,x in zip(('Signed_Density','Pattern_Concordance'),observed):check(same(x,prior[k+(s,)]['Observed']),'Local preservation statistic changed: '+str(k))
    print('PASS: actual frozen matrices, gene and patient order, all 68 preservation observed statistics reproduced',flush=True)
    vn=module_means(val['Normal'],indices);vt=module_means(val['Tumor'],indices);delta=vt-vn
    rn=module_means(ref['Normal'],indices);rt=module_means(ref['Tumor'],indices);rd=rt-rn
    check(np.allclose(delta,paired_deltas(n,t,np.arange(77)[None,:],indices)[0],atol=1e-12,rtol=0),'Direct full-sample check failed')
    leave=np.array([np.delete(np.arange(77),i) for i in range(77)])
    jack=np.concatenate([paired_deltas(n,t,leave[i:i+BATCH],indices) for i in range(0,77,BATCH)])
    check(jack.shape==(77,34) and np.isfinite(jack).all(),'Frozen leave-one-pair QC unexpectedly failed')
    se=np.sqrt(76/77*np.sum((jack-jack.mean(axis=0))**2,axis=0))
    boot=bootstrap(n,t,indices,progress=True);result=[]
    for j,k in enumerate(ordered):
        valid=boot[np.isfinite(boot[:,j]),j];cnt=len(valid);ok=cnt/B>=MIN_VALID
        lo,hi=np.percentile(valid,[2.5,97.5]).tolist() if ok else (None,None)
        side='NOT_REPORTED' if not ok else ('POSITIVE' if lo>0 else ('NEGATIVE' if hi<0 else 'INCLUDES_ZERO'))
        result.append(dict(zip(KEY,k))|dict(Genes=len(indices[j]),Within_Module_Pairs=len(indices[j])*(len(indices[j])-1)//2,Discovery_Normal_Mean_R=float(rn[j]),Discovery_Tumor_Mean_R=float(rt[j]),Discovery_Delta=float(rd[j]),Validation_Normal_Mean_R=float(vn[j]),Validation_Tumor_Mean_R=float(vt[j]),Validation_Delta=float(delta[j]),Paired_Jackknife_SE=float(se[j]),Bootstrap_Valid=cnt,Bootstrap_Invalid=B-cnt,Bootstrap_Valid_Fraction=cnt/B,Descriptive_Percentile_2_5=lo,Descriptive_Percentile_97_5=hi,Descriptive_Interval_Position=side,Same_Nonzero_Discovery_Direction=bool(rd[j]*delta[j]>0)))
    write('Step90D_Module_Connectivity.csv',tab(result));counts=Counter(x['Descriptive_Interval_Position'] for x in result)
    report=dict(status='COMPLETE_DESCRIPTIVE_MODULE_CONNECTIVITY_REVIEW_REQUIRED',genes=994,pairs=77,modules=34,memberships=3304,bootstrap_replicates=B,bootstrap_seed=SEED,positive_delta=int(sum(delta>0)),negative_delta=int(sum(delta<0)),zero_delta=int(sum(delta==0)),same_nonzero_discovery_direction=sum(x['Same_Nonzero_Discovery_Direction'] for x in result),descriptive_interval_counts=dict(counts),min_bootstrap_valid_fraction=min(x['Bootstrap_Valid_Fraction'] for x in result),p_values_computed=False,significance_decisions_made=False,inferential_module_change_calibration_performed=False,prior_preservation_decisions_changed=False,prior_edge_decisions_changed=False,holdout_accessed=False,phase13_tuning_authorized=False,expression_values_in_review_archive=False,local_matrix_sha256=prev.MATRIX,reference_archive_sha256=prev.REF,preservation_archive_sha256=PRES_ARCHIVE,qc_archive_sha256=prev.ARCHIVE,script_sha256=sha(Path(__file__)),note='Descriptive only; no new confirmatory module-change inference. Bootstrap intervals conditional on valid draws, not validated confidence coverage or multiple-testing control.',output_hashes={x.name:sha(x) for x in out.iterdir()})
    write('Step90D_Report.json',js(report))
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.iterdir()):z.write(f,f.name)
    print(json.dumps(report,indent=2));print('Output:',out);print('UPLOAD:',pack);print('NEXT: Step90E final module audit; no holdout access or Phase13 tuning')
if __name__=='__main__':main()
