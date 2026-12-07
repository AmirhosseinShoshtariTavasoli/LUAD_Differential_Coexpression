"""Freeze reviewed statistical amendment, then audit only technical structure of GSE40419.
No correlations, group summaries, gene mapping, or holdout access.
"""
from pathlib import Path
import argparse, csv, datetime, gzip, hashlib, io, json, math, zipfile
import Step85B_Calibrate_Paired_Differential_Correlation as old
import Step85B4_Calibrate_Global_Directional_Replication as global_test
from scipy.stats import beta

PHASE=Path(__file__).resolve().parent.parent
B4='570e66e32b001502c3ee5d9cdacaf5307080851f64ac0ace18cd8c0d325794b7'
B3='5e81d74fcb0ac1e5b14186e3edc221cd7ebcfe9e2cd52d9f7a20c253b9e0115d'
B2='eb68e12f8e6b27eaae2d449bdb27358d52da3dd629db2508effe0bee2d269869'
ACQ='f0beb7d59ea11dbc9df0191ac586a21c92af7b9ce219400bd99387a3cc1f8022'
CUTOFF=2.0385066923250004
EDGE_CUTOFF={40:5.602466265415024,49:5.376491178139898,77:4.8055403543250925}

def check(x,m):
    if not x: raise RuntimeError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def fsha(p):return old.sha(p)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def unpack(p,stem,expected):
    check(fsha(p)==expected,'Archive hash mismatch: '+stem)
    with zipfile.ZipFile(p) as z:
        check(z.testzip() is None,'ZIP CRC failure')
        names=z.namelist();r=json.loads(z.read(stem+'_Report.json'))
        check(len(names)==len(set(names)) and set(names)==set(r['output_hashes'])|{stem+'_Report.json'},'Archive inventory mismatch')
        d={n:z.read(n) for n in names}
        for n,h in r['output_hashes'].items():check(sha(d[n])==h,'Output hash mismatch '+n)
    return d,r

def audit(b4,b3,b2,edges):
    d,r=unpack(b4,'Step85B4',B4);e,q=unpack(b3,'Step85B3',B3);_,s=unpack(b2,'Step85B2',B2)
    check(r['prior_archive_sha256']==B3 and q['prior_archive_sha256']==B2,'Archive lineage mismatch')
    check(q['status']=='PASS_BOUNDED_RECALIBRATION_REVIEW_REQUIRED' and q['primary_nominal_gate_counts']['PASS']==96 and q['family_gate_counts']['PASS']==9,'Secondary gate failed')
    for k in ('protocol_sha256','step84D_report_sha256','step85A_report_sha256','sealed_compressed_sha256'):
        check(r[k]==q[k]==s[k],'Calibration lineage mismatch: '+k)
    check(r['step85A_report_sha256']==ACQ,'Acquisition report mismatch')
    check(r['script_sha256']==fsha(Path(global_test.__file__)),'Global estimator source mismatch')
    check(q['script_sha256']==fsha(Path(global_test.__file__).parent/'Step85B3_Independent_Jackknife_Recalibration.py'),'Edge estimator source mismatch')
    check(all(not x[k] for x in (r,q) for k in ('expression_parsing_authorized','expression_content_accessed','holdout_accessed')),'Unexpected prior access')
    g=global_test.graph(edges);check(len(g[0])==153 and len(g[1])==200 and r['edge_sha256']==fsha(edges),'Edge lock mismatch')
    des=json.loads(d['Step85B4_Frozen_Simulation_Design.json']); c=json.loads(d['Step85B4_Frozen_Cutoff.json']); fit=rows(d['Step85B4_Fit.csv']); nul=rows(d['Step85B4_Independent_Null.csv']); power=rows(d['Step85B4_Power.csv'])
    check(c['design_sha256']==sha(d['Step85B4_Frozen_Simulation_Design.json']) and c['fit_sha256']==sha(d['Step85B4_Fit.csv']),'Cutoff lineage mismatch')
    check(c['cutoff']==r['cutoff']==CUTOFF==max(c['native_cutoff'],max(float(x['Fit_Quantile']) for x in fit)),'Cutoff mismatch')
    check(r['n']==des['n']==c['n']==77 and c['alpha']==.05,'Design mismatch')
    check([x['Scenario'] for x in nul]==des['validation_scenarios'] and len(nul)==14,'Null inventory mismatch')
    check([x['Scenario'] for x in power]==des['power_scenarios'] and len(power)==6,'Power inventory mismatch')
    for x in nul+power:
        isnull=x in nul; n=int(x['Replicates']); k=int(x['Rejections']); tail=.05/(2*(len(nul) if isnull else len(power)))
        lo=0 if k==0 else float(beta.ppf(tail,k,n-k+1));hi=1 if k==n else float(beta.ppf(1-tail,k+1,n-k))
        check(n==des['validation_reps' if isnull else 'power_reps'] and math.isclose(k/n,float(x['Rate'])) and math.isclose(lo,float(x['MC_Lower']),rel_tol=1e-10,abs_tol=1e-12) and math.isclose(hi,float(x['MC_Upper']),rel_tol=1e-10,abs_tol=1e-12),'Monte Carlo interval mismatch')
        check(float(x['True_A'])==des['models'][x['Scenario']]['true_A'],'Population estimand mismatch')
        if isnull:check(float(x['True_A'])<=0 and hi<=.05 and x['Gate']=='PASS','Global null gate failed')
        elif x['Scenario'] in des['power_targets']:check(lo>=des['power_targets'][x['Scenario']] and x['Gate']=='PASS','Global power gate failed')
    check(r['status']=='PASS_BOUNDED_GLOBAL_CALIBRATION_REVIEW_REQUIRED' and r['null_pass']==14 and r['power_targets_passed'],'Global gate failed')
    ec=json.loads(e['Step85B3_Frozen_Design.json']);check({x['N']:x['Cutoff'] for x in ec['cutoffs'] if x['Alpha']==.00025}==EDGE_CUTOFF,'Secondary cutoff mismatch')
    print('PASS: B2/B3/B4 archives, 16 output hashes, source lineage, exact graph, independently recomputed global Monte Carlo bounds')
    return r,q

AMENDMENT='''# Step 85B.5 — Frozen statistical protocol amendment
This dated, local amendment supersedes the primary endpoint and testing rules in Step83 and the corresponding statements in Step84D. Preserve both originals. It is not a prospective preregistration of the original project.

## Primary endpoint and decision
Use the exact original Step44 200 unordered edges and signs (153 genes), no selection or weights based on the new cohorts. GSE40419 is primary, with exactly 77 complete frozen patient pairs. On the prespecified primary expression scale log2(RPKM + 1), conditional on verifying that the supplied values really are unlogged nonnegative RPKM, estimate A = mean over the 200 edges of discovery sign times (Pearson r_tumor minus Pearson r_adjacent-normal). Use the same patients in both conditions. H0: population A <= 0; H1: A > 0. Compute Ahat on the full cohort. Delete one complete patient pair at a time, recompute A, and calculate SE = sqrt((n-1)/n * sum_i (A_leave_i - mean(A_leave))^2). Use T = Ahat/SE. Reject the global null only if T >= 2.0385066923250004 using the exact Step85B4 estimator. The threshold is fixed, not a p-value. Report Ahat, SE, T, decision and descriptive uncertainty. No general exact confidence interval coverage or universal level guarantee is claimed; Monte Carlo evidence covers only the modeled scenarios. No independent-edge binomial test or raw condition swaps. A positive aggregate does not establish that all or most edges replicate. The primary scale choice is fixed now, before parsing; verify provenance and value semantics first, do not switch based on outcomes. Any raw-RPKM or Spearman comparison is exploratory sensitivity, not a replacement primary endpoint.

## Technical coverage and access
Require exact 77 complete independent pairs and all 200 edges evaluable (153 unambiguously mapped genes, finite values and nonzero variances including all leave-one-patient subsets); otherwise withhold the locked global decision. No interpolation, missing-edge averaging, outcome-based sample removal or mapping optimization. If needed, a new prospective technical-coverage-only amendment and calibration is required before differential outcomes are accessed; if the firewall cannot be maintained, the altered analysis is exploratory. Technical QC may inspect primary data structure, identifier mapping, pooled quality metrics and coverage without calculating differential outcomes. Lock gene identifiers, mapping rules, preprocessing and pair inventory at Step86. GSE140343 (49 pairs) remains sealed until the separate algorithm/benchmark lock; primary outcomes must not tune the algorithm. Preserve the 10 unmatched GSE40419 tumors as excluded from paired inference. Do not equate public metadata eligibility with definitive donor independence. Retain the GSE40419 driver-screening selection limitation.

## Secondary and complementary endpoints
Keep the original 200 edges and directions. Use Step85B3 Fisher-transformed paired delete-one-patient jackknife with frozen one-sided cutoff 4.8055403543250925 at n=77, 5.376491178139898 at n=49, 5.602466265415024 at n=40, corresponding to nominal per-edge 0.05/200. Only use these for exact calibrated n, with the frozen patient inventory or a documented outcome-blind technical exclusion rule. No Holm, BH or BY applied to pseudo-p-values derived from the fixed thresholds; untestable edges are reported, not called null. Report raw correlation differences, signs, descriptive uncertainty, all tests and exclusions. Bounded family-wise simulation evidence, not universal FWER control; no joint 5% guarantee across primary and secondary endpoints. Low secondary power (mean 10.413% in the five n=77 alternatives) is a limitation; non-rejection is not proof of no change. Community preservation remains complementary; original 34 modules and inferential plans require separate specification. Unadjusted edge-level results exploratory. No clinical or causal claims.

## Calibration record
Original Wald failure preserved. Secondary recalibration: 96/96 nominal, 288/288 tolerance and 9/9 family gates. Global fresh validation: 14/14 null gates, maximum observed rate 0.02625, maximum simultaneous Monte Carlo upper bound 0.03078670471929296; Gaussian power at A=0.10 1.0, heavy-tail power 0.9755. The engineering targets were 0.8 and 0.5. Power is scenario-specific. This supports bounded calibration only; not a new algorithm claim or a guarantee of Q1 acceptance.
'''

def freeze(phase,r,q):
    out=phase/'Results/Step85B5';out.mkdir(parents=True,exist_ok=True)
    protocol=out/'Step85B5_Frozen_Statistical_Amendment.md'; rp=out/'Step85B5_Report.json'
    links={k:r[k] for k in ('protocol_sha256','step84D_report_sha256','step85A_report_sha256','sealed_compressed_sha256','edge_sha256')}
    links.update(global_archive_sha256=B4,secondary_archive_sha256=B3,screen_archive_sha256=B2,global_script_sha256=r['script_sha256'],edge_script_sha256=q['script_sha256'])
    if rp.exists():
        a=json.loads(rp.read_text(encoding='utf-8'));check(all(a[k]==v for k,v in links.items()) and a['amendment_sha256']==fsha(protocol) and a['status']=='PASS_METHOD_FREEZE_TECHNICAL_QC_ONLY','Existing freeze mismatch');return rp
    check(not any(out.iterdir()),'Incomplete prior freeze; review manually')
    protocol.write_text(AMENDMENT+'\n## Frozen lineage\n'+''.join('- '+k+': '+v+'\n' for k,v in links.items()),encoding='utf-8',newline='\n')
    dump(rp,dict(status='PASS_METHOD_FREEZE_TECHNICAL_QC_ONLY',frozen_utc=now(),**links,amendment_sha256=fsha(protocol),script_sha256=fsha(Path(__file__)),global_cutoff=CUTOFF,edge_cutoffs=EDGE_CUTOFF,primary_pairs=77,primary_edges=200,primary_transform='log2(RPKM+1) conditional on verified unlogged RPKM semantics',technical_QC_authorized=True,differential_outcome_access_authorized=False,holdout_access_authorized=False))
    return rp

def inspect_file(path,aliases,expected):
    # Detect only standard tab/comma/whitespace delimiters; never infer sample identity by position.
    with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
        header=next((x for x in f if x.strip()),'');check(header,'Empty gzip payload')
        sep='\t' if '\t' in header else ',' if ',' in header else None
        def split(line):return next(csv.reader([line.rstrip('\r\n')],delimiter=sep)) if sep else line.split()
        names=[v.strip().strip('"') for v in split(header)]; mapping={i:aliases[v] for i,v in enumerate(names) if v in aliases}
        ids=list(mapping.values()); mapped=len(ids)==len(set(ids)) and set(ids)==expected
        width_counts={}; blank=0; row_count=0; invalid=0; negative=0; missing=0; nonfinite=0; adjusted=False
        for line in f:
            if not line.strip():blank+=1;continue
            v=split(line);row_count+=1;width_counts[len(v)]=width_counts.get(len(v),0)+1
            if row_count==1 and len(v)==len(names)+1 and len(mapping)==len(names): adjusted=True
            if not mapped or len(v)!=len(names)+int(adjusted):continue
            for i in mapping:
                x=v[i+int(adjusted)].strip()
                if x.lower() in ('','na','nan','null','n/a'):missing+=1;continue
                try:y=float(x)
                except ValueError:invalid+=1;continue
                if not math.isfinite(y):nonfinite+=1
                elif y<0:negative+=1
        width_ok=bool(row_count) and set(width_counts)=={len(names)+int(adjusted)}
        status='PASS_STRUCTURE_MAPPING_REVIEW_REQUIRED' if mapped and width_ok and not (invalid or negative or missing or nonfinite) else 'REVIEW_STRUCTURE_OR_SAMPLE_MAPPING'
        return dict(status=status,delimiter={'\t':'TAB',',':'COMMA',None:'WHITESPACE'}[sep],header_fields=names,matched_sample_columns=len(ids),unique_matched_samples=len(set(ids)),expected_samples=len(expected),unmapped_expected_samples=sorted(expected-set(ids)),non_sample_headers=[v for i,v in enumerate(names) if i not in mapping],implicit_leading_row_identifier=adjusted,data_rows=row_count,row_width_counts=width_counts,blank_lines=blank,numeric_counts_evaluated=mapped,invalid_numeric_cells=invalid if mapped else None,missing_cells=missing if mapped else None,nonfinite_cells=nonfinite if mapped else None,negative_cells=negative if mapped else None,gzip_payload_read_to_eof=True,correlations_computed=False,group_summaries_computed=False,holdout_accessed=False)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--accept-amendment',action='store_true');ap.add_argument('--self-test',action='store_true');ap.add_argument('--archive-dir',type=Path,default=PHASE/'Results');ap.add_argument('--edges',type=Path,default=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv');a=ap.parse_args()
    r,q=audit(*(a.archive_dir/(s+'_Calibration_Package.zip') for s in ('Step85B4','Step85B3','Step85B2')),a.edges)
    if a.self_test:return
    check(a.accept_amendment,'Explicit amendment acceptance required before local freeze and technical parsing')
    links=old.verify();check(all(r[k]==v for k,v in links.items()),'Local sealed lineage mismatch')
    rp=freeze(PHASE,r,q);print('PASS: statistical amendment frozen:',rp.parent)
    meta=PHASE/'Results/Step84_Final_Review_Package.zip'
    role=json.loads((PHASE/'Results/Step84D/Step84D_Report.json').read_text(encoding='utf-8'));check(fsha(meta)==role['source_archive_sha256'],'Metadata archive mismatch')
    with zipfile.ZipFile(meta) as z:
        names=[n for n in z.namelist() if n.endswith('Step84C_Sample_Map.csv')];check(len(names)==1,'Sample map missing or ambiguous');sm=rows(z.read(names[0]))
    expected={x['GSM'] for x in sm};check(len(sm)==len(expected)==164,'Metadata sample count mismatch')
    aliases={}
    for x in sm:
        for k in ('GSM','Title'):
            v=x[k];check(v not in aliases or aliases[v]==x['GSM'],'Ambiguous sample label');aliases[v]=x['GSM']
    source=PHASE/'Data/GSE40419/Sealed/GSE40419_LC-87_RPKM_expression.txt.gz'
    qc=inspect_file(source,aliases,expected);qc.update(frozen_method_report_sha256=fsha(rp),source_sha256=fsha(source),expression_content_accessed=True,technical_QC_complete=False,differential_outcome_access_authorized=False)
    out=PHASE/'Results/Step85C'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False);dump(out/'Step85C_Structure_Report.json',qc)
    print(json.dumps({k:v for k,v in qc.items() if k!='header_fields'},indent=2));print('Output:',out);print('NEXT: sample/feature identifier and scale review; no differential outcomes or holdout access')
if __name__=='__main__':main()
