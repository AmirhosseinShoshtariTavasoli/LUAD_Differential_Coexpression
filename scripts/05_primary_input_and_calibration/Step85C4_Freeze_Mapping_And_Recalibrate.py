"""Outcome-blind mapping freeze and reduced-graph simulation. No expression decompression."""
from pathlib import Path
import argparse, csv, io, json, zipfile, hashlib, datetime
from collections import Counter
import Step85B4_Calibrate_Global_Directional_Replication as cal
import numpy as np
from scipy.stats import t
PHASE=Path(__file__).resolve().parent.parent
MAP_SHA='f275a46ae26681fdadf833f7d3d3338d79db9106bb9a21705a3f73bf50415510'
INV_SHA='2feaaabfce7e72ac305e024735144554dbaaddf87934fa61ceda018d5b06a1f0'
FREEZE_SHA='20384bcc7175d4966b9d0d023709dfbaa78abb3c89708b26ee09076f82b49eb9'
EST_SHA='a3df059ba6819f2f2e74e76f3a0d59325cc1eef1298a01327162a18f446d2a2c'
SEEDS=(85442026,185442026,285442026)
check=cal.check; sha=cal.sha; dump=cal.dump; write=cal.write

def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def unpack(p,stem,expected):
    check(sha(p)==expected,'Archive bytes differ: '+stem)
    with zipfile.ZipFile(p) as z:
        report=json.loads(z.read(stem+'_Report.json')); names=z.namelist(); hashes=report['output_hashes']
        check(len(names)==len(set(names)) and set(names)==set(hashes)|{stem+'_Report.json'},'Archive inventory mismatch')
        for k,v in hashes.items():check(hashlib.sha256(z.read(k)).hexdigest()==v,'Hash mismatch '+k)
        wanted={k:z.read(k) for k in names if not k.startswith('Raw/')}
        if stem=='Step85C3':
            ledger=json.loads(wanted['Reference_Ledger.json']);check(len(ledger)==18 and {r['file'] for r in ledger}=={k for k in hashes if k.startswith('Raw/')},'Ledger inventory mismatch')
            for r in ledger:check(r['sha256']==hashes[r['file']] and r['bytes']==z.getinfo(r['file']).file_size,'Ledger mismatch')
    return report,wanted

def audit(mp,ip,ep):
    check(sha(Path(cal.__file__))==EST_SHA,'Estimator source changed');cal.graph(ep)
    mr,md=unpack(mp,'Step85C3',MAP_SHA);ir,idata=unpack(ip,'Step85C2',INV_SHA)
    check(mr['inventory_archive_sha256']==INV_SHA and mr['status']=='REVIEW_MAPPING_CANDIDATES_ONLY' and not mr['mapping_frozen'],'Mapping lineage/status mismatch')
    for r in (mr,ir):check(r['edge_sha256']==cal.EDGE_SHA and r['source_sha256']==cal.old.SEALED and r['freeze_report_sha256']==FREEZE_SHA and not r['holdout_accessed'] and not r['differential_outcome_access_authorized'],'Mapping/inventory lineage mismatch')
    check(not mr['expression_accessed'] and not ir['correlations_computed'] and not ir['group_summaries_computed'],'Prior outcome access')
    inv=rows(idata['Step85C2_Feature_Inventory.csv']); lookup={r['Row']:r for r in inv};check(len(lookup)==len(inv)==36742,'Inventory mismatch')
    sp=json.loads(idata['Step85C2_Scale_Provenance.json']);check(sp['records_confirmed']==164 and sp['scale']=='RPKM as deposited; log2(RPKM+1) frozen for later processing','RPKM provenance mismatch')
    cand=rows(md['Candidate_Feature_Map_REVIEW_ONLY.csv']); good=[];bad=[]; used=set()
    for r in cand:
        check(r['Row'] in lookup and all(r[k]==lookup[r['Row']][k] for k in ('gene','accession','chrom','start','end','strand')),'Candidate source row mismatch')
        if r['Status']=='REVIEW_SUPPORTED':
            check(not r['Flags'] and r['Global_Accession_Count']=='1' and ('1' in (r['HGNC_Accession_Match'],r['NCBI_Accession_Match'])) and r['NCBI_Symbol']==r['Approved_Symbol'] and r['Row'] not in used,'Unsupported or duplicated row')
            used.add(r['Row']);good.append(r)
        else:
            check(r['Status']=='REVIEW_FLAGGED' and r['Flags']=='ACCESSION_UNSUPPORTED_OR_CONFLICT','Unexpected flag');bad.append(r)
    check(len(good)==250 and len(bad)==10,'Mapping row counts mismatch')
    check(Counter(r['Frozen_Gene'] for r in bad)=={'AQP1':3,'CYP3A5':5,'GIMAP6':1,'HPGD':1},'Flagged row counts mismatch')
    supported=Counter(r['Frozen_Gene'] for r in good);summ=rows(md['Frozen_Gene_Mapping_Summary.csv'])
    check(len(summ)==153 and all(int(r['Supported_Rows'])==supported[r['Frozen_Gene']] for r in summ),'Mapping summary mismatch')
    original=rows(ep.read_bytes());genes={r[k] for r in original for k in ('Gene_A','Gene_B')};check(set(supported)==genes-{'MUC5AC'} and len(supported)==152,'Unexpected gene coverage')
    eligible=[r for r in original if r['Gene_A'] in supported and r['Gene_B'] in supported];excluded=[r for r in original if r not in eligible]
    check(len(eligible)==198 and [int(r['Discovery_Rank']) for r in excluded]==[21,26],'Unexpected edge exclusion')
    # Preserve only frozen discovery fields in simulation graph (not old replication outcomes).
    fields=('Discovery_Rank','Gene_A','Gene_B','Discovery_Delta_R');reduce=lambda rr:[{k:r[k] for k in fields} for r in rr]
    return good,bad,reduce(eligible),reduce(excluded)

def graph(eligible):
    genes=sorted({r[k] for r in eligible for k in ('Gene_A','Gene_B')});idx={v:i for i,v in enumerate(genes)}
    a,b=np.array([(idx[r['Gene_A']],idx[r['Gene_B']]) for r in eligible]).T;s=np.sign([float(r['Discovery_Delta_R']) for r in eligible])
    check(len(genes)==152 and len(a)==198 and np.all(s!=0),'Reduced graph mismatch');return genes,a,b,s

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--mapping',type=Path,default=PHASE/'Results/Step85C3/Step85C3_Mapping_Review_Package.zip');ap.add_argument('--inventory',type=Path,default=PHASE/'Results/Step85C2/Step85C2_Feature_Review_Package.zip');ap.add_argument('--edges',type=Path,default=PHASE.parent/'phase 4/Results/Step44/Step44_Top200_Discovery_Differential_Edges.csv');ap.add_argument('--accept-coverage-amendment',action='store_true');ap.add_argument('--self-test',action='store_true');a=ap.parse_args()
    good,bad,eligible,excluded=audit(a.mapping,a.inventory,a.edges);g=graph(eligible);fit,val,power,models=cal.scenarios(g);cal.smoke(g,models)
    print('PASS: 21 mapping hashes, 18 reference ledger entries, 3 inventory hashes; 250 supported rows, 10 excluded; 152 genes, 198 edges',flush=True)
    if a.self_test:
        for name in val+power:cal.draw(np.random.default_rng(16),77,models[name],3,g)
        print('PASS: reduced graph synthetic smoke tests only');return
    check(a.accept_coverage_amendment,'Explicit acceptance required; use --accept-coverage-amendment only before any differential outcome analysis')
    links=cal.old.verify(); fr=PHASE/'Results/Step85B5/Step85B5_Report.json';check(sha(fr)==FREEZE_SHA,'Method freeze mismatch');f=json.loads(fr.read_text(encoding='utf-8'));check(f['amendment_sha256']==sha(fr.parent/'Step85B5_Frozen_Statistical_Amendment.md') and not f['differential_outcome_access_authorized'],'Amendment mismatch')
    out=PHASE/'Results/Step85C4'/('Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    write(out/'Frozen_Supported_Features.csv',good);write(out/'Excluded_Unsupported_Features.csv',bad);write(out/'Reduced_Frozen_Edges.csv',eligible);write(out/'Excluded_Frozen_Edges.csv',excluded)
    amendment='''# Technical coverage amendment (outcome-blind)\nOriginal full 200-edge primary decision is unavailable in GSE40419 because MUC5AC has no supported feature in the archived annotation review. Preserve all prior protocols. The sole amended primary graph contains the 198 original edges whose endpoints have supported mappings, retaining original discovery directions and equal weights. No new edges or sample exclusions. Exactly 77 frozen pairs are required. The four partially supported genes use supported rows only; ten unsupported rows are excluded without claiming their labels are wrong. Gene-level proxy per sample is the median of log2(RPKM+1) across all supported rows (single row unchanged), including supported NR accessions. This is a robust transcript-feature summary, not total gene abundance. No expression-dependent feature selection, imputation or change in aggregation. Require finite values and nonzero within-condition variance in full and all leave-one-pair subsets. Any further coverage failure blocks this endpoint pending documented review, not automatic graph reduction. Global statistic is signed mean raw Pearson difference divided by paired delete-one jackknife SE, unchanged from Step85B4 except graph. Refit cutoff with same rule on reduced topology and fresh fit/validation/power seeds. Same null and power gates. Only a separate subsequent freeze may authorize outcome computation. Secondary testing retains original 200-edge family and fixed Step85B3 per-edge cutoff (two missing edges untestable, no smaller multiplicity denominator). GSE140343 remains sealed. Calibration is bounded to modeled distributions; no exact p-value or universal error guarantee. Acceptance attests no differential outcomes accessed before this amendment.\n'''
    (out/'Technical_Coverage_Amendment.md').write_text(amendment,encoding='utf-8',newline='\n')
    design=dict(n=77,edges=198,genes=152,fit_reps=cal.FIT,validation_reps=cal.VALID,power_reps=cal.POWER,seeds=SEEDS,fit_scenarios=fit,validation_scenarios=val,power_scenarios=power,fit_quantile=cal.FIT_QUANTILE,alpha=cal.ALPHA,power_targets=cal.POWER_TARGETS,cutoff_rule='max(native t .95, each fit empirical .975 quantile higher); no validation refit',mapping_sha256=MAP_SHA,inventory_sha256=INV_SHA,original_graph_sha256=cal.EDGE_SHA,reduced_graph_sha256=sha(out/'Reduced_Frozen_Edges.csv'),feature_map_sha256=sha(out/'Frozen_Supported_Features.csv'),amendment_sha256=sha(out/'Technical_Coverage_Amendment.md'),models={name:dict(true_A=m[5],distribution=m[3],latent_correlation=m[2],rms_edge_difference=m[6],normal_cholesky_sha256=hashlib.sha256(m[0].tobytes()).hexdigest(),tumor_cholesky_sha256=hashlib.sha256(m[1].tobytes()).hexdigest()) for name,m in models.items()})
    dump(out/'Frozen_Simulation_Design.json',design)
    rng=np.random.default_rng(SEEDS[0]);native=float(t.ppf(.95,76));fitrows=[]
    for name in fit:
        x=cal.draw(rng,77,models[name],cal.FIT,g);q=float(np.quantile(x[:,2],cal.FIT_QUANTILE,method='higher'));fitrows.append(dict(Scenario=name,Replicates=cal.FIT,Fit_Quantile=q));print('FIT',name,q,flush=True)
    cutoff=max(native,max(r['Fit_Quantile'] for r in fitrows));write(out/'Fit.csv',fitrows);dump(out/'Frozen_Cutoff.json',dict(cutoff=cutoff,native_cutoff=native,design_sha256=sha(out/'Frozen_Simulation_Design.json'),fit_sha256=sha(out/'Fit.csv')))
    def evaluate(names,seed,reps,isnull):
        rng=np.random.default_rng(seed);result=[]
        for name in names:
            x=cal.draw(rng,77,models[name],reps,g);k=int(np.sum(x[:,2]>=cutoff));lo,hi=cal.bounds(k,reps,.05/(2*len(names)));goal=cal.POWER_TARGETS.get(name)
            status=('PASS' if hi<=.05 else 'FAIL' if lo>.05 else 'INDETERMINATE') if isnull else ('DESCRIPTIVE' if goal is None else 'PASS' if lo>=goal else 'FAIL' if hi<goal else 'INDETERMINATE')
            result.append(dict(Scenario=name,True_A=models[name][5],Replicates=reps,Rejections=k,Rate=k/reps,MC_Lower=lo,MC_Upper=hi,Power_Target=goal if goal is not None else '',Gate=status));print('NULL' if isnull else 'POWER',name,status,k/reps,flush=True)
        return result
    nr=evaluate(val,SEEDS[1],cal.VALID,True);pr=evaluate(power,SEEDS[2],cal.POWER,False);write(out/'Independent_Null.csv',nr);write(out/'Power.csv',pr)
    passed=all(r['Gate']=='PASS' for r in nr) and all(r['Gate']=='PASS' for r in pr if r['Scenario'] in cal.POWER_TARGETS)
    report=dict(status='PASS_REDUCED_GRAPH_CALIBRATION_REVIEW_REQUIRED' if passed else 'REVIEW_REDUCED_GRAPH_CALIBRATION_FAILED',genes=152,edges=198,supported_rows=250,excluded_rows=10,excluded_gene='MUC5AC',excluded_edge_ranks=[21,26],cutoff=cutoff,null_pass=sum(r['Gate']=='PASS' for r in nr),null_total=len(nr),max_null_upper=max(r['MC_Upper'] for r in nr),power={r['Scenario']:r['Rate'] for r in pr},expression_accessed=False,differential_outcome_access_authorized=False,holdout_accessed=False,technical_QC_complete=False,freeze_report_sha256=FREEZE_SHA,script_sha256=sha(Path(__file__)),**links,output_hashes={p.name:sha(p) for p in out.iterdir()})
    dump(out/'Step85C4_Report.json',report);package=out.parent/'Step85C4_Reduced_Graph_Review_Package.zip'
    with zipfile.ZipFile(package,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2));print('UPLOAD:',package);print('NEXT: final technical QC and graph calibration adjudication; no differential outcomes')
if __name__=='__main__':main()
