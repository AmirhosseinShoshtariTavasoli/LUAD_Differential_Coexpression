"""Final cached-output QC and Phase 4 reproducibility archive; no analyses rerun."""
from pathlib import Path
import csv, hashlib, json, zipfile, sys, platform, importlib.metadata as md
from collections import Counter
from datetime import datetime, timezone

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
R = PHASE / 'Results'
OUT = R / 'Step46'
STEPS = ['32C','33A','33B','34','35','36','37B','37C','38','39A','39B','40','41','42','43','44','45']
SOURCE_SHA = 'ee3c3b735ba6593d5a6af155e599403e697f498b290dc75a39ff0e3ab90b07de'
FIGURES = ['Figure1_Threshold_Sensitivity','Figure2_Network_Topology','Figure3_Algorithm_Benchmark','Figure4_Cross_Cohort_Modules','Figure5_Enrichment_And_Hubs','Figure6_Differential_Rewiring']
LIMITS = [
 'Actual-data figure visual inspection remains pending.',
 'Discovery technical effects unknown; validation adjustment variants share the same patients and are sensitivity analyses only.',
 'Variability-selected 1,000 common genes; not transcriptome-wide. Earlier probe identity/sequence review and raw-data reconstruction limitations remain.',
 'Fixed r=0.50, density=2%, signed WGCNA beta=10 (sensitivity 8/13), module and hub size/rank criteria are exploratory, not optimized or inferential.',
 'No edge-level significance, formal module/hub preservation significance, or multiplicity-controlled differential correlation significance. Module overlap ORA and paired bootstrap intervals are exploratory; bootstrap intervals pointwise.',
 'Functional enrichment is not pathway activity, independent functional replication, or causal evidence. Hub candidates are not clinically validated biomarkers.',
 'Historical A-CLA is the checksum-verified Louvain-initialized epsilon-greedy implementation, not a weighted or signed extension or explicit multi-action probability-vector implementation. Zero improvement applies only to tested settings.',
 'Weighted and binary modularity are distinct objectives; WGCNA module membership is complementary, not ranked by graph modularity.',
 'Archive contains Phase 4 cached outputs and scripts, not earlier-phase source bytes; preserve external prerequisite files with their recorded hashes. No raw-data rerun or visual inspection performed here.'
]

def check(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))

def write_csv(p, fields, data):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)

def load(p): return json.loads(p.read_text(encoding='utf-8-sig'))

def flag(s): return str(s).strip().lower() in ('true','1','yes')

def archive_files(target, members):
    # members: {archive-relative path: (local file, expected SHA256)}
    temp=target.with_suffix('.tmp')
    try:
        with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5,allowZip64=True) as z:
            for name,(p,digest) in sorted(members.items()): z.write(p,name)
        with zipfile.ZipFile(temp) as z:
            check(len(z.namelist())==len(members) and set(z.namelist())==set(members),'ZIP inventory mismatch')
            check(z.testzip() is None,'ZIP CRC failure')
            for name,(_,digest) in members.items():
                with z.open(name) as f: actual=hashlib.file_digest(f,'sha256').hexdigest()
                check(actual==digest,f'Archive hash mismatch: {name}')
        temp.replace(target)
    finally:
        if temp.exists(): temp.unlink()

def main():
    print('STEP 46 - FINAL PHASE 4 QC AND REPRODUCIBILITY ARCHIVE')
    OUT.mkdir(parents=True,exist_ok=True)
    reports={s:load(R/f'Step{s}'/f'Step{s}_Report.json') for s in STEPS}
    expected={
      '32C':{'selected':1000,'discovery_pairs':60,'validation_pairs':57},
      '33B':{'correlation_matrices':16,'unique_pairs_per_matrix':499500},
      '35':{'settings_tested':160,'feasible_settings':160,'comparisons':360},
      '36':{'topology_rows':32,'edge_files':32},'37B':{'fit_rows':240,'common_discovery_candidate_powers':[]},
      '37C':{'runs':16,'primary_power':10},'38':{'runs':80},
      '39A':{'graphs_verified':8,'pilot_seed_cases':4,'source_sha256':SOURCE_SHA},
      '39B':{'runs':120,'acla_runs':40,'improved_acla_runs':0,'source_sha256':SOURCE_SHA},
      '40':{'cached_runs_verified':200,'acla_improvements':0},
      '41':{'overlap_tests':748,'global_significant_pairs':46,'focus_modules':34},
      '42':{'tests':47328,'global_significant_tests':337,'modules_global_significant':29},
      '43':{'robust_hub_memberships':150,'unique_robust_gene_symbols':91,'unique_condition_gene_hubs':102},
      '44':{'bootstrap_valid':1000,'modules_all_variant_direction':27,'modules_pointwise_ci_direction':18,'edges_all_variant_direction':157,'edges_pointwise_ci_direction':77},
      '45':{'png':6,'pdf':6,'tables':10,'visual_review':'PENDING'}}
    for s,fields in expected.items():
        for k,v in fields.items(): check(reports[s].get(k)==v,f'Step{s} report mismatch: {k}: {reports[s].get(k)!r} != {v!r}')
    print('PASS: all 17 step reports present; key report metrics verified')
    # Check every historical manifest, with explicit distinction between project- and phase-relative paths.
    checked={}; manifest_rows=[]; external={}
    def verify(path, expected_hash, origin):
        p=path.resolve(); check(p.is_relative_to(PROJECT.resolve()),f'Path outside project: {p}')
        check(p.is_file(),f'Missing historical input/output: {p}')
        digest=checked.get(p)
        if digest is None: digest=sha(p); checked[p]=digest
        check(digest.lower()==expected_hash.lower(),f'Hash mismatch: {p} ({origin})')
        manifest_rows.append({'Manifest':origin,'Project_Path':p.relative_to(PROJECT).as_posix(),'SHA256':digest})
        if not p.is_relative_to(PHASE.resolve()): external[p]=('HISTORICAL_HASH_VERIFIED',digest)
    for s in STEPS:
        base=PROJECT if s in ('42','43','44') else PHASE
        for m in sorted((R/f'Step{s}').glob('*Manifest.csv')):
            if 'SHA256' not in m.name and m.name not in ('Step33B_Input_Manifest.csv','Step34_Input_Manifest.csv'): continue
            data=rows(m);check(bool(data),f'Empty manifest: {m}')
            for item in data:
                key='Path' if 'Path' in item else 'File'
                verify(base/item[key],item['SHA256'],m.relative_to(PHASE).as_posix())
    for name,digest in reports['32C']['source_sha256'].items(): verify(PROJECT/name,digest,'Step32C_Report.json/source_sha256')
    original=PHASE/'Scripts'/reports['39A']['source'];verify(original,SOURCE_SHA,'Historical A-CLA source')
    # Step33A did not hash its validation metadata at execution: record current hash without claiming historical equivalence.
    meta=PROJECT/'phase 2/step-19/Step19/Step19B2_Full_GEO_Metadata.csv'
    check(meta.is_file(),'Missing original validation metadata')
    if meta.resolve() not in external: external[meta.resolve()]=('CURRENT_HASH_ONLY',sha(meta))
    print(f'PASS: {len(manifest_rows)} historical hash references; {len(checked)} unique files')
    # Verify core inventories from actual cached artifacts.
    def table(s,name): return rows(R/f'Step{s}'/f'Step{s}_{name}.csv')
    check(len(list((R/'Step33B').glob('*.npz')))==8,'Missing correlation archives')
    check(len(list((R/'Step36'/'Networks').glob('*_Edges.csv.gz')))==32,'Missing topology networks')
    check(len(table('38','All_80_Runs'))==80 and len(table('39B','All_120_Runs'))==120,'Run inventory mismatch')
    a=table('40','ACLA_Initialization_Audit');check(len(a)==40 and all(not flag(x['Improved']) and abs(float(x['Delta_Q']))<1e-10 and abs(float(x['ARI'])-1)<1e-10 for x in a),'A-CLA initialization audit mismatch')
    mods=[x for x in table('41','Integrated_Module_Evidence') if flag(x['Focus_Discovery'])]
    check(len(mods)==34 and sum(flag(x['Any_Global_FDR_Significant']) for x in mods)==33 and all(flag(x['Positive_Validation_Coherence']) for x in mods),'Module evidence mismatch')
    check(len(table('42','All_ORA_Tests'))==47328 and len(table('42','Global_Significant_Pathways'))==337,'Enrichment inventory mismatch')
    hubs=table('43','Unique_Robust_Hubs_By_Condition');check(len(hubs)==102 and len({x['Gene_Symbol'] for x in hubs})==91,'Hub inventory mismatch')
    for name,n,nagree,nci in [('Fixed_Module_Differential_Coexpression',34,27,18),('Top200_Discovery_Differential_Edges',200,157,77)]:
        t=table('44',name);check(len(t)==n and sum(flag(x['Direction_Agrees_All_Validation_Variants']) for x in t)==nagree and sum(flag(x['Validation_Pointwise_CI_Excludes_Zero_Same_Direction']) for x in t)==nci,'Rewiring inventory mismatch')
    figs=R/'Step45'/'Figures'
    for name in FIGURES:
        with (figs/(name+'.png')).open('rb') as f: check(f.read(8)==b'\x89PNG\r\n\x1a\n',f'Invalid PNG: {name}')
        with (figs/(name+'.pdf')).open('rb') as f: check(f.read(5)==b'%PDF-',f'Invalid PDF: {name}')
    check(len(list(figs.glob('*.png')))==6 and len(list(figs.glob('*.pdf')))==6 and len(list((R/'Step45'/'Tables').glob('*.csv')))==10,'Figure/table count mismatch')
    print('PASS: cached key results and 6 PNG + 6 PDF + 10 table inventories (visual review not performed)')
    write_csv(OUT/'Step46_Historical_Hash_Audit.csv',['Manifest','Project_Path','SHA256'],manifest_rows)
    ext=[{'Project_Path':p.relative_to(PROJECT).as_posix(),'SHA256':h,'Verification':v,'Bytes':p.stat().st_size} for p,(v,h) in sorted(external.items())]
    write_csv(OUT/'Step46_External_Prerequisites.csv',['Project_Path','SHA256','Verification','Bytes'],ext)
    packages={}
    for n in ('numpy','pandas','scipy','networkx','igraph','scikit-learn','python-louvain','matplotlib','Pillow'):
        try: packages[n]=md.version(n)
        except md.PackageNotFoundError: packages[n]='NOT_INSTALLED_AT_QC'
    (OUT/'Step46_Environment.json').write_text(json.dumps({'python':sys.version,'platform':platform.platform(),'packages_at_qc':packages,'R_session_info':'Results/Step37C/Step37C_R_Session_Info.txt'},indent=2),encoding='utf-8')
    synthesis=(R/'Step45'/'Step45_Scientific_Synthesis.md').read_text(encoding='utf-8')
    report='# Phase 4 final report — GSE19804 / GSE32863\n\n'+synthesis+'\n## Final QC and scope\n\n- Steps 32–46: computational workflow complete subject to this QC and ZIP verification.\n- Weighted Leiden (2% density) is primary; WGCNA beta 10 complementary.\n- All historical manifests and key cached results checked; no statistical reruns.\n- Phase 4 archive retains earlier-step reports, code, figures, outputs and original A-CLA. Earlier-phase inputs remain separate; consult the prerequisite manifest.\n\n## Outstanding limitations\n\n'+'\n'.join('- '+s for s in LIMITS)+'\n'
    (OUT/'Step46_Phase4_Final_Report.md').write_text(report,encoding='utf-8')
    # Preserve scripts and results, including checkpoint records, but omit duplicate source downloads and caches.
    files=[]
    for s in STEPS:
        matches=list((PHASE/'Scripts').glob(f'Step{s}_*.py'));check(len(matches)==1,f'Expected one Step{s} Python script, found {len(matches)}');files.extend(matches)
        files.extend(p for p in (R/f'Step{s}').rglob('*') if p.is_file() and '__pycache__' not in p.parts and not p.name.endswith('.tmp'))
    files.extend([original,Path(__file__).resolve()]); files.extend(OUT/n for n in ['Step46_Historical_Hash_Audit.csv','Step46_External_Prerequisites.csv','Step46_Environment.json','Step46_Phase4_Final_Report.md'])
    files=sorted(set(p.resolve() for p in files))
    records=[{'Path':p.relative_to(PHASE).as_posix(),'Bytes':p.stat().st_size,'SHA256':sha(p)} for p in files]
    mf=OUT/'Step46_Archive_Manifest.csv';write_csv(mf,['Path','Bytes','SHA256'],records)
    members={r['Path']:(PHASE/r['Path'],r['SHA256']) for r in records};members[mf.relative_to(PHASE).as_posix()]=(mf,sha(mf))
    target=OUT/'Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip'
    print(f'Creating and verifying ZIP: {len(members)} entries')
    archive_files(target,members)
    digest=sha(target); (OUT/'Step46_Archive_SHA256.txt').write_text(f'{digest}  {target.name}\n',encoding='utf-8')
    final={'status':'COMPUTATIONAL_QC_PASS','timestamp_utc':datetime.now(timezone.utc).isoformat(),'historical_hash_references':len(manifest_rows),'unique_historical_files':len(checked),'external_prerequisites':len(ext),'archive_entries':len(members),'archive_bytes':target.stat().st_size,'archive_sha256':digest,'archive_crc_and_member_hashes':'PASS','visual_review':'PENDING','publication_ready':False,'limitations':LIMITS}
    (OUT/'Step46_Report.json').write_text(json.dumps(final,indent=2),encoding='utf-8')
    print('\n=== FINAL STEP 46 REPORT ===')
    print(f'Computational QC: PASS | historical hash references: {len(manifest_rows)} | external prerequisites: {len(ext)}')
    print(f'Archive entries: {len(members)} | size: {target.stat().st_size/1024**2:.2f} MiB')
    print('ZIP CRC and all member SHA256 checks: PASS');print('Archive SHA256:',digest)
    print('Actual-data figure visual review: PENDING | publication readiness: NOT ESTABLISHED')
    print('Archive:',target);print('STEP 46 COMPLETED - PHASE 4 COMPUTATIONAL WORKFLOW COMPLETE')

if __name__=='__main__': main()
