"""Verify packaged file integrity and recompute key summary counts from archived edge outputs; not raw-data inference."""
from pathlib import Path
import hashlib,csv,math,sys
root=Path(__file__).resolve().parents[1]
def rows(p):
 with (root/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def require(c,msg):
 if not c:raise RuntimeError(msg)
manifest=rows('manifests/SHA256SUMS.csv')
for r in manifest:
 p=root/r['Path'];require(p.is_file(),f'Missing {p}');require(hashlib.sha256(p.read_bytes()).hexdigest()==r['SHA256'],f'Hash mismatch {p}')
print(f'PASS: {len(manifest)} packaged files match SHA-256')
e=rows('results/by_step/97/Step97_Integrated_Edge_Evidence.csv')
require(len(e)==200 and len({r['Discovery_Rank'] for r in e})==200,'Frozen family')
require(sum(r['GSE40419_Direction_Status']=='AGREEMENT' for r in e)==179,'RNA direction')
for field,n in [('RNA_Confirmed',20),('RNA_Robust_All_Sensitivities',149),('Convergent_Descriptive_Context',23),('Confirmed_With_Convergent_Context',3)]:
 require(sum(r[field]=='1' for r in e)==n,field)
require(sum(r['Protein_Direction_Status']=='AGREEMENT' for r in e)==51,'Protein direction')
vals=[float(r['GSE40419_Aligned_Delta_R']) for r in e if r['GSE40419_Aligned_Delta_R']!='']
require(len(vals)==198 and math.isclose(sum(vals)/len(vals),0.4407109475330764,abs_tol=1e-12),'Global mean')
m=rows('results/by_step/90C2/Step90C2_Module_Summary.csv');require(len(m)==34 and sum(str(r['Both_Reject']).lower() in ('true','1') for r in m)==29,'Module preservation')
s=rows('results/by_step/94E/Step94E_Fresh_Simulation_Overall.csv');f={r['Method']:float(r['F1']) for r in s};require(f['REPRODUCIBILITY_PENALIZED']<f['FISHER_FIXED_EFFECT_RANK'],'Negative benchmark')
print('PASS: selected RNA, module, protein, convergence and benchmark result-table checks')
print('Scope: archived outputs only; not an independent analysis of expression matrices.')
