"""Copy byte-identical recovered archives to a separate working directory (no overwrites)."""
from pathlib import Path
import argparse, csv,hashlib,shutil
root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--local-only',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
with (root/'manifests/archive_inventory.csv').open(newline='',encoding='utf-8') as f:
 for r in csv.DictReader(f):
  s=(root if r['Location']=='REPOSITORY' else a.local_only)/r['Relative_path'];t=a.out/r['Archive']
  if not s.is_file():raise FileNotFoundError(s)
  if hashlib.sha256(s.read_bytes()).hexdigest()!=r['SHA256']:raise RuntimeError(f'Archive changed: {s}')
  if t.exists() and hashlib.sha256(t.read_bytes()).hexdigest()!=r['SHA256']:raise RuntimeError(f'Refusing to overwrite {t}')
  if not t.exists():shutil.copy2(s,t)
shutil.copy2(root/'protocols/Step83_Statistical_Protocol_v1.md',a.out/'Step83_Statistical_Protocol_v1.md')
print('PASS: exact recovered archives staged')
