"""Read-only inventory of prior reports and archives, not scientific validation."""
from pathlib import Path
import csv, json, hashlib, re
from collections import Counter
from datetime import datetime, timezone

PHASE = Path(__file__).resolve().parent.parent
PROJECT = PHASE.parent
assert PHASE.name.lower() == 'phase 10', 'Place script in phase 10/Scripts'
OUT = PHASE / 'Results' / 'Step82' / ('Run_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'))

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def write_csv(p, rows, fields):
    with p.open('w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    print('STEP 82 - EXISTING PROJECT INVENTORY (NO NEW BIOLOGICAL ANALYSIS)', flush=True)
    OUT.mkdir(parents=True, exist_ok=False)
    reports=[]; archives=[]; errors=[]; contents=[]
    phases=sorted((p for p in PROJECT.iterdir() if p.is_dir() and re.fullmatch(r'phase\s*[1-8]',p.name,re.I)),key=lambda p:int(re.search(r'\d+',p.name)[0]))
    for phase in phases:
        print('Inspecting:',phase.name,flush=True)
        for p in sorted(phase.rglob('*')):
            if not p.is_file(): continue
            rel=p.relative_to(PROJECT).as_posix()
            if p.suffix.lower()=='.zip':
                archives.append(dict(Phase=phase.name,Path=rel,Bytes=p.stat().st_size))
            if p.suffix.lower()!='.json' or 'report' not in p.stem.lower(): continue
            try:
                raw=p.read_bytes(); obj=json.loads(raw.decode('utf-8-sig'))
                if not isinstance(obj,dict): raise ValueError('Report not a JSON object')
                digest=hashlib.sha256(raw).hexdigest()
                reports.append(dict(Phase=phase.name,Path=rel,Bytes=len(raw),SHA256=digest,Status=str(obj.get('status',obj.get('Status','NOT_RECORDED')))))
                contents.append(dict(path=rel,sha256=digest,report=obj))
            except (OSError,ValueError,UnicodeError) as e:
                errors.append(dict(Path=rel,Error=str(e)))
    write_csv(OUT/'Step82_Report_Inventory.csv',reports,['Phase','Path','Bytes','SHA256','Status'])
    write_csv(OUT/'Step82_Archive_Inventory.csv',archives,['Phase','Path','Bytes'])
    write_csv(OUT/'Step82_Read_Errors.csv',errors,['Path','Error'])
    (OUT/'Step82_Cached_Report_Contents.json').write_text(json.dumps(contents,indent=2,ensure_ascii=False),encoding='utf-8')
    summary={'phase_folders_found':[p.name for p in phases],'report_files_read':len(reports),'reports_by_phase':dict(Counter(r['Phase'] for r in reports)),'archive_files_listed':len(archives),'read_errors':len(errors),'new_analyses':0,'archive_contents_inspected':False}
    result={'status':'INVENTORY_ONLY' if reports and not errors else 'REVIEW_REQUIRED','summary':summary,'output_hashes':{p.name:sha(p) for p in OUT.iterdir() if p.is_file()},'limitations':['Reports are cached outputs; their claims and referenced hashes have not been independently verified.','Archives were listed, not opened or hashed. Missing phase folders are not proof of missing analysis.','Multiple runs are retained; successful final runs must be identified before scientific adjudication.']}
    (OUT/'Step82_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('\n=== STEP 82 INVENTORY REPORT ==='); print(json.dumps(summary,indent=2)); print('Status:',result['status']); print('Output:',OUT); print('NEXT: SCIENTIFIC GAP AUDIT OF CACHED REPORTS')

if __name__=='__main__': main()
