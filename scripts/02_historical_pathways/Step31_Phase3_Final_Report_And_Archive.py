#!/usr/bin/env python3
"""Step 31: final Phase 3 report and portable archive. Python standard library only.
Place in phase 3/Scripts. Read-only prior analysis; no new tests or gene mappings.
Archives Phase 3 scripts/results and the direct Phase 2 input dependencies, not raw GEO or prior ZIPs.
"""
from __future__ import annotations
import csv, hashlib, html, json, math, sys, zipfile, platform
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
P2 = PROJECT / 'phase 2' / 'step-19'
RES = ROOT / 'Results'
OUT = RES / 'Step31'

def require_file(path: Path) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty required input: {path}")


def read_csv(path: Path) -> list[dict[str, str]]:
    require_file(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def is_true(value: str | bool | None) -> bool:
    return str(value).strip().lower() in ("true", "1", "yes", "y", "t")


def is_empty(value: str | None) -> bool:
    return value is None or str(value).strip() in ("", "nan", "NaN", "None")


def nonempty_float(value: str | None, label: str) -> float:
    if is_empty(value):
        raise ValueError(f"Missing numeric value: {label}")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"Non-finite numeric value: {label}")
    return out


def spearman_coefficient(xs: list[float], ys: list[float]) -> float:
    """Spearman rho with average ranks for ties; no third-party dependency."""
    if len(xs) != len(ys) or len(xs) < 3:
        raise ValueError("At least 3 paired values are required")

    def rank(values):
        indices = sorted(range(len(values)), key=lambda i: values[i])
        result = [0.0] * len(values)
        k = 0
        while k < len(indices):
            end = k + 1
            while end < len(indices) and values[indices[end]] == values[indices[k]]:
                end += 1
            mean_rank = ((k + 1) + end) / 2.0
            for pos in indices[k:end]:
                result[pos] = mean_rank
            k = end
        return result

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    numerator = sum((x - mx) * (y - my) for x, y in zip(rx, ry))
    xx = sum((x - mx) ** 2 for x in rx)
    yy = sum((y - my) ** 2 for y in ry)
    if xx == 0 or yy == 0:
        raise ValueError("Cannot correlate constant fold-change values")
    return numerator / math.sqrt(xx * yy)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def check(cond: bool, why: str) -> None:
    if not cond:
        raise AssertionError(f"FINAL REPORT QC FAILED: {why}")
    print("PASS:", why)


# --- Word generator: a minimal, standards-compliant DOCX using stdlib only. ---
# The DOCX contains live, selectable text and tables; figures remain separate
# vector PDF and 320-DPI PNG assets in the archive.
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
XMLNS = "http://www.w3.org/XML/1998/namespace"
ET.register_namespace("w", W)


def q(name: str) -> str:
    return f"{{{W}}}{name}"


def sub(parent, tag: str, **attrs):
    return ET.SubElement(parent, q(tag), {q(k): str(v) for k, v in attrs.items()})


def text_run(par, value: str, *, bold=False, color=None, size=20):
    run = sub(par, "r")
    props = sub(run, "rPr")
    if bold:
        sub(props, "b")
    if color:
        sub(props, "color", val=color)
    sub(props, "sz", val=str(size))
    t = sub(run, "t")
    t.set(f"{{{XMLNS}}}space", "preserve")
    t.text = str(value)
    return run


def docx_par(parent, content: str, style="Normal", *, page_break=False):
    p = sub(parent, "p")
    props = sub(p, "pPr")
    sub(props, "pStyle", val=style)
    if page_break:
        sub(props, "pageBreakBefore")
    run = sub(p, "r")
    t = sub(run, "t")
    t.set(f"{{{XMLNS}}}space", "preserve")
    t.text = content
    return p


def docx_table(body, headers: list[str], rows: list[list[str]]):
    tab = sub(body, "tbl")
    pr = sub(tab, "tblPr")
    sub(pr, "tblW", w="0", type="auto")
    borders = sub(pr, "tblBorders")
    for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
        sub(borders, side, val="single", sz="4", color="DDE5EE")
    sub(pr, "tblCellMar")
    grid = sub(tab, "tblGrid")
    for _ in headers:
        sub(grid, "gridCol", w=str(9400 // len(headers)))
    for i, values in enumerate([headers] + rows):
        tr = sub(tab, "tr")
        if i == 0:
            trpr = sub(tr, "trPr")
            sub(trpr, "tblHeader", val="true")
        for item in values:
            tc = sub(tr, "tc")
            tcpr = sub(tc, "tcPr")
            shd = sub(tcpr, "shd", val="clear", fill=("18354C" if i == 0 else ("F2F6F9" if i % 2 == 0 else "FFFFFF")))
            p = sub(tc, "p")
            ppr = sub(p, "pPr")
            sub(ppr, "spacing", after="50")
            text_run(p, str(item), bold=(i == 0), color=("FFFFFF" if i == 0 else "263645"), size=17)
    docx_par(body, "", "Normal")


def make_styles_xml() -> bytes:
    styles = ET.Element(q("styles"))
    definitions = [
        ("Normal", "Normal", 20, "263645", "0", "110", False),
        ("Title", "Title", 37, "17364A", "0", "160", True),
        ("Subtitle", "Subtitle", 21, "537082", "0", "175", False),
        ("Heading1", "Heading 1", 27, "176080", "280", "130", True),
        ("Heading2", "Heading 2", 22, "176080", "200", "100", True),
        ("Note", "Note", 18, "51616D", "50", "90", False),
    ]
    for sid, display, font_size, color, before, after, bold in definitions:
        style = sub(styles, "style", type="paragraph", styleId=sid)
        sub(style, "name", val=display)
        if sid == "Normal":
            sub(style, "default", val="1")
        ppr = sub(style, "pPr")
        sub(ppr, "spacing", before=before, after=after, line="285", lineRule="auto")
        if sid.startswith("Heading"):
            sub(ppr, "keepNext")
        rpr = sub(style, "rPr")
        sub(rpr, "rFonts", ascii="Calibri", hAnsi="Calibri", eastAsia="Calibri")
        sub(rpr, "sz", val=str(font_size))
        sub(rpr, "color", val=color)
        if bold:
            sub(rpr, "b")
    return ET.tostring(styles, encoding="utf-8", xml_declaration=True)


def make_docx(path: Path, blocks: list[dict]) -> None:
    doc = ET.Element(q("document"))
    body = sub(doc, "body")
    for block in blocks:
        kind = block["type"]
        if kind == "title":
            docx_par(body, block["text"], "Title")
        elif kind == "subtitle":
            docx_par(body, block["text"], "Subtitle")
        elif kind == "h1":
            docx_par(body, block["text"], "Heading1", page_break=block.get("page_break", False))
        elif kind == "h2":
            docx_par(body, block["text"], "Heading2")
        elif kind == "paragraph":
            docx_par(body, block["text"], "Normal")
        elif kind == "note":
            docx_par(body, block["text"], "Note")
        elif kind == "bullet":
            docx_par(body, "•  " + block["text"], "Normal")
        elif kind == "table":
            docx_table(body, block["headers"], block["rows"])
        else:
            raise ValueError(f"Unexpected report element: {kind}")
    sect = sub(body, "sectPr")
    # A4 page (twips) with comfortable academic margins.
    sub(sect, "pgSz", w="11906", h="16838")
    sub(sect, "pgMar", top="1134", right="1210", bottom="1134", left="1210", header="568", footer="568", gutter="0")
    document_xml = ET.tostring(doc, encoding="utf-8", xml_declaration=True)
    content_types = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>'''
    rels = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>
<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>
</Relationships>'''
    doc_rels = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>'''
    core = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:dcmitype="http://purl.org/dc/dcmitype/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
<dc:title>Phase 3 Independent Pathway Validation - Research Report</dc:title>
<dc:creator>Phase 3 reproducible analysis pipeline</dc:creator>
</cp:coreProperties>'''
    app = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">
<Application>Python reproducibility pipeline</Application>
</Properties>'''
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", content_types)
        z.writestr("_rels/.rels", rels)
        z.writestr("word/document.xml", document_xml)
        z.writestr("word/styles.xml", make_styles_xml())
        z.writestr("word/_rels/document.xml.rels", doc_rels)
        z.writestr("docProps/core.xml", core)
        z.writestr("docProps/app.xml", app)
    # Basic structure verification; visual proofing remains a manual step locally.
    with zipfile.ZipFile(path, "r") as z:
        check(z.testzip() is None, "Word report DOCX package integrity")


def md_escape(value) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ")


def report_markdown(blocks: list[dict]) -> str:
    lines = []
    for b in blocks:
        t = b["type"]
        if t == "title":
            lines.extend(["# " + b["text"], ""])
        elif t == "subtitle":
            lines.extend(["*" + b["text"] + "*", ""])
        elif t in ("h1", "h2"):
            lines.extend([("## " if t == "h1" else "### ") + b["text"], ""])
        elif t == "paragraph" or t == "note":
            lines.extend([b["text"], ""])
        elif t == "bullet":
            lines.append("- " + b["text"])
        elif t == "table":
            headers = b["headers"]
            lines.append("| " + " | ".join(md_escape(x) for x in headers) + " |")
            lines.append("| " + " | ".join("---" for _ in headers) + " |")
            for row in b["rows"]:
                lines.append("| " + " | ".join(md_escape(x) for x in row) + " |")
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def report_html(blocks: list[dict]) -> str:
    chunks = ["<!doctype html><html lang='en'><head><meta charset='utf-8'>",
              "<title>Phase 3 Independent Pathway Validation</title>",
              "<style>@page{size:A4;margin:18mm}body{font-family:Calibri,Arial,sans-serif;max-width:900px;margin:32px auto;color:#263645;line-height:1.55}h1{font-size:30px;color:#18354c}h2{font-size:22px;color:#176080;margin-top:27px}h3{font-size:17px;color:#176080}table{border-collapse:collapse;width:100%;margin:12px 0 20px;font-size:13px}th{background:#18354c;color:white;text-align:left}th,td{border:1px solid #dfe7ee;padding:8px}tr:nth-child(even){background:#f2f6f9}.subtitle{color:#607485;font-size:18px}.note{font-size:13px;color:#546879}li{margin:5px 0}</style></head><body>"]
    ul = False
    for b in blocks:
        t = b["type"]
        if t != "bullet" and ul:
            chunks.append("</ul>")
            ul = False
        if t in ("title", "h1", "h2"):
            tag = "h1" if t == "title" else ("h2" if t == "h1" else "h3")
            chunks.append(f"<{tag}>{html.escape(b['text'])}</{tag}>")
        elif t in ("subtitle", "note", "paragraph"):
            css = " class='subtitle'" if t == "subtitle" else (" class='note'" if t == "note" else "")
            chunks.append(f"<p{css}>{html.escape(b['text'])}</p>")
        elif t == "bullet":
            if not ul:
                chunks.append("<ul>")
                ul = True
            chunks.append(f"<li>{html.escape(b['text'])}</li>")
        elif t == "table":
            chunks.append("<table><thead><tr>" + "".join(f"<th>{html.escape(str(x))}</th>" for x in b["headers"]) + "</tr></thead><tbody>")
            for row in b["rows"]:
                chunks.append("<tr>" + "".join(f"<td>{html.escape(str(x))}</td>" for x in row) + "</tr>")
            chunks.append("</tbody></table>")
    if ul:
        chunks.append("</ul>")
    chunks.append("</body></html>")
    return "\n".join(chunks)


def add(blocks, kind, text=None, **options):
    blocks.append({"type": kind, **({"text": text} if text is not None else {}), **options})



# All direct dependencies of the executed Phase 3 scripts.
DEPENDENCIES = [
    'Step20/Step20A2_Chip_Adjusted_Limma.csv',
    'Step20/Reference/hgnc_complete_set.txt',
    'Step20/Step21_Pathway_Support_Summary.csv',
    'Step20/Step21_Five_Themes_By_Direction.csv',
    'Step24/Step24_39_Unresolved_Manual_Review.csv',
    'Step20/Step22_All_84_Unmatched_Gene_Audit.csv',
    'Step20/Step22_Candidate_Probe_Evidence_REVIEW_ONLY.csv',
    'Step19/Step19B5_Final_Probe_Mapping_Decisions.csv',
    'Step20/Step20A2_Primary_vs_Adjusted.csv',
    'Step20/Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv',
]
SCRIPTS = [
    'Step26A_Independent_GSE32863_Pathway_Enrichment_FIXED.py',
    'Step27_Cross_Cohort_Pathway_Comparison.py',
    'Step28_39_Unresolved_Gene_Candidate_Triage.py',
    'Step29_Reproducible_Gene_Pathway_Prioritization.py',
    'Step30_Phase3_Scientific_Synthesis_And_Figures.py',
]
TIERS = ['A_EXACT_SYMBOL_STRONG','B_EXACT_SYMBOL_FDR_ONLY','C_HISTORICAL_SYMBOL_STRONG__PROVISIONAL','D_HISTORICAL_SYMBOL_FDR_ONLY__PROVISIONAL']
STATUS = 'EXACT_NAME_SAME_DIRECTION_SIGNIFICANT'


def load_json(p):
    require_file(p)
    return json.loads(p.read_text(encoding='utf-8-sig'))


def main():
    print('='*76+'\nSTEP 31 — FINAL PHASE 3 REPORT AND REPRODUCIBILITY ARCHIVE\n'+'='*76)
    print('Read-only inputs | No statistical reruns | No automatic gene recovery')
    s26, s27, s28, s29, s30 = (RES / n for n in ('Step26A','Step27','Step28','Step29','Step30'))
    r30 = load_json(s30/'Step30_Report.json')
    r26 = load_json(s26/'Step26A_Report.json')
    print('\n=== STEP 1: VERIFY SOURCE FILES AND EXISTING MANIFESTS ===')
    deps = [P2 / x for x in DEPENDENCIES]
    for p in deps + [ROOT/'Scripts'/x for x in SCRIPTS]: require_file(p)
    for row in read_csv(s30/'Step30_Input_SHA256_Manifest.csv'):
        p = ROOT / row['Path']; require_file(p)
        check(sha256(p)==row['SHA256'], 'Step30 input hash: '+p.name)
    check(sha256(deps[0])==r26['Input_SHA256'],'Adjusted limma SHA256 agrees with Step26A')
    check(sha256(deps[1])==r26['HGNC_SHA256'],'HGNC SHA256 agrees with Step26A')
    libmanifest = read_csv(s26/'Step26A_Gene_Set_Manifest.csv')
    check(len(libmanifest)==3, 'Three cached gene-set library snapshots')
    for row in libmanifest:
        # Manifest stores Windows absolute paths; use only the basename portably.
        name = row['Local_File'].replace('\\','/').rsplit('/',1)[-1]
        p=s26/'GeneSet_Libraries'/name; require_file(p)
        check(sha256(p)==row['SHA256'], 'Gene-set library SHA256: '+name)
    print('\n=== STEP 2: RECOMPUTE FINAL COUNTS ===')
    integrated=read_csv(deps[-1]); check(len(integrated)==778 and len({r['Gene_Symbol'] for r in integrated})==778,'778 unique discovery genes')
    matched=[r for r in integrated if r['Match_Type']!='UNMATCHED']
    check(len(matched)==694 and len({r['Validation_Gene_Symbol'] for r in matched})==694,'694 unique validation matches')
    def rep(r):
        d=float(r['Discovery_logFC']); p=float(r['Primary_logFC']); a=float(r['Adjusted_logFC'])
        fp=float(r['Primary_FDR']); fa=float(r['Adjusted_FDR'])
        check_numeric=all(math.isfinite(x) for x in (d,p,a,fp,fa)) and 0<=fp<=1 and 0<=fa<=1
        if not check_numeric: raise ValueError('Invalid effects/FDR: '+r['Gene_Symbol'])
        return d*p>0 and d*a>0 and fp<.05 and fa<.05
    replicated=[r for r in matched if rep(r)]
    check(all(rep(r)==is_true(r['Replicated_Both_Models']) for r in matched),'Replication flags independently recomputed')
    exact=[r for r in replicated if r['Match_Type']=='EXACT_SYMBOL']
    strong=[r for r in replicated if min(abs(float(r['Primary_logFC'])),abs(float(r['Adjusted_logFC'])))>=1]
    check((len(replicated),len(exact),len(strong))==(640,591,349),'640 replications: 591 exact, 49 historical; 349 strong')
    rho=spearman_coefficient([float(r['Discovery_logFC']) for r in matched],[float(r['Adjusted_logFC']) for r in matched])
    check(abs(rho-.76716)<.00001,'Spearman rho reproduced: '+f'{rho:.6f}')
    genes=read_csv(s29/'Step29_All_640_Replicated_Gene_Priorities.csv')
    check(len(genes)==640 and {r['Gene_Symbol'] for r in genes}=={r['Gene_Symbol'] for r in replicated},'Step29 priority genes agree with integrated results')
    tc=Counter(r['Priority_Tier'] for r in genes)
    check([tc[t] for t in TIERS]==[327,264,22,27] and dict(tc)==r30['Tier_counts'],'Evidence tiers agree with Step30')
    ora=read_csv(s26/'Step26A_All_ORA_Tests.csv')
    sig=[r for r in ora if float(r['BH_FDR'])<.05 and int(float(r['Overlap_k']))>=3]
    check(len(ora)==10668 and len(sig)==832 and all(is_true(r['Significant'])==(float(r['BH_FDR'])<.05 and int(float(r['Overlap_k']))>=3) for r in ora),'10,668 ORA tests; 832 significant flags recomputed')
    counts=Counter((r['Library'],r['Direction']) for r in sig)
    summaries=read_csv(s26/'Step26A_Enrichment_Summary.csv')
    tested=Counter((r['Library'],r['Direction']) for r in ora)
    check(len(summaries)==6 and all(tested[(r['Library'],r['Direction'])]==int(r['Tested_Terms']) and counts[(r['Library'],r['Direction'])]==int(r['BH_FDR_Significant_Terms']) for r in summaries),'Six ORA summary rows agree with full test table')
    pathways=read_csv(s27/'Step27_All_156_Discovery_Pathway_Comparisons.csv')
    pc=Counter(r['Comparison_Status'] for r in pathways)
    check(len(pathways)==156 and pc[STATUS]==87 and pc['EXACT_NAME_TESTED_NOT_SIGNIFICANT']==35 and pc['NO_EXACT_NAME_MATCH_IN_TESTED_LIBRARY']==34,'Pathway accounting: 87 concordant, 35 non-significant, 34 unmatched')
    themes=read_csv(s29/'Step29_Five_Theme_Evidence_Matrix.csv')
    ecm=read_csv(s29/'Step29_ECM_Independent_Keyword_Terms.csv')
    check(len(themes)==5 and len({r['Theme'] for r in themes})==5 and Counter(r['Direction'] for r in ecm)=={'UP':1,'DOWN':4},'Five themes; mixed ECM keyword evidence')
    unresolved=read_csv(s29/'Step29_39_Exploratory_Genes_EXCLUDED.csv')
    check(len(unresolved)==39 and not any(is_true(r['Included_In_Prioritized_640']) for r in unresolved) and sum(is_true(r['FDR_Replicated_Both_Models_Exploratory']) for r in unresolved)==34,'39 unresolved, 34 exploratory agreements excluded')
    expected={'Gene_replications_provisional':640,'Exact_symbol':591,'Historical_provisional':49,'Strong_provisional':349,'Independent_ORA_tests':10668,'Independent_ORA_significant':832,'Discovery_term_rows':156,'Exact_name_matched':122,'Same_direction_significant_exact_name':87,'ECM_keyword_up':1,'ECM_keyword_down':4,'Unresolved_excluded':39,'Exploratory_excluded':34,'New_replications_accepted':0,'New_tests_performed':False,'Visual_review':'PENDING'}
    check(all(r30[k]==v for k,v in expected.items()),'Step30 report agrees with final accounting; visual review pending')
    print('\n=== STEP 3: VERIFY FIGURE AND TABLE FILES ===')
    check(len(r30['Figures'])==6 and len(set(r30['Figures']))==6 and len(r30['Tables'])==7 and len(set(r30['Tables']))==7,'Six figure pairs and seven tables expected')
    for stem in r30['Figures']:
        for ext,magic in [('png',b'\x89PNG\r\n\x1a\n'),('pdf',b'%PDF-')]:
            p=s30/'Figures'/f'{stem}.{ext}'; require_file(p)
            with p.open('rb') as f: check(f.read(len(magic))==magic,'File signature: '+p.name)
    for stem in r30['Tables']: require_file(s30/'Tables'/f'{stem}.csv')
    print('NOTE: file signatures do not establish figure appearance or vector-only content.')
    print('\n=== STEP 4: GENERATE FINAL RESEARCH REPORTS ===')
    OUT.mkdir(parents=True,exist_ok=True)
    top=sorted([r for r in genes if r['Priority_Tier']==TIERS[0]],key=lambda r:int(r['Descriptive_Rank']))[:10]
    blocks=[]
    def a(kind,text=None,**kw): add(blocks,kind,text,**kw)
    def table(headers,rows): a('table',headers=headers,rows=[[str(v) for v in row] for row in rows])
    a('title','Independent pathway validation and scientific synthesis')
    a('subtitle','Phase 3 research report | GSE19804 discovery and GSE32863 validation | Steps 26–31')
    a('note','Computational workflow complete; publication review items remain open. Generated '+datetime.now(timezone.utc).date().isoformat()+'.')
    a('h1','1. Study objective and analytical design')
    a('paragraph','The discovery analysis used GSE19804 (60 matched tumor/normal pairs). GSE32863 provided an independent validation cohort (57 confirmed pairs; 24,868 gene-level measurements). Paired limma was used with a patient-adjusted primary model and a batch/beadchip-adjusted sensitivity model. Both validation models use the same patients.')
    a('paragraph','Phase 3 extended gene-level replication by performing independent direction-specific over-representation analysis (ORA), comparing pathway terms, triaging unresolved gene identifiers, and ranking the existing replicated genes.')
    a('h1','2. Gene-level evidence')
    table(['Metric','Result'],[['Original robust discovery genes',778],['Matched validation genes','694 / 778 (89.20%)'],['Exact-symbol replications',591],['Historical-symbol replications (provisional)',49],['Combined provisional replications','640 / 694 (92.22%); 82.26% of 778'],['Strong provisional replications',349],['Discovery–adjusted Spearman rho',f'{rho:.5f}'],['Unmatched / unresolved review candidates','84 / 39']])
    a('paragraph','Replication requires consistent tumor-versus-normal direction and FDR below 0.05 in both validation models. Strong replication additionally requires absolute validation log2 fold change of at least 1 in both models. Historical-symbol mappings have annotation support but no independent probe-sequence verification.')
    a('h1','3. Prioritized genes',page_break=True)
    table(['Evidence tier','Genes'],[['A: exact, strong',tc[TIERS[0]]],['B: exact, FDR-only',tc[TIERS[1]]],['C: historical, strong (provisional)',tc[TIERS[2]]],['D: historical, FDR-only (provisional)',tc[TIERS[3]]]])
    a('paragraph','The following Tier A genes are ranked descriptively by the minimum absolute log2 fold change across discovery, primary validation and adjusted validation estimates. This ranking does not establish diagnostic or prognostic performance.')
    table(['Gene','Discovery log2FC','Adjusted log2FC','Adjusted FDR'],[[r['Gene_Symbol'],f"{float(r['Discovery_logFC']):.3f}",f"{float(r['Adjusted_logFC']):.3f}",f"{float(r['Adjusted_FDR']):.2e}"] for r in top])
    a('h1','4. Independent pathway enrichment')
    a('paragraph','ORA used all eligible validation genes rather than the discovery signature. Of 24,868 assayed genes, 16,841 were uniquely mapped to approved HGNC symbols using approved or unique previous symbols. Direction-specific FDR-significant lists were tested against each library’s measured, annotated background. One-sided hypergeometric tests used BH correction separately per library and direction; reported terms also required at least three overlapping genes.')
    table(['Library','UP significant','DOWN significant'],[[name,counts[(name,'UP')],counts[(name,'DOWN')]] for name in sorted({r['Library'] for r in ora})])
    a('note','832 significant term-direction tests out of 10,668. Terms can overlap, and these counts are not counts of independent biological mechanisms.')
    a('h1','5. Cross-cohort pathway and theme evidence',page_break=True)
    a('paragraph','87 of 122 exact-name comparable discovery pathway rows (71.31%) were significant in the same direction. 35 were tested but not significant, and 34 of the 156 original terms had no exact-name match. Library releases can differ in gene-set membership; exact-name matching alone cannot establish identical pathways.')
    table(['Theme','Expected','Expected terms','Opposite terms'],[[r['Theme'],r['Discovery_Expected_Direction'],r['Validation_Significant_Keyword_Classified_Terms_Expected_Direction'],r['Validation_Significant_Keyword_Classified_Terms_Opposite_Direction']] for r in themes])
    a('paragraph','Cell cycle, immune, vascular and GPCR themes show predominantly concordant descriptive evidence. ECM is mixed: collagen degradation is enriched in the UP gene list, whereas focal adhesion and extracellular matrix assembly terms occur in the DOWN gene list. Enrichment does not demonstrate biochemical activity or causal pathway activation.')
    table(['ECM term','Direction','BH FDR'],[[r['Pathway'],r['Direction'],f"{float(r['BH_FDR']):.4g}"] for r in ecm])
    a('h1','6. Unresolved annotations and limitations',page_break=True)
    a('paragraph','Of 39 unresolved mappings, 38 had unique Entrez-linked proposals and 34 showed exploratory statistical agreement. None was accepted. The 49 historical-symbol replications remain provisional; 84 discovery genes remain unmatched in the integrated analysis. Unmatched does not mean biologically absent.')
    for line in ['Independent probe-sequence and gene-identity verification is pending, including the 39 unresolved cases.','Manual visual review of actual Phase 2 and Phase 3 figures is pending. File integrity is not visual approval.','Rank-based enrichment sensitivity analysis was not performed. ORA is cutoff- and background-dependent.','Pathway memberships across releases were not reconciled; keyword theme classification is descriptive.','Bulk tumor/normal differences may reflect cellular composition as well as within-cell expression changes. No clinical biomarker or causal claim is justified.','Phase 2 and Phase 3 analyses reuse the same validation cohort; this is not a third independent cohort.']:
        a('bullet',line)
    a('h1','7. Reproducibility and conclusion')
    a('paragraph','The Phase 3 package retains executed scripts, cached pathway reference snapshots, outputs, figures, tables, reports and the direct Phase 2 source inputs needed to rerun Steps 26–31. Raw GEO downloads and complete Phase 1/2 archives are not duplicated; retain those separately for upstream reproducibility. The archive is verified using CRC and SHA256 checks, not a new end-to-end rerun from raw data.')
    a('paragraph','The data support substantial cross-cohort gene-level reproducibility and independent pathway-level corroboration for many original terms, with mixed ECM evidence. Computational work is complete within the planned project scope; publication readiness remains conditional on the documented reviews.')
    for ext,content in [('md',report_markdown(blocks)),('html',report_html(blocks))]: (OUT/f'Step31_Final_Phase3_Report.{ext}').write_text(content,encoding='utf-8')
    make_docx(OUT/'Step31_Final_Phase3_Report.docx',blocks)
    readiness=[{'Item':x,'Status':y} for x,y in [('Computational count and file integrity QC','PASS'),('Probe sequence verification','PENDING'),('39 unresolved mapping adjudication','PENDING'),('Actual figure visual inspection','PENDING'),('Rank-based enrichment sensitivity','NOT_PERFORMED'),('Cross-release pathway membership comparison','NOT_PERFORMED'),('Clinical validation','NOT_PERFORMED')]]
    write_csv(OUT/'Step31_Scientific_Readiness.csv',['Item','Status'],readiness)
    summary={**expected,'Tier_counts':dict(tc),'Spearman':rho,'Matched_genes':694,'Unmatched_genes':84,'Scientific_readiness':'COMPUTATIONAL_QC_PASSED__SCIENTIFIC_REVIEW_PENDING','Python':platform.python_version(),'Generated_UTC':datetime.now(timezone.utc).isoformat()}
    (OUT/'Step31_Final_Report.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    (OUT/'Step31_README.txt').write_text('Phase 3 archive: extract into an empty project directory. It preserves phase 3/Scripts, phase 3/Results, and direct phase 2/step-19 dependencies. Run the FIXED Step26A, then Steps 27–31 in order; Python with numpy, pandas, scipy and matplotlib is needed for preceding steps. Existing cached GMTs avoid new downloads. Step31 itself uses standard library only. Keep the original Phase 1 and Phase 2 archives and raw downloads separately. Some historical manifest paths record the original computer. Scientific reviews are pending; no raw-data rerun or visual approval is implied.\n',encoding='utf-8')
    print('\n=== STEP 5: BUILD PORTABLE ARCHIVE AND VERIFY HASHES ===')
    files=set(deps)
    files.update(ROOT/'Scripts'/x for x in SCRIPTS)
    files.add(Path(__file__).resolve())
    for directory in (s26,s27,s28,s29,s30):
        files.update(p for p in directory.rglob('*') if p.is_file() and p.suffix.lower() in {'.csv','.json','.txt','.gmt','.png','.pdf','.md','.html','.tsv'} and not p.name.endswith('.part'))
    files.update(OUT/x for x in ['Step31_Final_Phase3_Report.md','Step31_Final_Phase3_Report.html','Step31_Final_Phase3_Report.docx','Step31_Scientific_Readiness.csv','Step31_Final_Report.json','Step31_README.txt'])
    records=[]
    for p in sorted(files,key=lambda p:p.as_posix()):
        require_file(p)
        name=p.relative_to(PROJECT).as_posix()
        records.append({'Archive_Path':name,'Bytes':p.stat().st_size,'SHA256':sha256(p)})
    manifest=OUT/'Step31_Archive_SHA256_Manifest.csv'
    write_csv(manifest,['Archive_Path','Bytes','SHA256'],records)
    zip_path=OUT/'Phase3_GSE19804_GSE32863_Reproducibility_Archive.zip'
    tmp=zip_path.with_suffix('.zip.tmp')
    try:
        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for i,r in enumerate(records,1):
                z.write(PROJECT/r['Archive_Path'],r['Archive_Path'])
                if i%20==0: print(f'Archived {i}/{len(records)} files')
            z.write(manifest,manifest.relative_to(PROJECT).as_posix())
        with zipfile.ZipFile(tmp) as z:
            check(z.testzip() is None,'ZIP CRC integrity')
            names=z.namelist(); check(len(names)==len(set(names))==len(records)+1,'No duplicate paths; expected member count')
            for r in records:
                h=hashlib.sha256()
                with z.open(r['Archive_Path']) as f:
                    for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
                if h.hexdigest()!=r['SHA256']: raise ValueError('Archived SHA256 mismatch: '+r['Archive_Path'])
            check(True,'All archived payload SHA256 hashes match manifest')
        tmp.replace(zip_path)
    finally:
        if tmp.exists(): tmp.unlink()
    print('\n'+'='*76+'\nFINAL STEP 31 REPORT\n'+'='*76)
    print('Gene replications: 640 provisional (591 exact, 49 historical); strong 349; Tier A 327')
    print('Independent ORA: 832 / 10,668; concordant pathway-name matches: 87 / 122')
    print('ECM: mixed | 39 unresolved, 34 exploratory excluded | new replications: 0')
    print('Reports: DOCX + HTML + Markdown | readiness checklist and manifest saved')
    print(f'Archive entries: {len(records)+1} | size: {zip_path.stat().st_size/1024**2:.2f} MB')
    print('Archive:',zip_path)
    print('Scientific readiness: computational QC PASSED; manual/probe/figure reviews PENDING')
    print('STEP 31 COMPLETED — PLANNED PHASE 3 WORKFLOW COMPLETE')

if __name__=='__main__':
    main()
