#!/usr/bin/env python3
"""Phase 2 / Step 25: evidence-based final report and portable reproducibility archive.

Usage (PowerShell from the step-19 project folder):
    & "C:\\Users\\<USER>\\.venv\\Scripts\\python.exe" ".\\Step25_Phase2_Final_Report_And_Archive.py"

Only uses Python standard library. Read-only on all Step19–Step24 inputs.
Creates Step25/ reports, archive, manifests. Does not declare pending scientific
reviews complete, does not repeat DE analysis or change any gene counts.
"""

from __future__ import annotations

import csv
import hashlib
import html
import json
import math
import re
import sys
import textwrap
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
STEP20 = ROOT / "Step20"
STEP23 = ROOT / "Step23"
STEP24 = ROOT / "Step24"
OUT = ROOT / "Step25"
OUT.mkdir(parents=True, exist_ok=True)

INTEGRATED = STEP20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv"
THEMES = STEP20 / "Step21_Five_Themes_By_Direction.csv"
MARKERS = STEP20 / "Step21_Representative_Marker_Check.csv"
PATHWAYS = STEP20 / "Step21_Pathway_Support_Summary.csv"
UNMATCHED = STEP20 / "Step22_All_84_Unmatched_Gene_Audit.csv"
QC = STEP24 / "Step24_Final_QC_Report.json"
READINESS = STEP24 / "Step24_Scientific_Readiness_Summary.txt"

FIGURE_STEMS = [
    "Figure1_778_Gene_Replication_Accounting",
    "Figure2_Discovery_vs_Validation_log2FC",
    "Figure3_Five_Biological_Themes",
    "Figure4_Eleven_Representative_Markers",
    "Figure5_Remaining_84_Annotation_Audit",
    "Figure6_Consensus_Pathway_Support_Distribution",
]
TABLE_STEMS = [f"Step23_Table{i}_" for i in range(1, 6)]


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
    text_run(p, content)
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
<dc:title>Phase 2 Independent LUAD Cohort Validation - Research Report</dc:title>
<dc:creator>Phase 2 reproducible analysis pipeline</dc:creator>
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
              "<title>Phase 2 Independent Cohort Validation</title>",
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


def build_report(info: dict, theme_rows: list[dict], markers: list[dict], class_counts: Counter, source_summary: list[dict]) -> list[dict]:
    b = []
    add(b, "title", "Independent Cohort Validation of Lung Adenocarcinoma Expression Signatures")
    add(b, "subtitle", "Phase 2 — GSE19804 discovery vs. GSE32863 validation | Final research report")
    add(b, "note", "Generated from locally verified Step 19–24 results. Report status: DATA QC PASSED; SCIENTIFIC REVIEW ITEMS PENDING. This is a research analysis report, not a manuscript-ready claim of full biological validation.")
    add(b, "h1", "Executive summary")
    add(b, "paragraph", "A pre-specified set of 778 strictly robust discovery genes from GSE19804 was assessed in an independent paired LUAD cohort (GSE32863). Exact gene-symbol matching identified 643 genes; historical HGNC symbol harmonization provided 51 additional annotation-supported matches. Of the 694 measurable discovery genes, 640 showed concordant differential-expression directions and FDR below 0.05 in both validation models. The 49 replications requiring historical-symbol mapping remain provisional because independent probe-sequence verification has not been performed.")
    add(b, "table", headers=["Outcome", "Number / estimate"], rows=[
        ["Robust discovery genes", str(info["discovery"])],
        ["Exact / historical / unmatched", f"{info['exact']} / {info['historical']} / {info['unmatched']}"],
        ["Measurable in validation", f"{info['measured']} / {info['discovery']} ({100*info['measured']/info['discovery']:.2f}%)"],
        ["Replicated: exact + historical", f"{info['exact_rep']} + {info['historical_rep']} = {info['replicated']}"],
        ["Replication among measurable", f"{100*info['replicated']/info['measured']:.2f}%"],
        ["Replication among all discovery", f"{100*info['replicated']/info['discovery']:.2f}%"],
        ["Strong replication (both models)", str(info["strong"])],
        ["Effect-size agreement (Spearman)", f"{info['spearman']:.5f}"],
    ])
    add(b, "h1", "1. Research design and data lineage")
    add(b, "paragraph", "Discovery: GSE19804, Affymetrix GPL570, 60 tumor–adjacent-normal matched pairs. The prior robustness workflow compared median, mean and representative-probe gene summaries and selected 778 direction- and significance-stable strong genes. Validation: GSE32863, Illumina GPL6884, 57 usable matched pairs (114 samples), with 2 unmatched samples excluded. The validation expression matrix contains 24,868 genes after the previously documented probe annotation and median aggregation workflow. These datasets are separate cohorts and different microarray platforms.")
    add(b, "paragraph", "Validation differential expression used limma with patient identity as a paired-model effect, and a sensitivity model accounting for recorded batch-by-beadchip categories. The reported strong-gene definition required BH-adjusted FDR below 0.05 and absolute log2 fold change of at least 1. Cross-cohort statistical replication required the same direction as discovery plus validation FDR below 0.05 in both models. Strong replication additionally required |log2FC| ≥ 1 in both validation models. Sensitivity-model agreement is technical robustness within the same cohort, not replication in a third independent cohort.")
    add(b, "h1", "2. Cross-cohort gene-level results")
    add(b, "paragraph", f"Exact-symbol matching yielded {info['exact']} matched genes and {info['exact_rep']} replications. A conservative HGNC + accepted-probe-annotation review identified {info['historical']} additional historical-symbol matches, of which {info['historical_rep']} met the same replication criterion. Thus {info['replicated']} of {info['measured']} measured discovery genes replicated under the stated provisional matching framework. Discovery vs adjusted-validation log2 fold changes had Spearman ρ = {info['spearman']:.5f}.")
    add(b, "paragraph", f"There remain {info['unmatched']} unmatched discovery genes. Unmatched status is not equivalent to no biological expression or an opposite effect; it reflects unresolved coverage/identity issues under the current exported annotation. The original replication counts have not been inflated using the 39 further candidate probes identified in Step 22.")
    add(b, "h1", "3. Biological-theme supporting-gene replication")
    add(b, "paragraph", "Step 21 tested the concordance and statistical replication of genes supporting pathways previously identified in GSE19804. It did not rerun gene-set enrichment against a full independent validation universe. Themes may share genes; counts should not be summed across themes.")
    trows = []
    for r in theme_rows:
        name = r.get("Theme", "")
        direction = r.get("Original_Dominant_Direction", r.get("Pathway_Direction", ""))
        terms = int(float(r["Consensus_Pathway_Terms"]))
        measured = int(float(r["Measurable_Genes"]))
        replicated = int(float(r["Replicated_Both_Models"]))
        pct = f"{100*replicated/measured:.1f}%" if measured else "n/a"
        trows.append([name, direction, str(terms), f"{replicated} / {measured}", pct])
    add(b, "table", headers=["Theme", "Direction", "Terms", "Replicated / measured", "Rate"], rows=trows)
    add(b, "paragraph", f"All {info['pathways']} original consensus pathway terms had at least one measurable supporting gene in Step 21. This is coverage of discovery-supporting genes, not evidence that all terms would pass a separate independent enrichment significance test. Independent enrichment remains unperformed.")
    add(b, "h1", "4. Representative-marker validation")
    mrows = []
    for r in markers:
        fdr = r.get("Adjusted_FDR", "")
        if is_empty(fdr):
            fdr_fmt = "not measured"
        else:
            v = float(fdr)
            fdr_fmt = f"{v:.3g}"
        status = "Replicated" if is_true(r.get("Replicated_Within_778_Definition")) else "Not replicated"
        mrows.append([r.get("Marker", ""), r.get("Theme", ""), r.get("Validation_Symbol", ""), fdr_fmt, status])
    add(b, "table", headers=["Gene", "Theme", "Validation symbol", "Adjusted FDR", "Result"], rows=mrows)
    add(b, "paragraph", f"{info['markers_rep']} of {len(markers)} representative genes met the original replication definition. MMP7 retained direction concordance but did not replicate statistically (adjusted FDR approximately 0.2836). This negative result is retained in all summaries.")
    add(b, "h1", "5. Unmatched-gene annotation assessment")
    review_labels = {
        "ACCEPTED_HGNC_ENTREZ_EVIDENCE__MANUAL_REVIEW": "Accepted probes; Entrez-linked (review pending)",
        "ACCEPTED_ALIAS_ONLY_EVIDENCE__MANUAL_REVIEW": "Accepted probes; alias-only (review pending)",
        "ANNOTATED_PROBES_ALL_EXCLUDED__NOT_MEASURED_IN_FINAL_MATRIX": "Annotated probes excluded from final matrix",
        "NO_HGNC_LINK_OR_MATCHING_PROBE_ANNOTATION": "No HGNC link or matching probe annotation",
        "NO_MATCHING_PROBE_IN_EXPORTED_ANNOTATION": "No matching exported probe annotation",
        "HGNC_ALIAS_AMBIGUITY__NO_SUPPORTED_PROBE": "Ambiguous alias; no supported probe",
    }
    class_rows = [[review_labels.get(name, name), str(n)] for name, n in sorted(class_counts.items(), key=lambda x: (-x[1], x[0]))]
    add(b, "table", headers=["Step 22 annotation/review class", "Genes"], rows=class_rows)
    add(b, "paragraph", "Of 84 unmatched genes, 39 have accepted-probe candidate evidence requiring manual adjudication (38 Entrez-linked and one alias-only). Four had only excluded candidate probes. The remaining 41 lacked a supported matching probe in the exported annotation or lacked a reliable HGNC link. Even an Entrez-linked candidate does not become an accepted match without identity, annotation-version and probe-specificity review.")
    add(b, "h1", "6. Computational quality control")
    for line in [
        "Step 24 independently recomputed 778 discovery, 694 measurable, 640 replicated and 349 strong replicated genes; all results agreed with stored flags.",
        "FDR values and effect estimates for all matched genes were finite; integrated values exactly matched the original validation-limma summary.",
        "Historical-symbol mappings were unique, non-overlapping, and annotation-consistent in the Step 20B.3 audit, but were not independently sequence-verified.",
        "The five theme identities, 156 source pathway terms and 11 representative markers were accounted for.",
        "Six PNG figures, six vector-PDF figures and five summary tables were present with valid file signatures.",
        "Step 24 reported zero blocking computational/data errors and retained outstanding scientific review items.",
    ]:
        add(b, "bullet", line)
    add(b, "h1", "7. Critical limitations and pending sign-off")
    for line in [
        "PROVISIONAL annotation-supported count: 49 of 51 historical-symbol links replicate statistically, but no independent probe-sequence specificity verification was performed. Report the 591 exact-symbol count separately.",
        "39 unresolved accepted-probe candidates remain EXCLUDED from the 640 provisional count. The other 45 unmatched genes also require interpretation appropriate to platform coverage and annotation quality.",
        "The pathway findings concern original pathway-supporting genes. Independent enrichment, a new multiple-testing analysis of the validation pathway universe, has not been done.",
        "Figures 2, 3 and 4 need manual visual review for readability, annotations and plotting accuracy before publication use.",
        "The validation sample size is 57 pairs; the two limma model variants use these same individuals. These are observational microarray analyses, not mechanistic or clinical validation.",
        "Gene-symbol mapping and older platform annotations can have transcript and cross-hybridization ambiguity. Avoid claiming all previously unmatched genes are absent.",
        "The Phase 1 ZIP is an external research dependency; its original GEO raw-source regeneration was not fully established in Phase 1. Preserve and document it separately.",
    ]:
        add(b, "bullet", line)
    add(b, "h1", "8. Figures, tables and reproducibility assets")
    add(b, "table", headers=["Figure", "Content"], rows=[
        ["Figure 1", "Accounting for the 778 discovery genes"],
        ["Figure 2", "Discovery–validation log2FC correspondence"],
        ["Figure 3", "Five biological-theme support-gene replication"],
        ["Figure 4", "Eleven representative-marker comparison"],
        ["Figure 5", "Annotation categories for 84 unmatched genes"],
        ["Figure 6", "Distribution of replicated supporting genes across original pathway terms"],
    ])
    add(b, "paragraph", "The archive includes vector-PDF and PNG figures, five Step 23 tables, differential-expression and harmonization outputs, QC and provenance files, local analysis scripts, the filtered validation expression matrix, key source series and probe-annotation exports where available. An archive file manifest records SHA256 hashes and identifies exclusions. The multi-gigabyte GPL6884 family SOFT download and the original Phase 1 ZIP are intentionally not duplicated. See the separate archive README for reproducibility scope and external dependencies.")
    add(b, "h1", "9. Research conclusion")
    add(b, "paragraph", "The independent GSE32863 cohort provides strong evidence for preservation of the original GSE19804 lung adenocarcinoma gene-expression signature. Under exact-symbol matching, 591 genes replicated; after conservative historical-symbol and accepted-probe-annotation matching, 640 of 694 measurable discovery genes met both-model replication criteria. This integrated estimate remains provisional until sequence-level and unresolved-annotation review are performed. Supporting-gene concordance was high across all five original biological themes, but independent pathway enrichment was not conducted. These results support a reproducible comparative research analysis, not a completed mechanistic or clinically validated signature.")
    add(b, "h1", "Provenance and source-file summary")
    add(b, "table", headers=["File", "SHA256 (first 20 chars)"], rows=[[r["file"], r["sha256"][:20] + "…"] for r in source_summary])
    add(b, "note", "The complete 64-character SHA256 identifiers for archived assets are available in Step25_Archive_File_Manifest.csv. This report was generated directly from the project outputs; no local dataset was uploaded to the assistant.")
    return b


def scientific_checklist() -> list[dict[str, str]]:
    return [
        {"Item": "Gene-count and replication-flag consistency", "Status": "PASS", "Needed_Action": "None"},
        {"Item": "Independent validation cohort", "Status": "PASS", "Needed_Action": "Document GSE32863 57 paired patients"},
        {"Item": "Exact-symbol replicated genes", "Status": "PASS", "Needed_Action": "Report 591 separately from provisional additions"},
        {"Item": "Historical-probe sequence specificity", "Status": "PENDING", "Needed_Action": "Verify probe sequences / mapping before unqualified 640-gene claim"},
        {"Item": "39 unresolved accepted-probe candidates", "Status": "PENDING", "Needed_Action": "Manual adjudication only; currently excluded"},
        {"Item": "Independent pathway enrichment", "Status": "NOT_PERFORMED", "Needed_Action": "Do not assert 156 independently enriched pathways"},
        {"Item": "Figures 2–4 visual inspection", "Status": "PENDING", "Needed_Action": "Inspect local figure images at final publication size"},
        {"Item": "Unmatched genes interpreted as absent", "Status": "AVOID", "Needed_Action": "Describe annotation/coverage limitations"},
        {"Item": "Phase 1 ZIP retained externally", "Status": "VERIFY", "Needed_Action": "Keep original ZIP together with this archive"},
    ]


def collect_archive_assets() -> tuple[list[tuple[str, Path]], list[dict]]:
    """Curated portable archive. Intentionally omit huge GPL6884 family SOFT.

    Zip paths mirror the user's root tree under project/.
    """
    included = []
    excluded = []
    seen = set()
    max_size = 450 * 1024 * 1024
    trees = [ROOT / "Step19", ROOT / "Step20", ROOT / "Step23", ROOT / "Step24"]
    for tree in trees:
        if not tree.is_dir():
            continue
        for f in sorted(tree.rglob("*")):
            if not f.is_file():
                continue
            rel = f.relative_to(ROOT).as_posix()
            lname = f.name.lower()
            reason = None
            if lname.endswith("family.soft.gz") or "gpl6884_family.soft" in lname:
                reason = "Multi-gigabyte raw GPL family SOFT; compact annotation and probe decisions are included"
            elif f.suffix.lower() == ".zip":
                reason = "Nested ZIP intentionally omitted to avoid duplicate archives"
            elif f.stat().st_size > max_size:
                reason = "File exceeds 450 MB safety threshold; listed for separate retention"
            elif "__pycache__" in f.parts or ".venv" in f.parts:
                reason = "Generated Python cache or environment"
            if reason:
                excluded.append({"file": rel, "reason": reason, "size_bytes": f.stat().st_size})
            elif rel not in seen:
                included.append(("project/" + rel, f))
                seen.add(rel)
    # Include original source scripts to reproduce the pipeline, not .pyc or temporary test files.
    for f in sorted(ROOT.iterdir()):
        if not f.is_file():
            continue
        if not re.match(r"(?i)^step(?:19|20|21|22|23|24|25).*\.(?:py|r)$", f.name):
            continue
        rel = f.name
        if rel not in seen:
            included.append(("project/" + rel, f))
            seen.add(rel)
    included.sort(key=lambda t: t[0].lower())
    return included, excluded


def find_phase1_archive():
    project = ROOT.parent.parent
    archive = project / "phase 1" / "download-file" / "Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip"
    if archive.is_file():
        return archive
    # No recursive project-wide scan (the Phase 1 archive may be elsewhere).
    return None


def main():
    print("=" * 77)
    print("STEP 25 — FINAL PHASE 2 REPORT & REPRODUCIBILITY ARCHIVE")
    print("=" * 77)
    print("No downloads; no new differential-expression tests; source files read-only.")
    print("\n=== STEP 1: LOAD INPUT RESULTS AND RECOMPUTE STATISTICS ===")
    for f in (INTEGRATED, THEMES, MARKERS, PATHWAYS, UNMATCHED, QC, READINESS):
        require_file(f)
        print("Found:", f.name)
    integrated = read_csv(INTEGRATED)
    theme_all = read_csv(THEMES)
    markers = read_csv(MARKERS)
    pathways = read_csv(PATHWAYS)
    unmatched = read_csv(UNMATCHED)
    qc_obj = json.loads(QC.read_text(encoding="utf-8-sig"))
    check(isinstance(qc_obj, dict), "Step24 QC JSON parsed")
    check(len(integrated) == 778, "Discovery robust gene rows: 778")
    check(len(unmatched) == 84, "Remaining unmatched rows: 84")
    check(len(pathways) == 156, "Original pathway support terms: 156")
    check(len(markers) == 11, "Representative markers: 11")
    symbols = [r["Gene_Symbol"].strip() for r in integrated]
    check(len(set(symbols)) == 778, "Discovery gene symbols unique")
    types = Counter(r["Match_Type"].strip() for r in integrated)
    exact = types["EXACT_SYMBOL"]
    historical = types["HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED"]
    missing = types["UNMATCHED"]
    matched = exact + historical
    exact_rep = sum(is_true(r.get("Replicated_Both_Models")) and r["Match_Type"] == "EXACT_SYMBOL" for r in integrated)
    hist_rep = sum(is_true(r.get("Replicated_Both_Models")) and r["Match_Type"] == "HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED" for r in integrated)
    replicated = exact_rep + hist_rep
    strong = sum(is_true(r.get("Strong_Replicated_Both_Models")) for r in integrated)
    check((exact, historical, missing, matched) == (643, 51, 84, 694), "Matching counts 643/51/84 and 694 covered")
    check((exact_rep, hist_rep, replicated, strong) == (591, 49, 640, 349), "Recomputed replication 591+49=640; strong=349")
    for row in integrated:
        if row["Match_Type"] != "UNMATCHED":
            d = nonempty_float(row["Discovery_logFC"], "Discovery_logFC")
            p = nonempty_float(row["Primary_logFC"], "Primary_logFC")
            a = nonempty_float(row["Adjusted_logFC"], "Adjusted_logFC")
            pf = nonempty_float(row["Primary_FDR"], "Primary_FDR")
            af = nonempty_float(row["Adjusted_FDR"], "Adjusted_FDR")
            check_row = (d * p > 0 and d * a > 0 and pf < .05 and af < .05)
            if check_row != is_true(row["Replicated_Both_Models"]):
                raise AssertionError("Replication flag mismatch for " + row["Gene_Symbol"])
            strong_row = check_row and abs(p) >= 1 and abs(a) >= 1
            if strong_row != is_true(row["Strong_Replicated_Both_Models"]):
                raise AssertionError("Strong replication flag mismatch for " + row["Gene_Symbol"])
    print("PASS: All measured gene replication flags and strong flags recomputed")
    pairs = [(float(r["Discovery_logFC"]), float(r["Adjusted_logFC"])) for r in integrated if r["Match_Type"] != "UNMATCHED"]
    rho = spearman_coefficient([a for a, _ in pairs], [b for _, b in pairs])
    check(abs(rho - .76716) < .0001, "Spearman 0.76716 reproduced")
    check(len(set(r["Theme"] for r in theme_all)) == 5, "Five biological themes present")
    dom = [r for r in theme_all if is_true(r.get("Matches_Original_Dominant_Direction"))]
    check(len(dom) == 5 and len(set(r["Theme"] for r in dom)) == 5, "Exactly five dominant-theme rows")
    check(sum(is_true(r.get("Replicated_Within_778_Definition")) for r in markers) == 10, "Ten representative markers replicated")
    mmp7 = [r for r in markers if r.get("Marker", "").upper() == "MMP7"]
    check(len(mmp7) == 1 and not is_true(mmp7[0].get("Replicated_Within_778_Definition")), "MMP7 non-replication preserved")
    classes = Counter(r.get("Review_Class", "UNKNOWN") for r in unmatched)
    no = sum(int(v) for k, v in classes.items() if "NO_HGNC_LINK" in k or "NO_MATCHING_PROBE" in k or "HGNC_ALIAS_AMBIGUITY" in k)
    review_count = sum(v for k, v in classes.items() if "MANUAL_REVIEW" in k)
    excluded_count = sum(v for k, v in classes.items() if "ALL_EXCLUDED" in k)
    check((review_count, excluded_count, no) == (39, 4, 41), "Unmatched review split: 39 / 4 / 41")
    fig_folder = STEP23 / "Figures"
    for s in FIGURE_STEMS:
        require_file(fig_folder / f"{s}.png")
        require_file(fig_folder / f"{s}.pdf")
    table_folder = STEP23 / "Tables"
    table_files = list(STEP23.rglob("Step23_Table[1-5]_*.csv"))
    check(len(table_files) == 5 and len(set(p.name for p in table_files)) == 5, "Five Step23 tables available")
    print("PASS: Twelve figures available (six PNG and six vector PDF)")

    print("\n=== STEP 2: CREATE SCIENTIFIC REPORTS ===")
    info = dict(discovery=778, exact=exact, historical=historical, unmatched=missing,
                measured=matched, exact_rep=exact_rep, historical_rep=hist_rep,
                replicated=replicated, strong=strong, spearman=rho,
                pathways=len(pathways), markers_rep=10)
    sources = [INTEGRATED, THEMES, MARKERS, PATHWAYS, UNMATCHED, QC]
    source_summary = [{"file": p.name, "sha256": sha256(p)} for p in sources]
    blocks = build_report(info, dom, markers, classes, source_summary)
    md = OUT / "Step25_Final_Phase2_Report.md"
    html_file = OUT / "Step25_Final_Phase2_Report.html"
    docx = OUT / "Step25_Final_Phase2_Report.docx"
    md.write_text(report_markdown(blocks), encoding="utf-8")
    html_file.write_text(report_html(blocks), encoding="utf-8")
    make_docx(docx, blocks)
    print("Saved:", md.name)
    print("Saved:", html_file.name)
    print("Saved:", docx.name)
    checklist = scientific_checklist()
    checklist_file = OUT / "Step25_Scientific_Readiness_Checklist.csv"
    write_csv(checklist_file, ["Item", "Status", "Needed_Action"], checklist)

    print("\n=== STEP 3: BUILD PORTABLE ARCHIVE FILE MANIFEST ===")
    assets, exclusions = collect_archive_assets()
    check(len(assets) > 10, "Archive includes source results and scripts")
    # Phase 1 ZIP is a separately retained dependency, not copied into Phase 2.
    original_archive = find_phase1_archive()
    dep_info = ({"filename": original_archive.name, "bytes": original_archive.stat().st_size,
                 "sha256": sha256(original_archive), "relative_hint": "phase 1/download-file/" + original_archive.name}
                if original_archive else {"filename": "Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip", "status": "NOT_FOUND_AT_EXPECTED_LOCATION"})
    notes = OUT / "Step25_ARCHIVE_README.txt"
    msg = f"""PHASE 2 — GSE19804 / GSE32863 REPRODUCIBILITY BUNDLE
=======================================================

DATA QC: PASSED; SCIENTIFIC REVIEW ITEMS: PENDING
Discovery 778 | Matched 694 | Provisional replicated 640 | Strong replicated 349
Spearman discovery/adjusted log2FC: {rho:.5f}

FILES
-----
project/Step19  - GSE32863 expression, metadata, compact annotation and preflight outputs
project/Step20  - paired limma, harmonization, cross-cohort, pathway and annotation results
project/Step23  - six PNG, six vector PDF figures, five summary tables, captions, QA
project/Step24  - QC, review priorities, SHA256 and scientific readiness files
project/Step25  - Word/HTML/Markdown report, checklist, archive manifest and summary
project/Step*.py/.R - local analysis scripts where they exist

To reproduce derived reports, extract preserving paths and run the archived
Step25_Phase2_Final_Report_And_Archive.py from project/. Earlier analyses
require Python packages used in Steps 19-24, R with limma for Step20A.2,
and access to the original Phase 1 ZIP described below.

EXTERNAL DEPENDENCY: Phase 1 archive is not copied into this bundle.
{json.dumps(dep_info, indent=2)}

LARGE-FILE POLICY
-----------------
The ~3.7-GB GPL6884_family.soft.gz archive is deliberately omitted;
previously exported compact probe annotation and accepted mapping decisions
ARE included. Files >450 MB and nested ZIP files are excluded and listed in
Step25_Excluded_Files.csv. Preserve original full downloads separately.

SCIENTIFIC CONSTRAINTS
----------------------
* 591 EXACT symbol matches replicate; 49 additional HGNC historical-symbol
  matches replicate provisionally and are not sequence verified.
* 39 additional accepted-probe candidates are under manual review and are
  NOT counted in 640.
* 156 previously identified pathway terms had measurable supporting genes;
  independent gene-set enrichment was NOT performed in Phase 2.
* MMP7 is not FDR-significant in validation (adjusted FDR about 0.2836).
* Figures 2, 3 and 4 still require manual visual sign-off.
* Phase 1 original GEO raw-source full regeneration was not completed.

ARCHIVE INTEGRITY
-----------------
Verify SHA256 for archived assets against Step25_Archive_File_Manifest.csv.
Archive ZIP passes Python ZipFile.testzip at creation.
"""
    notes.write_text(msg, encoding="utf-8")
    excludes_file = OUT / "Step25_Excluded_Files.csv"
    write_csv(excludes_file, ["file", "reason", "size_bytes"], exclusions)
    summary_path = OUT / "Step25_Report_Summary.json"
    summary = {
        "step": 25, "report_status": "COMPUTATIONAL_QC_PASSED__SCIENTIFIC_REVIEW_PENDING",
        "discovery_dataset": "GSE19804", "validation_dataset": "GSE32863",
        **info, "unmatched_review_priority": 39, "original_pathway_terms": 156,
        "independent_pathway_enrichment_performed": False,
        "historical_probe_sequence_verified": False,
        "figures_2_3_4_visually_approved": False,
        "phase1_external_dependency": dep_info,
        "archive_file_count_before_report_files": len(assets),
        "external_inputs_sha256": source_summary,
    }
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    own = [md, html_file, docx, checklist_file, notes, excludes_file, summary_path]
    for f in own:
        assets.append(("project/Step25/" + f.name, f))
    assets.sort(key=lambda x: x[0].lower())
    manifest_path = OUT / "Step25_Archive_File_Manifest.csv"
    entries = [{"archive_path": zipname, "size_bytes": path.stat().st_size, "sha256": sha256(path)} for zipname, path in assets]
    write_csv(manifest_path, ["archive_path", "size_bytes", "sha256"], entries)
    print("Files selected:", len(assets), "| manifest data rows:", len(entries))
    print("Files excluded:", len(exclusions))

    print("\n=== STEP 4: CREATE AND VERIFY REPRODUCIBILITY ZIP ===")
    archive_path = OUT / "Phase2_GSE19804_GSE32863_Reproducibility_Archive.zip"
    # Archive writes to *.tmp first so a partial ZIP cannot be mistaken as complete.
    tmp_zip = archive_path.with_suffix(".zip.tmp")
    with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=5, allowZip64=True) as archive:
        for index, (zipname, real) in enumerate(assets, 1):
            archive.write(real, arcname=zipname)
            if index % 20 == 0:
                print(f"  Archived {index}/{len(assets)} files")
        archive.write(manifest_path, arcname="project/Step25/" + manifest_path.name)
    with zipfile.ZipFile(tmp_zip, "r") as archive:
        bad = archive.testzip()
        check(bad is None, "Archive ZIP CRC validation")
        check(len(archive.namelist()) == len(set(archive.namelist())), "No duplicate archive member paths")
        check("project/Step25/Step25_Final_Phase2_Report.docx" in archive.namelist(), "Final Word report archived")
    tmp_zip.replace(archive_path)
    print("Archive saved:", archive_path)
    print("Archive size (MB):", round(archive_path.stat().st_size / 1024**2, 2))

    print("\n" + "=" * 77)
    print("FINAL STEP 25 REPORT")
    print("=" * 77)
    print(f"Discovery robust: {info['discovery']} | measured: {info['measured']} | provisional replicated: {info['replicated']} | strong: {info['strong']}")
    print(f"Exact: {exact_rep} | historical-symbol provisional: {hist_rep} | unresolved candidate reviews: 39")
    print(f"Discovery/validation adjusted logFC Spearman: {rho:.5f}")
    print("Reports: DOCX + HTML + Markdown")
    print("Archive files:", len(entries) + 1, "| archived ZIP:", archive_path.name)
    print("Scientific readiness: computational QC PASSED; visual/probe reviews PENDING")
    print("STEP 25 COMPLETED — PHASE 2 DOCUMENTATION AND ARCHIVE GENERATED")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nSTEP 25 FAILED: {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
