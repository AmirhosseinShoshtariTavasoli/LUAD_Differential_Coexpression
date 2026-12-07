#!/usr/bin/env python3
"""
PHASE 2 — STEP 24
Final quality-control and conservative annotation review.

Designed for the validated Step19/Step20/Step21/Step22/Step23 GSE19804–GSE32863 workflow.
This script DOES NOT change the 640-gene provisional result, does not re-run DE,
and does not automatically accept any of the 39 unresolved probe candidates.

Run from the phase 2/step-19 folder:
  python Step24_Phase2_Final_QC_And_Annotation_Review.py
"""
from __future__ import annotations

import hashlib
import json
import math
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
STEP19 = ROOT / "Step19"
STEP20 = ROOT / "Step20"
STEP23 = ROOT / "Step23"
OUT = ROOT / "Step24"
OUT.mkdir(parents=True, exist_ok=True)

EXPECTED = {
    "discovery": 778,
    "exact": 643,
    "historical": 51,
    "unmatched": 84,
    "measured": 694,
    "replicated": 640,
    "strong": 349,
    "unresolved_accepted": 39,
    "pathways": 156,
    "markers": 11,
}

FILES = {
    "integrated": STEP20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv",
    "validation": STEP20 / "Step20A2_Primary_vs_Adjusted.csv",
    "hgnc_audit": STEP20 / "Step20B2_All_135_HGNC_Audit.csv",
    "probe51": STEP20 / "Step20B3_All_51_Probe_Annotation_Audit.csv",
    "unmatched84": STEP20 / "Step22_All_84_Unmatched_Gene_Audit.csv",
    "themes": STEP20 / "Step21_Five_Themes_By_Direction.csv",
    "pathways": STEP20 / "Step21_Pathway_Support_Summary.csv",
    "markers": STEP20 / "Step21_Representative_Marker_Check.csv",
    "probe_mapping": STEP19 / "Step19B5_Final_Probe_Mapping_Decisions.csv",
}

checks = []
issues = []


def heading(msg: str) -> None:
    print("\n=== " + msg + " ===")


def check(name: str, ok: bool, detail: str = "", severity: str = "ERROR") -> None:
    checks.append({"Check": name, "Status": "PASS" if ok else severity,
                   "Details": str(detail)})
    print(f"{'PASS' if ok else severity}: {name}" + (f" — {detail}" if detail else ""))
    if not ok:
        issues.append({"Check": name, "Severity": severity, "Details": str(detail)})


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(name: str) -> pd.DataFrame:
    path = FILES[name]
    result = pd.read_csv(path, low_memory=False)
    print(f"Loaded: {path.name} ({len(result):,} rows)")
    return result


def require_columns(df: pd.DataFrame, fields: list[str], title: str) -> None:
    missing = [c for c in fields if c not in df.columns]
    if missing:
        raise ValueError(f"{title}: missing columns {missing}")


def flag(s: pd.Series, title: str, allow_missing: bool = True) -> pd.Series:
    v = s.astype("string").str.strip().str.lower()
    missing = v.isna() | v.isin(["", "nan", "none", "<na>"])
    invalid = ~missing & ~v.isin(["true", "false", "1", "0", "yes", "no"])
    if invalid.any():
        raise ValueError(f"{title}: unexpected boolean flag value(s): {v[invalid].unique()[:8]}")
    if not allow_missing and missing.any():
        raise ValueError(f"{title}: missing boolean flags ({int(missing.sum())})")
    return v.isin(["true", "1", "yes"])


def norm_id(value) -> str:
    if pd.isna(value):
        return ""
    s = str(value).strip()
    if s.endswith(".0") and s[:-2].isdigit():
        s = s[:-2]
    return s if s.isdigit() else ""


def spearman(a: pd.Series, b: pd.Series) -> float:
    return float(pd.DataFrame({"a": a, "b": b}).corr(method="spearman").loc["a", "b"])


print("=" * 78)
print("STEP 24 — FINAL DATA QC, ANNOTATION REVIEW AND OUTPUT MANIFEST")
print("=" * 78)
print("Read-only inputs | No remapping | No statistical reruns | No automatic gene recovery")

# 1. File existence and input provenance.
heading("STEP 1: VERIFY INPUTS AND FILE INTEGRITY")
missing_files = [str(p) for p in FILES.values() if not p.is_file()]
if missing_files:
    raise FileNotFoundError("Required files missing:\n" + "\n".join(missing_files))
file_manifest = []
for key, path in FILES.items():
    file_manifest.append({"Group": "Input", "Key": key, "Relative_Path": str(path.relative_to(ROOT)),
                          "Bytes": path.stat().st_size, "SHA256": sha256(path)})
print(f"Required inputs present: {len(FILES)}/{len(FILES)}")
check("All required input files exist", True, f"{len(FILES)} of {len(FILES)}")

# 2. Reconstruct gene accounting and independent replication flags.
heading("STEP 2: INDEPENDENTLY RECOMPUTE GENE-LEVEL ACCOUNTING")
integrated = read_csv("integrated")
validation = read_csv("validation")
require_columns(integrated, [
    "Gene_Symbol", "Discovery_logFC", "Validation_Gene_Symbol", "Match_Type",
    "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR",
    "Replicated_Both_Models", "Strong_Replicated_Both_Models",
], "Integrated table")
require_columns(validation, ["Gene_Symbol", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"],
                "Validation table")

check("Discovery genes: 778", len(integrated) == EXPECTED["discovery"], str(len(integrated)))
check("Discovery gene symbols unique", integrated["Gene_Symbol"].astype(str).is_unique)
check("Validation gene symbols unique", validation["Gene_Symbol"].astype(str).is_unique)
match_counts = integrated["Match_Type"].astype(str).value_counts()
exact = int(match_counts.get("EXACT_SYMBOL", 0))
hist = int(match_counts.get("HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED", 0))
unmatched = int(match_counts.get("UNMATCHED", 0))
known_types = (exact + hist + unmatched) == len(integrated)
check("Match-type accounting", known_types and exact == 643 and hist == 51 and unmatched == 84,
      f"exact={exact}, historical={hist}, unmatched={unmatched}")
measured = integrated.loc[integrated["Match_Type"].astype(str) != "UNMATCHED"].copy()
check("Measured discovery genes: 694", len(measured) == 694, str(len(measured)))
check("Matched validation symbols unique", measured["Validation_Gene_Symbol"].astype(str).is_unique)

for col in ["Discovery_logFC", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"]:
    measured[col] = pd.to_numeric(measured[col], errors="coerce")
check("All matched effect estimates and FDRs are finite",
      bool(np.isfinite(measured[["Discovery_logFC", "Primary_logFC", "Primary_FDR",
                                     "Adjusted_logFC", "Adjusted_FDR"]].to_numpy(dtype=float)).all()))
check("Validation FDRs are between 0 and 1",
      bool(((measured["Primary_FDR"].between(0, 1)) &
            (measured["Adjusted_FDR"].between(0, 1))).all()))

if not np.isfinite(measured[["Discovery_logFC", "Primary_logFC", "Primary_FDR",
                              "Adjusted_logFC", "Adjusted_FDR"]].to_numpy(dtype=float)).all():
    raise ValueError("Missing/non-finite numeric values among matched genes; cannot safely recompute replication")

disc_sign = np.sign(measured["Discovery_logFC"])
primary_same = disc_sign.eq(np.sign(measured["Primary_logFC"]))
adjusted_same = disc_sign.eq(np.sign(measured["Adjusted_logFC"]))
repl_primary = primary_same & (measured["Primary_FDR"] < 0.05)
repl_adjusted = adjusted_same & (measured["Adjusted_FDR"] < 0.05)
repl_both = repl_primary & repl_adjusted
strong_both = (repl_both & (measured["Primary_logFC"].abs() >= 1) &
               (measured["Adjusted_logFC"].abs() >= 1))
recorded_repl = flag(measured["Replicated_Both_Models"], "Replicated_Both_Models", allow_missing=False)
recorded_strong = flag(measured["Strong_Replicated_Both_Models"],
                       "Strong_Replicated_Both_Models", allow_missing=False)
repl_count = int(repl_both.sum())
strong_count = int(recorded_strong.sum())
check("Recomputed FDR + direction replication agrees with flags",
      bool((repl_both.to_numpy() == recorded_repl.to_numpy()).all()),
      f"computed={repl_count}, recorded={int(recorded_repl.sum())}")
check("Provisional replicated genes: 640", repl_count == 640 and int(recorded_repl.sum()) == 640,
      str(repl_count))
check("Recorded strong provisional replications: 349", strong_count == 349, str(strong_count))
check("Strong replication definition agrees with both-model |logFC| >= 1",
      bool((strong_both.to_numpy() == recorded_strong.to_numpy()).all()),
      f"recomputed={int(strong_both.sum())}, recorded={strong_count}", severity="REVIEW")
actual_r = spearman(measured["Discovery_logFC"], measured["Adjusted_logFC"])
check("Discovery/adjusted validation Spearman approximately 0.76716",
      abs(actual_r - 0.76716) < 0.00005, f"rho={actual_r:.6f}")

# Cross-check all matched values against the independent full limma results.
v = validation.set_index("Gene_Symbol")
n_missing = int((~measured["Validation_Gene_Symbol"].astype(str).isin(v.index)).sum())
check("All matched genes exist in validation limma table", n_missing == 0, f"missing={n_missing}")
if n_missing == 0:
    aligned = v.loc[measured["Validation_Gene_Symbol"].astype(str).tolist()]
    numeric_diff = {}
    for col in ["Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"]:
        a = measured[col].to_numpy(dtype=float)
        b = pd.to_numeric(aligned[col], errors="coerce").to_numpy(dtype=float)
        numeric_diff[col] = float(np.nanmax(np.abs(a - b)))
    check("Integrated statistics match original validation limma outputs",
          all(math.isfinite(e) and e < 1e-8 for e in numeric_diff.values()), str(numeric_diff))

# 3. Formal historical nomenclature and accepted-probe status checks.
heading("STEP 3: VERIFY THE 51 ANNOTATION-SUPPORTED MATCHES")
probe51 = read_csv("probe51")
require_columns(probe51, ["Discovery_Symbol", "Candidate_Validation_Symbol", "Annotation_Status"],
                "Probe-annotation audit")
check("51 historical-symbol probe audit rows", len(probe51) == 51, str(len(probe51)))
check("All historical candidates annotation-consistent",
      probe51["Annotation_Status"].astype(str).str.startswith("ANNOTATION_CONSISTENT").all())
check("Historical candidates unique", probe51["Discovery_Symbol"].astype(str).is_unique)
historical = integrated.loc[
    integrated["Match_Type"].astype(str) ==
    "HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED"
].copy()
joined51 = historical[["Gene_Symbol", "Validation_Gene_Symbol"]].merge(
    probe51[["Discovery_Symbol", "Candidate_Validation_Symbol"]],
    left_on="Gene_Symbol", right_on="Discovery_Symbol", how="left", validate="one_to_one")
check("All 51 historical mappings equal prior audit candidates",
      bool((joined51["Validation_Gene_Symbol"].astype(str) ==
            joined51["Candidate_Validation_Symbol"].astype(str)).all()))
check("Historical probe sequences independently verified: NO",
      True, "This is a documented limitation, not a passed sequence verification")

# 4. Review the unresolved 39 candidates without changing study counts.
heading("STEP 4: PRIORITIZE THE 39 UNRESOLVED ACCEPTED-PROBE CANDIDATES")
unmatched84 = read_csv("unmatched84")
require_columns(unmatched84, [
    "Discovery_Symbol", "HGNC_Entrez_ID", "Review_Class", "Candidate_Probe_Count",
    "Accepted_Candidate_Probe_Count", "Possible_Accepted_Final_Symbols"
], "84-gene annotation audit")
check("84 unmatched genes audited", len(unmatched84) == 84, str(len(unmatched84)))
review_mask = unmatched84["Review_Class"].astype(str).isin([
    "ACCEPTED_HGNC_ENTREZ_EVIDENCE__MANUAL_REVIEW",
    "ACCEPTED_ALIAS_ONLY_EVIDENCE__MANUAL_REVIEW",
])
manual = unmatched84.loc[review_mask].copy()
check("39 unresolved accepted-probe candidates", len(manual) == 39, str(len(manual)))
check("Unmatched symbols are distinct from matched genes",
      set(unmatched84["Discovery_Symbol"].astype(str)).isdisjoint(
          set(measured["Gene_Symbol"].astype(str))))

probe_mapping = read_csv("probe_mapping")
require_columns(probe_mapping, ["Gene_Symbol", "Entrez_Gene_ID", "Mapping_Decision", "Probe_ID"],
                "Final probe mapping")
accepted = probe_mapping.loc[
    probe_mapping["Mapping_Decision"].astype(str).str.strip().eq("ACCEPTED")
].copy()
check("Accepted probe mapping rows: 35,206", len(accepted) == 35206, str(len(accepted)))
accepted["Entrez_normalized"] = accepted["Entrez_Gene_ID"].map(norm_id)
accepted["Gene_Symbol"] = accepted["Gene_Symbol"].fillna("").astype(str).str.strip()
entrez_to_symbols = (
    accepted.loc[accepted["Entrez_normalized"] != ""]
    .groupby("Entrez_normalized")["Gene_Symbol"]
    .agg(lambda values: sorted(set(x for x in values if x)))
    .to_dict()
)

review_rows = []
for _, rec in manual.iterrows():
    entren = norm_id(rec.get("HGNC_Entrez_ID"))
    candidate_symbols = entrez_to_symbols.get(entren, []) if entren else []
    # Exploratory cross-check only. Never infer unique HGNC mapping from symbols alone.
    candidates_in_de = [s for s in candidate_symbols if s in v.index]
    unique = len(candidates_in_de) == 1
    candidate = candidates_in_de[0] if unique else ""
    primary_fc = primary_q = adjusted_fc = adjusted_q = np.nan
    direction = replication = False
    if unique:
        vals = v.loc[candidate]
        primary_fc = pd.to_numeric(vals["Primary_logFC"], errors="coerce")
        primary_q = pd.to_numeric(vals["Primary_FDR"], errors="coerce")
        adjusted_fc = pd.to_numeric(vals["Adjusted_logFC"], errors="coerce")
        adjusted_q = pd.to_numeric(vals["Adjusted_FDR"], errors="coerce")
        discovery_fc = pd.to_numeric(rec.get("Discovery_logFC"), errors="coerce")
        if all(np.isfinite(x) for x in [primary_fc, primary_q, adjusted_fc, adjusted_q, discovery_fc]):
            direction = (np.sign(discovery_fc) == np.sign(primary_fc) == np.sign(adjusted_fc))
            replication = bool(direction and primary_q < 0.05 and adjusted_q < 0.05)
    review_rows.append({
        "Discovery_Symbol": rec["Discovery_Symbol"],
        "Discovery_logFC": rec.get("Discovery_logFC", ""),
        "HGNC_ID": rec.get("HGNC_ID", ""),
        "HGNC_Entrez_ID": entren,
        "Review_Class": rec["Review_Class"],
        "Accepted_Candidate_Probe_Count": rec["Accepted_Candidate_Probe_Count"],
        "Previous_Annotation_Candidate_Symbols": rec["Possible_Accepted_Final_Symbols"],
        "Independent_Entrez_Lookup_Symbols": ";".join(candidate_symbols),
        "Unique_Entrez_Symbol_In_Limma": candidate,
        "Exploratory_Primary_logFC": primary_fc,
        "Exploratory_Primary_FDR": primary_q,
        "Exploratory_Adjusted_logFC": adjusted_fc,
        "Exploratory_Adjusted_FDR": adjusted_q,
        "Exploratory_Same_Direction": direction if unique else "",
        "Exploratory_FDR_Direction_Replicated": replication if unique else "",
        "Manual_Decision": "PENDING",
        "Reviewer_Notes": "",
        "Sequence_Level_Verification": "NOT_PERFORMED",
        "Requirement_Before_Acceptance":
            "Verify original probe sequence/target and current gene identity; resolve one-to-one mapping",
    })
review_df = pd.DataFrame(review_rows)
check("All 39 manual-review rows remain pending", bool(review_df["Manual_Decision"].eq("PENDING").all()))
print("Candidates with a unique Entrez-linked validation symbol (exploratory):",
      int(review_df["Unique_Entrez_Symbol_In_Limma"].astype(str).str.len().gt(0).sum()))
print("No exploratory candidates are added to the 640 result.")

# 5. Confirm 156 term / 11 marker output and Step23 files.
heading("STEP 5: PATHWAY/MARKER AND FIGURE-TABLE INTEGRITY")
pathways = read_csv("pathways")
markers = read_csv("markers")
themes = read_csv("themes")
check("156 original consensus pathway terms", len(pathways) == 156, str(len(pathways)))
check("11 representative genes", len(markers) == 11, str(len(markers)))
check("Five distinct biological themes", themes["Theme"].nunique() == 5,
      f"{themes['Theme'].nunique()} themes, {len(themes)} direction-specific rows")
check("Pathway analysis is supporting-gene replication, NOT independent enrichment",
      True, "Document this explicitly in the final report")
if "Marker" in markers.columns and "Adjusted_FDR" in markers.columns:
    mmp = markers.loc[markers["Marker"].astype(str).eq("MMP7")]
    if len(mmp) == 1:
        mmp_fdr = float(pd.to_numeric(mmp.iloc[0]["Adjusted_FDR"], errors="coerce"))
        check("MMP7 non-replication is preserved", mmp_fdr >= 0.05,
              f"Adjusted FDR={mmp_fdr:.5g}")
    else:
        check("MMP7 marker row present", False, f"rows={len(mmp)}")

if not STEP23.is_dir():
    check("Step23 output folder exists", False, str(STEP23))
    step23_files = []
else:
    step23_files = sorted(p for p in STEP23.rglob("*") if p.is_file())

pngs = [p for p in step23_files if p.suffix.lower() == ".png" and p.stem.startswith("Figure")]
pdfs = [p for p in step23_files if p.suffix.lower() == ".pdf" and p.stem.startswith("Figure")]
tables = [p for p in step23_files if p.suffix.lower() == ".csv" and p.stem.startswith("Step23_Table")]
check("Six PNG figures present", len(pngs) == 6, str(len(pngs)))
check("Six vector-PDF figure files present", len(pdfs) == 6, str(len(pdfs)))
check("Five CSV summary tables present", len(tables) == 5, str(len(tables)))
check("PNG/PDF figure stems agree", set(p.stem for p in pngs) == set(p.stem for p in pdfs))

for path in pngs:
    with path.open("rb") as stream:
        check("Valid PNG signature: " + path.name,
              stream.read(8) == b"\x89PNG\r\n\x1a\n")
for path in pdfs:
    with path.open("rb") as stream:
        check("Valid PDF header: " + path.name, stream.read(5) == b"%PDF-")

for path in step23_files:
    file_manifest.append({"Group": "Step23 output", "Key": path.stem,
                          "Relative_Path": str(path.relative_to(ROOT)),
                          "Bytes": path.stat().st_size, "SHA256": sha256(path)})

check("Manual visual inspection of Figures 2, 3 and 4",
      False, "Upload/open the actual figures before final publication sign-off", severity="REVIEW")
check("Sequence-level verification of historical probes",
      False, "49 of 51 historical mappings replicate statistically, but sequences were not verified",
      severity="LIMITATION")
check("Manual adjudication of 39 remaining candidate genes",
      False, "39 candidates must remain excluded from published replication counts until reviewed",
      severity="LIMITATION")

# 6. Save outputs and print clear scientific status.
heading("STEP 6: SAVE QC REPORT AND REVIEW TABLES")
files_out = {
    "checklist": OUT / "Step24_Data_Integrity_Checks.csv",
    "manual": OUT / "Step24_39_Unresolved_Manual_Review.csv",
    "manifest": OUT / "Step24_Inputs_And_Figures_SHA256_Manifest.csv",
    "report": OUT / "Step24_Final_QC_Report.json",
    "summary": OUT / "Step24_Scientific_Readiness_Summary.txt",
}
pd.DataFrame(checks).to_csv(files_out["checklist"], index=False)
review_df.to_csv(files_out["manual"], index=False)
pd.DataFrame(file_manifest).to_csv(files_out["manifest"], index=False)

blocking = [i for i in issues if i["Severity"] == "ERROR"]
report = {
    "analysis": "Phase 2, Step 24: final data QC and annotation review",
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "discovery_genes": int(len(integrated)),
    "exact_matched": exact,
    "historical_matched_provisional": hist,
    "measured_genes": int(len(measured)),
    "unmatched_genes": unmatched,
    "provisional_replicated": int(recorded_repl.sum()),
    "provisional_strong_replicated": strong_count,
    "spearman_discovery_vs_validation_adjusted": actual_r,
    "pending_manual_candidates": int(len(manual)),
    "exploratory_unique_entrez_candidates": int(
        review_df["Unique_Entrez_Symbol_In_Limma"].astype(str).str.len().gt(0).sum()),
    "pathway_terms_summarized": int(len(pathways)),
    "formal_independent_pathway_enrichment_performed": False,
    "probe_sequence_validation_performed": False,
    "visual_figure_review_performed": False,
    "figures_png": len(pngs),
    "figures_pdf": len(pdfs),
    "summary_tables": len(tables),
    "pass_checks": sum(x["Status"] == "PASS" for x in checks),
    "blocking_errors": blocking,
    "warnings_and_limitations": [i for i in issues if i["Severity"] != "ERROR"],
    "readiness": "DATA_QC_PASSED__REVIEW_ITEMS_PENDING" if not blocking else "DATA_QC_FAILED",
    "important_note": "640 is an annotation-supported provisional result. The 39 unresolved candidates are NOT included.",
}
files_out["report"].write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
summary = f"""PHASE 2 — STEP 24 SCIENTIFIC READINESS SUMMARY
==============================================
Gene-level data QC status: {report['readiness']}
Discovery signature: {len(integrated)} genes
Matched: {len(measured)} (exact {exact}; historical annotation-supported {hist})
Provisional replicated in both limma models: {int(recorded_repl.sum())}
Provisional strong replicated: {strong_count}
Remaining unmatched: {unmatched}
Additional accepted-probe gene-identity candidates pending manual adjudication: {len(manual)}
Discovery/validation adjusted logFC Spearman correlation: {actual_r:.5f}
Original consensus pathway terms descriptively evaluated: {len(pathways)}
Independent complete-pathway enrichment test performed: NO
Independent probe sequence-level specificity validation performed: NO
Figures visually reviewed against real data: NO (manual review required)

The 51 historical-symbol mappings are annotation-consistent; 49 meet the
cross-cohort direction and FDR criteria. They remain provisional because
probe sequences were not independently checked. No gene from the 39
unresolved Step 22 cases was added to the 640 provisional replications.

Manual tasks before publication sign-off:
1. Inspect Figures 2, 3 and 4 at full resolution and their captions.
2. Review any data QC errors above if present.
3. Independently validate the specificity/identity of historical probes
   where claims depend on them, or explicitly retain the limitation.
4. Review the 39 priority cases one by one using the exported review sheet;
   do not automatically change published replication counts.
5. Do not describe the 156 original pathway terms as independently enriched.
6. Report MMP7 as not meeting independent statistical replication.

Proceed to Step 25 (documentation and reproducibility archive) only with
these unresolved limitations explicitly stated.
"""
files_out["summary"].write_text(summary, encoding="utf-8")
for p in files_out.values():
    print("Saved:", p)

print("\n" + "=" * 78)
print("FINAL STEP 24 REPORT")
print("=" * 78)
print(f"Gene-level QC: {report['readiness']}")
print(f"Discovery 778 | measured {len(measured)} | provisional replicated {int(recorded_repl.sum())} | strong {strong_count}")
print(f"Remaining unmatched: {unmatched} | priority cases pending: {len(manual)}")
print(f"Spearman discovery/adjusted: {actual_r:.5f}")
print(f"Step23 files found: {len(pngs)} PNG, {len(pdfs)} PDF, {len(tables)} tables")
print(f"Blocking data/file errors: {len(blocking)}")
print("Output files saved: 5")
print("No annotations were automatically accepted; no previous counts were changed.")
print("NEXT: STEP 25 — FINAL REPORT AND REPRODUCIBILITY ARCHIVE")
if blocking:
    raise SystemExit("Step 24 flagged blocking QC errors. Review Step24_Data_Integrity_Checks.csv")
