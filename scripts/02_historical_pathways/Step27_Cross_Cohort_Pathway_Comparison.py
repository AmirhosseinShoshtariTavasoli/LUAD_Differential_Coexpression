"""Phase 3 — Step 27: conservative, independent cross-cohort pathway comparison.

Read-only comparison of:
  Phase 1 (via Phase 2 Step21): 156 discovery consensus pathway terms
  Phase 3 Step26A: full independently tested GSE32863 ORA pathways

Do not treat unshared term names across ontology releases as negative evidence,
or keyword grouping as formal theme-level enrichment. No downloads or DE reruns.
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import re
import unicodedata

import numpy as np
import pandas as pd

PHASE3 = Path(__file__).resolve().parents[1]
PROJECT = PHASE3.parent
STEP20 = PROJECT / "phase 2" / "step-19" / "Step20"
STEP26 = PHASE3 / "Results" / "Step26A"
OUT = PHASE3 / "Results" / "Step27"

DISCOVERY_FILE = STEP20 / "Step21_Pathway_Support_Summary.csv"
THEMES_FILE = STEP20 / "Step21_Five_Themes_By_Direction.csv"
ORA_FILE = STEP26 / "Step26A_All_ORA_Tests.csv"
ORA_REPORT = STEP26 / "Step26A_Report.json"

LIBRARY_MAP = {
    "go_bp": "GO_Biological_Process_2025",
    "go biological process": "GO_Biological_Process_2025",
    "go_biological_process_2025": "GO_Biological_Process_2025",
    "reactome": "Reactome_Pathways_2024",
    "reactome_pathways_2024": "Reactome_Pathways_2024",
    "kegg": "KEGG_2021_Human",
    "kegg_2021_human": "KEGG_2021_Human",
}

# Verbatim term classifiers from Phase 2 Step 21, except its gene-dependent
# "protein digestion and absorption" special case (not applicable to independent terms).
THEME_RULES = [
    ("Lung surfactant biology", r"surfactant|alveolar"),
    ("Cell cycle and mitosis", r"cell.?cycle|mitot|chromatid|chromosome segregation|spindle|prometaphase|g1/s|g2/m|apc/c|apc-cdc20|kinesin|pre-replication|e2f"),
    ("ECM and collagen remodeling", r"collagen|extracellular matrix|\becm\b|matrix organization|focal adhesion"),
    ("GPCR and chemokine signaling", r"gpcr|g[- ]protein|g alpha|chemokine|peptide ligand.binding|calcitonin.like ligand"),
    ("Vascular and hemostatic functions", r"angiogen|vascular|endothelial|hemostasis|platelet|coagulation|blood vessel"),
    ("Immune and inflammatory signaling", r"immune|inflamm|interleukin|cytokine|neutrophil|lymphocyte|il[- ]17|tnf signaling"),
]


def require_columns(df: pd.DataFrame, required: set[str], label: str) -> None:
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{label}: missing columns {sorted(missing)}")


def file_sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def normalized_term(value: object) -> str:
    s = unicodedata.normalize("NFKC", str(value)).strip().casefold()
    s = re.sub(r"\s+", " ", s)
    return s


def boolean_column(series: pd.Series, label: str) -> pd.Series:
    s = series.astype(str).str.strip().str.lower()
    if not s.isin({"true", "false", "1", "0"}).all():
        raise ValueError(f"{label}: unexpected values {s[~s.isin({'true','false','1','0'})].unique()[:5]}")
    return s.isin({"true", "1"})


def theme_for_term(term: str) -> str:
    for theme, pattern in THEME_RULES:
        if re.search(pattern, term, flags=re.IGNORECASE):
            return theme
    return "Other / unclassified by original keywords"


def read_inputs():
    for f in (DISCOVERY_FILE, THEMES_FILE, ORA_FILE, ORA_REPORT):
        if not f.is_file():
            raise FileNotFoundError(f"Missing required input: {f}")
        print(f"Found: {f.name} ({f.stat().st_size:,} bytes)")
    d = pd.read_csv(DISCOVERY_FILE, keep_default_na=False)
    t = pd.read_csv(THEMES_FILE, keep_default_na=False)
    o = pd.read_csv(ORA_FILE, keep_default_na=False)
    with ORA_REPORT.open(encoding="utf-8") as f:
        rep = json.load(f)
    require_columns(d, {"Database", "Direction", "Theme", "Term", "Discovery_median_FDR", "Pathway_ID"}, "Discovery pathways")
    require_columns(t, {"Theme", "Pathway_Direction", "Original_Dominant_Direction", "Matches_Original_Dominant_Direction", "Consensus_Pathway_Terms", "Measurable_Genes", "Replicated_Both_Models"}, "Five themes")
    require_columns(o, {"Library", "Direction", "Pathway", "P_Value", "BH_FDR", "Overlap_k", "Fold_Enrichment", "Significant"}, "Independent ORA")
    if len(d) != 156:
        raise ValueError(f"Expected 156 original pathway terms; found {len(d)}")
    if len(t) != 10:
        raise ValueError(f"Expected 10 theme-direction rows; found {len(t)}")
    if len(o) < 1000:
        raise ValueError("Too few independent ORA rows")
    if rep.get("Formal_Enrichment_Performed") is not True or rep.get("Dataset") != "GSE32863":
        raise ValueError("Step26A provenance report does not verify independent GSE32863 ORA")
    o["Significant"] = boolean_column(o["Significant"], "Independent ORA Significant")
    t["Matches_Original_Dominant_Direction"] = boolean_column(t["Matches_Original_Dominant_Direction"], "Original theme direction")
    for col in ("BH_FDR", "P_Value", "Fold_Enrichment", "Overlap_k"):
        o[col] = pd.to_numeric(o[col], errors="raise")
    if (o[["BH_FDR", "P_Value", "Fold_Enrichment", "Overlap_k"]].isna().any().any()
        or not np.isfinite(o[["BH_FDR", "P_Value", "Fold_Enrichment", "Overlap_k"]].to_numpy(dtype=float)).all()):
        raise ValueError("ORA numerical fields contain missing or non-finite values")
    if not o["BH_FDR"].between(0, 1).all() or not o["P_Value"].between(0, 1).all():
        raise ValueError("ORA P-values or FDR outside [0,1]")
    actual = (o["BH_FDR"] < 0.05) & (o["Overlap_k"] >= 3)
    if not (actual == o["Significant"]).all():
        raise ValueError("Independent ORA significance flags inconsistent with criteria")
    o["Direction"] = o["Direction"].astype(str).str.upper().str.strip()
    d["Direction"] = d["Direction"].astype(str).str.upper().str.strip()
    t["Pathway_Direction"] = t["Pathway_Direction"].astype(str).str.upper().str.strip()
    t["Original_Dominant_Direction"] = t["Original_Dominant_Direction"].astype(str).str.upper().str.strip()
    if not o["Direction"].isin({"UP", "DOWN"}).all() or not d["Direction"].isin({"UP", "DOWN"}).all():
        raise ValueError("Unexpected directions in original or validation pathways")
    o["Normalized_Term"] = o["Pathway"].map(normalized_term)
    d["Normalized_Term"] = d["Term"].map(normalized_term)
    d["Comparable_Library"] = d["Database"].astype(str).str.strip().str.casefold().map(LIBRARY_MAP)
    if d.duplicated(["Database", "Direction", "Normalized_Term"]).any():
        raise ValueError("Repeated discovery pathway labels within library/direction")
    if o.duplicated(["Library", "Direction", "Normalized_Term"]).any():
        # Do not silently select one if two original pathways collapse by case/whitespace.
        raise ValueError("Ambiguous independent ORA terms after conservative normalization")
    print(f"Discovery terms: {len(d)}; independent pathway tests: {len(o)}")
    print(f"Independent BH-significant tests: {int(o['Significant'].sum())}")
    if int(t.loc[t["Matches_Original_Dominant_Direction"], "Theme"].nunique()) != 5:
        raise ValueError("Could not identify all five original theme directions")
    return d, t, o, rep


def compare_terms(d: pd.DataFrame, o: pd.DataFrame) -> pd.DataFrame:
    by_key = {(r.Library, r.Direction, r.Normalized_Term): r for r in o.itertuples(index=False)}
    tested_libs = set(o["Library"].unique())
    records = []
    for src in d.itertuples(index=False):
        lib = src.Comparable_Library if isinstance(src.Comparable_Library, str) else ""
        direction = src.Direction
        opposite = "DOWN" if direction == "UP" else "UP"
        same = by_key.get((lib, direction, src.Normalized_Term))
        opp = by_key.get((lib, opposite, src.Normalized_Term))
        same_sig = bool(same.Significant) if same is not None else False
        opp_sig = bool(opp.Significant) if opp is not None else False
        if not lib or lib not in tested_libs:
            status = "LIBRARY_NOT_TESTED"
        elif same_sig and opp_sig:
            status = "SIGNIFICANT_IN_BOTH_VALIDATION_DIRECTIONS"
        elif same_sig:
            status = "EXACT_NAME_SAME_DIRECTION_SIGNIFICANT"
        elif opp_sig:
            status = "EXACT_NAME_OPPOSITE_DIRECTION_SIGNIFICANT_ONLY"
        elif same is not None:
            status = "EXACT_NAME_TESTED_NOT_SIGNIFICANT"
        elif opp is not None:
            status = "EXACT_NAME_ONLY_IN_OPPOSITE_DIRECTION"
        else:
            status = "NO_EXACT_NAME_MATCH_IN_TESTED_LIBRARY"
        records.append({
            "Discovery_Database": src.Database,
            "Discovery_Direction": direction,
            "Discovery_Term": src.Term,
            "Discovery_Theme": src.Theme,
            "Discovery_median_FDR": src.Discovery_median_FDR,
            "Validation_Library": lib if lib else "NOT_MAPPED",
            "Same_Direction_Tested": same is not None,
            "Same_Direction_BH_FDR": float(same.BH_FDR) if same is not None else np.nan,
            "Same_Direction_Overlap_k": int(same.Overlap_k) if same is not None else np.nan,
            "Same_Direction_Fold_Enrichment": float(same.Fold_Enrichment) if same is not None else np.nan,
            "Same_Direction_Significant": same_sig,
            "Opposite_Direction_Tested": opp is not None,
            "Opposite_Direction_BH_FDR": float(opp.BH_FDR) if opp is not None else np.nan,
            "Opposite_Direction_Significant": opp_sig,
            "Comparison_Status": status,
            "Term_Matching_Method": "CONSERVATIVE_CASE_AND_WHITESPACE_NORMALIZED_NAME_WITHIN_LIBRARY",
        })
    return pd.DataFrame(records)


def compare_themes(t: pd.DataFrame, o: pd.DataFrame):
    validation = o.copy()
    validation["Theme"] = validation["Pathway"].astype(str).map(theme_for_term)
    validation["Keyword_Classified_Only"] = True
    significant = validation[validation["Significant"]].copy()
    rows = []
    for original in t.loc[t["Matches_Original_Dominant_Direction"]].itertuples(index=False):
        theme = original.Theme
        direction = original.Original_Dominant_Direction
        opposite = "DOWN" if direction == "UP" else "UP"
        test = validation[validation["Theme"] == theme]
        expected = test[test["Direction"] == direction]
        reverse = test[test["Direction"] == opposite]
        rows.append({
            "Theme": theme,
            "Discovery_Expected_Direction": direction,
            "Discovery_Consensus_Terms": int(original.Consensus_Pathway_Terms),
            "Discovery_Support_Genes_Measured": int(original.Measurable_Genes),
            "Discovery_Support_Genes_Replicated": int(original.Replicated_Both_Models),
            "Validation_Tested_Keyword_Classified_Terms_In_Expected_Direction": int(len(expected)),
            "Validation_Significant_Keyword_Classified_Terms_Expected_Direction": int(expected["Significant"].sum()),
            "Validation_Significant_Keyword_Classified_Terms_Opposite_Direction": int(reverse["Significant"].sum()),
            "Validation_Distinct_Significant_Expected_Direction_Names": int(expected.loc[expected["Significant"], "Normalized_Term"].nunique()),
            "Descriptive_Directional_Support": "PRESENT" if expected["Significant"].any() else "NOT_DEMONSTRATED_BY_KEYWORDS",
            "Interpretation": "Descriptive keyword classification; NOT a formal enrichment test of the theme as a unit",
        })
    theme_table = pd.DataFrame(rows)
    if len(theme_table) != 5:
        raise ValueError("Theme summary does not contain five expected original themes")
    return theme_table, significant


def main():
    print("=" * 77)
    print("STEP 27 — CROSS-COHORT PATHWAY / BIOLOGICAL THEME COMPARISON")
    print("=" * 77)
    print("Exact within-library names + transparent descriptive theme evidence")
    print("No downloads; no new enrichment tests; no remapping")
    print("\n=== STEP 1: LOAD AND VALIDATE INPUT RESULTS ===")
    discovery, themes, ora, provenance = read_inputs()

    print("\n=== STEP 2: CONSERVATIVE ORIGINAL PATHWAY TERM MATCHING ===")
    compared = compare_terms(discovery, ora)
    counts = compared["Comparison_Status"].value_counts()
    for status, n in counts.items():
        print(f"  {status}: {n}")
    print("CAUTION: Differences between gene-set editions can prevent literal term matches.")
    print("A name match is not proof of identical pathway membership across releases.")

    print("\n=== STEP 3: INDEPENDENT VALIDATION-THEME EVIDENCE ===")
    theme_table, validation_sig = compare_themes(themes, ora)
    print(theme_table[[
        "Theme", "Discovery_Expected_Direction",
        "Validation_Significant_Keyword_Classified_Terms_Expected_Direction",
        "Validation_Significant_Keyword_Classified_Terms_Opposite_Direction"
    ]].to_string(index=False))

    print("\n=== STEP 4: EXPORT TRACEABLE RESULTS ===")
    OUT.mkdir(parents=True, exist_ok=True)
    input_files = [DISCOVERY_FILE, THEMES_FILE, ORA_FILE, ORA_REPORT]
    manifest = pd.DataFrame([{"File": str(f), "Bytes": f.stat().st_size, "SHA256": file_sha(f)} for f in input_files])
    exact = compared[compared["Same_Direction_Tested"] | compared["Opposite_Direction_Tested"]].copy()
    classified = validation_sig.loc[validation_sig["Theme"].isin(theme_table["Theme"])].copy()
    classified = classified.sort_values(["Theme", "Direction", "BH_FDR", "Pathway"])
    outputs = {
        "Step27_All_156_Discovery_Pathway_Comparisons.csv": compared,
        "Step27_Exact_Name_Validation_Matches.csv": exact,
        "Step27_Five_Theme_Independent_Evidence.csv": theme_table,
        "Step27_Significant_Validation_Terms_In_Themes.csv": classified,
        "Step27_Input_SHA256_Manifest.csv": manifest,
    }
    for name, df in outputs.items():
        df.to_csv(OUT / name, index=False)
        print(f"Saved: {name} ({len(df)} rows)")
    report = {
        "Analysis": "Step 27 conservative original/independent pathway comparison",
        "Timestamp_UTC": datetime.now(timezone.utc).isoformat(),
        "Discovery": "GSE19804 consensus pathway terms from Phase 2 Step 21",
        "Validation": "GSE32863 independent ORA from Phase 3 Step 26A",
        "Discovery_Terms": len(compared),
        "Validation_Tests": len(ora),
        "Validation_BH_Significant_Tests": int(ora["Significant"].sum()),
        "Comparison_Status_Counts": {str(k): int(v) for k, v in counts.items()},
        "Term_Matching": "Case and whitespace normalized term names within corresponding library; no fuzzy matching or assumed ontology equivalence",
        "Theme_Method": "Original Step 21 keyword rules applied independently to significant GSE32863 ORA names; descriptive only",
        "Five_Theme_Results": theme_table.to_dict(orient="records"),
        "Interpretation_Cautions": [
            "Library versions and pathway names may differ; non-matches are not evidence of failed biological replication",
            "Exact name matching does not guarantee identical gene-set membership across releases",
            "Significance is BH corrected within each validation library and expression direction, not across the whole analysis",
            "Keyword-assigned theme counts are descriptive, not independently tested theme FDR values",
            "Over-representation in a DOWN gene set does not establish pathway inhibition or causal activity",
            "This comparison does not revise Phase 2's 640 provisional gene-level replication count",
        ],
        "Inputs_SHA256": dict(zip(manifest["File"], manifest["SHA256"])),
    }
    (OUT / "Step27_Comparison_Report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    readme = """STEP 27 — CROSS-COHORT PATHWAY COMPARISON

Input: Phase 2 Step21 discovery consensus terms (156) and Phase 3 Step26A full independent ORA results.

1. EXACT-NAME COMPARISON: A discovery term is compared to the same-name term in the corresponding GO Biological Process, Reactome, or KEGG library, separately for UP and DOWN. Matching normalizes only case and whitespace. It does NOT equate changed nomenclature or gene sets across releases.
2. THEME COMPARISON: The original Step21 regex rules group validation pathway names descriptively into five biological themes. Multiple ontology terms may be redundant; the counts are not independent theme-level FDR tests.
3. CHANGED DATABASE RELEASES: A term missing from Step26A might have been renamed, removed, filtered by pathway size or symbol harmonization, or come from a different reference edition. Do not call it a negative replication without ontology/ID crosswalk and gene membership checks.
4. FDR: Step26A BH adjustment is within each library and direction; do not aggregate into one universal FDR claim.
5. The 640-gene replication result remains provisional and unchanged.
"""
    (OUT / "Step27_README.txt").write_text(readme, encoding="utf-8")
    print("Saved: Step27_Comparison_Report.json and Step27_README.txt")
    print("\n" + "=" * 77)
    print("FINAL STEP 27 REPORT")
    print("=" * 77)
    print(f"Discovery terms: {len(compared)}")
    print(f"Independent validation ORA tests: {len(ora)}")
    print(f"Independent BH-significant term tests: {int(ora['Significant'].sum())}")
    print(f"Exact-name matches, either direction: {len(exact)}")
    print(f"Same-direction significant exact-name matches: {int(compared['Same_Direction_Significant'].sum())}")
    print(f"Five-theme classifications: {len(theme_table)}")
    print("Output files: 5 CSV, 1 JSON, 1 README")
    print("Exact-name comparison and keyword theme evidence: DESCRIPTIVE, RELEASE-DEPENDENT")
    print(f"Output directory: {OUT}")
    print("STEP 27 COMPLETED — REVIEW COMPARABILITY BEFORE CLAIMING PATHWAY REPLICATION")


if __name__ == "__main__":
    main()
