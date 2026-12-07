"""Phase 2, Step 21 — discovery pathway-support-gene and theme replication.

Reads the actual Phase 1 35J consensus pathway support gene lists INSIDE the
archived Phase 1 ZIP and the integrated Phase 2 778-gene validation table.
Does not download, rerun differential expression, or pretend that directional
replication of a discovery-selected gene subset is independent pathway enrichment.

Python 3.12+; dependencies: pandas, numpy.
"""

from __future__ import annotations

from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
import hashlib
import json
import re
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]  # .../practice-project
STEP20 = ROOT / "Step20"
PHASE1_NAME = "Step18C_GSE19804_Project_Archive_WITH_NOTEBOOK.zip"
CORE_NAME = "35J_consensus_core_pathways.csv"
ALL_NAME = "35J_all_pathways.csv"

INTEGRATED = STEP20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv"
DISCOVERY = STEP20 / "Reference" / "GSE19804_35H_complete_comparison.csv"
VALIDATION = STEP20 / "Step20A2_Primary_vs_Adjusted.csv"

OUTPUTS = {
    "pathway_genes": STEP20 / "Step21_Pathway_Support_Gene_Replication.csv",
    "pathways": STEP20 / "Step21_Pathway_Support_Summary.csv",
    "themes": STEP20 / "Step21_Five_Themes_By_Direction.csv",
    "theme_genes": STEP20 / "Step21_Unique_Theme_Genes.csv",
    "markers": STEP20 / "Step21_Representative_Marker_Check.csv",
    "report": STEP20 / "Step21_Validation_Report.json",
}

# Verbatim biological-theme keywords used in Phase 1's Step 15B.34B.
# They organize terms descriptively; they do not prove pathway equivalence.
RULES = [
    ("Lung surfactant biology", r"surfactant|alveolar"),
    ("Cell cycle and mitosis", r"cell.?cycle|mitot|chromatid|chromosome segregation|spindle|prometaphase|g1/s|g2/m|apc/c|apc-cdc20|kinesin|pre-replication|e2f"),
    ("ECM and collagen remodeling", r"collagen|extracellular matrix|\becm\b|matrix organization|focal adhesion"),
    ("GPCR and chemokine signaling", r"gpcr|g[- ]protein|g alpha|chemokine|peptide ligand.binding|calcitonin.like ligand"),
    ("Vascular and hemostatic functions", r"angiogen|vascular|endothelial|hemostasis|platelet|coagulation|blood vessel"),
    ("Immune and inflammatory signaling", r"immune|inflamm|interleukin|cytokine|neutrophil|lymphocyte|il[- ]17|tnf signaling"),
]
THEME_DIRECTION = [
    ("Cell cycle and mitosis", "up"),
    ("ECM and collagen remodeling", "up"),
    ("Immune and inflammatory signaling", "down"),
    ("Vascular and hemostatic functions", "down"),
    ("GPCR and chemokine signaling", "down"),
]

# Phase 1 representative gene anchors discussed in the project.
# These are a *descriptive marker panel*, not complete pathway gene sets.
MARKERS = {
    "Cell cycle and mitosis": ["CCNB1", "CDC20", "BUB1B"],
    "ECM and collagen remodeling": ["COL10A1", "COL11A1", "MMP7"],
    "Immune and inflammatory signaling": ["IL6", "CXCR2"],
    "Vascular and hemostatic functions": ["CDH5"],
    "GPCR and chemokine signaling": ["EDNRB", "RAMP3"],
}


def require_columns(df: pd.DataFrame, fields: set[str], label: str) -> None:
    missing = fields.difference(df.columns)
    if missing:
        raise ValueError(f"{label}: missing columns {sorted(missing)}")


def bool_series(s: pd.Series) -> pd.Series:
    as_text = s.astype(str).str.strip().str.lower()
    bad = ~as_text.isin(["true", "false", "1", "0"])
    if bad.any():
        raise ValueError(f"Unexpected boolean values: {as_text.loc[bad].unique()[:5]}")
    return as_text.isin(["true", "1"])


def genes_from_semicolon(x: str) -> list[str]:
    if pd.isna(x):
        return []
    return sorted({g.strip() for g in str(x).split(";")
                   if g.strip() and g.strip().lower() != "nan"})


def locate_archive() -> Path:
    locations = [
        PROJECT / "phase 1" / "download-file" / PHASE1_NAME,
        PROJECT / "phase 1" / PHASE1_NAME,
    ]
    for path in locations:
        if path.is_file():
            return path
    matches = list(PROJECT.rglob(PHASE1_NAME))
    if not matches:
        raise FileNotFoundError(
            f"Could not find {PHASE1_NAME} inside {PROJECT}. "
            "Keep the original Phase 1 ZIP in 'phase 1/download-file' "
            "or restore it to the project folder. No extraction is needed."
        )
    if len(matches) > 1:
        raise ValueError(f"Multiple Phase 1 ZIP archives found: {matches}. Keep one.")
    return matches[0]


def load_archive_pathways(path: Path) -> tuple[pd.DataFrame, str, str]:
    with zipfile.ZipFile(path, "r") as bundle:
        names = [name for name in bundle.namelist() if not name.endswith("/")]
        for filename in (CORE_NAME, ALL_NAME):
            found = [n for n in names if Path(n.replace("\\", "/")).name.lower() == filename.lower()]
            if not found:
                continue
            if len(found) != 1:
                raise ValueError(f"Multiple {filename} entries inside archive: {found}")
            content = bundle.read(found[0])
            frame = pd.read_csv(BytesIO(content), low_memory=False)
            if filename == ALL_NAME:
                require_columns(frame, {"Consensus_3_and_strict"}, filename)
                frame = frame.loc[bool_series(frame["Consensus_3_and_strict"])].copy()
            require_columns(frame, {"Database", "Direction", "Term", "Strict_genes"}, filename)
            return frame, found[0], hashlib.sha256(content).hexdigest()
    raise FileNotFoundError(
        f"Neither {CORE_NAME} nor {ALL_NAME} was found inside {path}. "
        "Please report this message; Step 21 must use the original Phase 1 "
        "pathway-supporting-gene results rather than guessed pathway definitions."
    )


def classify_term(term: str, genes: list[str]) -> str:
    for theme, expression in RULES:
        if re.search(expression, term, flags=re.IGNORECASE):
            return theme
    # Same guarded special case as Step 15B.34B (descriptive, not statistical).
    if "protein digestion and absorption" in term.lower():
        if sum(g.upper().startswith("COL") for g in genes) >= 2:
            return "ECM and collagen remodeling"
    return "Other — manual review"


def number_or_nan(value) -> float:
    if pd.isna(value) or str(value).strip() == "":
        return float("nan")
    return float(value)


def main() -> None:
    print("=" * 74)
    print("STEP 21 — INDEPENDENT COHORT: PATHWAY-SUPPORTING GENES & FIVE THEMES")
    print("=" * 74)

    print("\n=== STEP 1: LOAD AND CHECK VERIFIED GENE-LEVEL RESULTS ===")
    for path in (INTEGRATED, DISCOVERY, VALIDATION):
        if not path.is_file():
            raise FileNotFoundError(f"Missing previous result: {path}")
    integrated = pd.read_csv(INTEGRATED, dtype={"Gene_Symbol": "string"}, low_memory=False)
    discovery = pd.read_csv(DISCOVERY, dtype={"gene_symbol": "string"}, low_memory=False)
    validation = pd.read_csv(VALIDATION, dtype={"Gene_Symbol": "string"}, low_memory=False)

    require_columns(integrated, {
        "Gene_Symbol", "Validation_Gene_Symbol", "Match_Type", "Discovery_logFC",
        "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR",
        "Replicated_Both_Models", "Strong_Replicated_Both_Models"
    }, INTEGRATED.name)
    require_columns(discovery, {
        "gene_symbol", "median_logFC", "median_FDR", "strict_robust_strong"
    }, DISCOVERY.name)
    require_columns(validation, {
        "Gene_Symbol", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"
    }, VALIDATION.name)
    for frame, key, label in ((integrated, "Gene_Symbol", "integrated"),
                               (discovery, "gene_symbol", "discovery"),
                               (validation, "Gene_Symbol", "validation")):
        if frame[key].isna().any() or frame[key].duplicated().any():
            raise ValueError(f"Duplicate/missing {key} in {label}")
    if (len(integrated), len(discovery), len(validation)) != (778, 21655, 24868):
        raise ValueError("File row counts no longer match validated Step 20")
    integrated["rep"] = bool_series(integrated["Replicated_Both_Models"])
    integrated["strong"] = bool_series(integrated["Strong_Replicated_Both_Models"])
    integrated["measured"] = integrated["Match_Type"].ne("UNMATCHED")
    if (int(integrated["rep"].sum()), int(integrated["strong"].sum()),
        int(integrated["measured"].sum())) != (640, 349, 694):
        raise ValueError("Integrated replication counts differ from Step 20B.4")
    discovery["robust"] = bool_series(discovery["strict_robust_strong"])
    if int(discovery["robust"].sum()) != 778:
        raise ValueError("Original discovery robust gene count is not 778")
    if set(discovery.loc[discovery["robust"], "gene_symbol"]) != set(integrated["Gene_Symbol"]):
        raise ValueError("Integrated gene IDs differ from original robust genes")
    lookup = integrated.set_index("Gene_Symbol")
    discovery_lookup = discovery.set_index("gene_symbol")
    validation_lookup = validation.set_index("Gene_Symbol")
    print("Discovery robust genes: 778 | matched: 694 | provisionally replicated: 640")
    print("STEP 1: PASS")

    print("\n=== STEP 2: READ ORIGINAL PHASE 1 PATHWAY CONSENSUS FROM ZIP ===")
    archive_path = locate_archive()
    pathways, member, member_hash = load_archive_pathways(archive_path)
    pathways["Database"] = pathways["Database"].astype(str).str.strip()
    pathways["Direction"] = pathways["Direction"].astype(str).str.strip().str.lower()
    pathways["Term"] = pathways["Term"].astype(str).str.strip()
    if not pathways["Direction"].isin(["up", "down"]).all():
        raise ValueError("Unexpected pathway direction in Phase 1 file")
    if pathways.duplicated(["Database", "Direction", "Term"]).any():
        raise ValueError("Duplicated database/direction/term entries in Phase 1 source")
    print("Phase 1 ZIP:", archive_path)
    print("Source member:", member)
    print("Consensus/strict pathway term rows:", len(pathways))
    print("STEP 2: PASS")

    print("\n=== STEP 3: SCORE ORIGINAL PATHWAY-SUPPORTING GENES ===")
    gene_rows: list[dict] = []
    pathway_rows: list[dict] = []
    for pathway in pathways.itertuples(index=False):
        source_genes = genes_from_semicolon(pathway.Strict_genes)
        theme = classify_term(pathway.Term, source_genes)
        pathway_id = f"{pathway.Database} || {pathway.Direction} || {pathway.Term}"
        rows = []
        for symbol in source_genes:
            on_signature = symbol in lookup.index
            row = {
                "Pathway_ID": pathway_id,
                "Database": pathway.Database,
                "Direction": pathway.Direction,
                "Theme": theme,
                "Term": pathway.Term,
                "Discovery_Gene": symbol,
                "In_778_Robust_Set": on_signature,
                "Measured_Validation": False,
                "Exact_Symbol": False,
                "Annotation_Supported_Symbol": False,
                "Match_Type": "OUTSIDE_778_SIGNATURE",
                "Validation_Gene": "",
                "Discovery_logFC": float("nan"),
                "Validation_Adjusted_logFC": float("nan"),
                "Validation_Adjusted_FDR": float("nan"),
                "Direction_Agreement": False,
                "Replicated_Both_Models": False,
                "Strong_Replicated_Both_Models": False,
            }
            if on_signature:
                g = lookup.loc[symbol]
                row.update({
                    "Measured_Validation": bool(g["measured"]),
                    "Exact_Symbol": str(g["Match_Type"]) == "EXACT_SYMBOL",
                    "Annotation_Supported_Symbol": str(g["Match_Type"]).startswith("HGNC_PREVIOUS_SYMBOL"),
                    "Match_Type": str(g["Match_Type"]),
                    "Validation_Gene": "" if pd.isna(g["Validation_Gene_Symbol"]) else str(g["Validation_Gene_Symbol"]),
                    "Discovery_logFC": number_or_nan(g["Discovery_logFC"]),
                    "Validation_Adjusted_logFC": number_or_nan(g["Adjusted_logFC"]),
                    "Validation_Adjusted_FDR": number_or_nan(g["Adjusted_FDR"]),
                    "Replicated_Both_Models": bool(g["rep"]),
                    "Strong_Replicated_Both_Models": bool(g["strong"]),
                })
                if bool(g["measured"]):
                    row["Direction_Agreement"] = bool(
                        np.sign(row["Discovery_logFC"]) ==
                        np.sign(row["Validation_Adjusted_logFC"])
                    )
            gene_rows.append(row)
            rows.append(row)
        n_signature = sum(r["In_778_Robust_Set"] for r in rows)
        n_measured = sum(r["Measured_Validation"] for r in rows)
        n_same = sum(r["Direction_Agreement"] for r in rows)
        n_rep = sum(r["Replicated_Both_Models"] for r in rows)
        n_strong = sum(r["Strong_Replicated_Both_Models"] for r in rows)
        source_fdr = number_or_nan(getattr(pathway, "median_FDR", float("nan")))
        pathway_rows.append({
            "Pathway_ID": pathway_id,
            "Database": pathway.Database,
            "Direction": pathway.Direction,
            "Theme": theme,
            "Term": pathway.Term,
            "Discovery_median_FDR": source_fdr,
            "Source_Strict_Support_Genes": len(source_genes),
            "Genes_in_778_signature": n_signature,
            "Outside_778_signature": len(source_genes) - n_signature,
            "Measured_in_validation": n_measured,
            "Same_direction_measured": n_same,
            "Replicated_both_models": n_rep,
            "Strong_replicated_both_models": n_strong,
            "Replicated_fraction_of_measured": n_rep / n_measured if n_measured else float("nan"),
            "Direction_agreement_fraction": n_same / n_measured if n_measured else float("nan"),
            "Support_Audit_Status": "EVALUATED" if n_measured else "NO_MEASURED_SUPPORT_GENES",
            "Test_Type": "DESCRIPTIVE_DISCOVERY_SELECTED_SUPPORT_GENES_NOT_FULL_PATHWAY_ENRICHMENT",
        })
    detailed = pd.DataFrame(gene_rows)
    per_pathway = pd.DataFrame(pathway_rows)
    if per_pathway.empty:
        raise ValueError("No pathways available for analysis")
    print("Pathway terms:", len(per_pathway))
    print("Total pathway–gene support relationships:", len(detailed))
    print("Pathways with >=1 measurable supporting gene:", int(per_pathway["Measured_in_validation"].gt(0).sum()))
    print("STEP 3: PASS")

    print("\n=== STEP 4: SUMMARIZE FIVE ORIGINAL BIOLOGICAL THEMES ===")
    # Each gene counts once per theme *and direction*, regardless of how many terms support it.
    unique = detailed.loc[
        detailed["Theme"].isin([name for name, _ in THEME_DIRECTION])
    ].drop_duplicates(["Theme", "Direction", "Discovery_Gene"]).copy()
    summaries = []
    for theme, original_direction in THEME_DIRECTION:
        for direction in ("up", "down"):
            members = unique.loc[(unique["Theme"] == theme) & (unique["Direction"] == direction)]
            terms = per_pathway.loc[(per_pathway["Theme"] == theme) & (per_pathway["Direction"] == direction)]
            n = len(members)
            measured = int(members["Measured_Validation"].sum()) if n else 0
            replicated = int(members["Replicated_Both_Models"].sum()) if n else 0
            exact_replicated = int((members["Replicated_Both_Models"] & members["Exact_Symbol"]).sum()) if n else 0
            hist_replicated = int((members["Replicated_Both_Models"] & members["Annotation_Supported_Symbol"]).sum()) if n else 0
            same = int(members["Direction_Agreement"].sum()) if n else 0
            summaries.append({
                "Theme": theme,
                "Pathway_Direction": direction,
                "Original_Dominant_Direction": original_direction,
                "Matches_Original_Dominant_Direction": direction == original_direction,
                "Consensus_Pathway_Terms": len(terms),
                "Unique_Discovery_Support_Genes": n,
                "Genes_Within_778_Robust": int(members["In_778_Robust_Set"].sum()) if n else 0,
                "Measurable_Genes": measured,
                "Same_Direction_Genes": same,
                "Replicated_Both_Models": replicated,
                "Replicated_Exact": exact_replicated,
                "Replicated_HGNC_Annotation_Supported": hist_replicated,
                "Strong_Replicated_Both_Models": int(members["Strong_Replicated_Both_Models"].sum()) if n else 0,
                "Directional_Agreement_Among_Measured": same / measured if measured else float("nan"),
                "Replication_Among_Measured": replicated / measured if measured else float("nan"),
                "Interpretation": "DESCRIPTIVE_ONLY_NO_INDEPENDENT_PATHWAY_FDR",
            })
    theme_df = pd.DataFrame(summaries)
    print("\nOriginal predominant theme directions:")
    print(theme_df.loc[theme_df["Matches_Original_Dominant_Direction"],
                       ["Theme", "Consensus_Pathway_Terms", "Measurable_Genes", "Replicated_Both_Models"]]
          .to_string(index=False))
    print("Note: different pathway terms may share genes; counts are not additive across themes.")
    print("STEP 4: PASS")

    print("\n=== STEP 5: CHECK ORIGINAL REPRESENTATIVE GENE MARKERS ===")
    marker_rows = []
    for theme, symbols in MARKERS.items():
        for symbol in symbols:
            discovery_available = symbol in discovery_lookup.index
            discovery_logfc = number_or_nan(discovery_lookup.loc[symbol, "median_logFC"]) if discovery_available else float("nan")
            robust = bool(discovery_lookup.loc[symbol, "robust"]) if discovery_available else False
            if symbol in lookup.index:
                g = lookup.loc[symbol]
                val_symbol = "" if pd.isna(g["Validation_Gene_Symbol"]) else str(g["Validation_Gene_Symbol"])
                match_type = str(g["Match_Type"])
                is_replicated_robust = bool(g["rep"])
            else:
                # For markers outside the 778, report exact validation matches only.
                # Do NOT silently claim HGNC mapping or 778-gene replication.
                val_symbol = symbol if symbol in validation_lookup.index else ""
                match_type = "EXACT_ONLY_OUTSIDE_778" if val_symbol else "NOT_FOUND_OUTSIDE_778"
                is_replicated_robust = False
            v = validation_lookup.loc[val_symbol] if val_symbol else None
            adj_fc = number_or_nan(v["Adjusted_logFC"]) if v is not None else float("nan")
            adj_fdr = number_or_nan(v["Adjusted_FDR"]) if v is not None else float("nan")
            primary_fc = number_or_nan(v["Primary_logFC"]) if v is not None else float("nan")
            primary_fdr = number_or_nan(v["Primary_FDR"]) if v is not None else float("nan")
            same = bool(np.isfinite(discovery_logfc) and np.isfinite(adj_fc) and np.sign(discovery_logfc) == np.sign(adj_fc))
            marker_rows.append({
                "Theme": theme,
                "Marker": symbol,
                "Discovery_Measured": discovery_available,
                "Within_778_Robust_Set": robust,
                "Discovery_logFC": discovery_logfc,
                "Validation_Symbol": val_symbol,
                "Match_Type": match_type,
                "Adjusted_logFC": adj_fc,
                "Adjusted_FDR": adj_fdr,
                "Same_Direction": same,
                "Validation_Primary_And_Adjusted_FDR_Significant": bool(
                    np.isfinite(primary_fdr) and np.isfinite(adj_fdr) and
                    primary_fdr < .05 and adj_fdr < .05
                ),
                "Replicated_Within_778_Definition": is_replicated_robust,
                "Marker_Result_Description": "Exploratory representative gene check; not pathway enrichment",
            })
    marker_df = pd.DataFrame(marker_rows)
    print(marker_df[["Marker", "Theme", "Within_778_Robust_Set", "Validation_Symbol", "Same_Direction", "Adjusted_FDR"]].to_string(index=False))
    print("STEP 5: PASS")

    print("\n=== STEP 6: SAVE RESULTS AND PROVENANCE ===")
    STEP20.mkdir(parents=True, exist_ok=True)
    detailed.to_csv(OUTPUTS["pathway_genes"], index=False)
    per_pathway.to_csv(OUTPUTS["pathways"], index=False)
    theme_df.to_csv(OUTPUTS["themes"], index=False)
    unique.to_csv(OUTPUTS["theme_genes"], index=False)
    marker_df.to_csv(OUTPUTS["markers"], index=False)
    report = {
        "step": 21,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "discovery_cohort": "GSE19804",
        "independent_validation_cohort": "GSE32863",
        "discovery_archive": str(archive_path),
        "discovery_pathway_member": member,
        "discovery_pathway_member_sha256": member_hash,
        "phase_2_integrated_sha256": hashlib.sha256(INTEGRATED.read_bytes()).hexdigest(),
        "pathway_terms": len(per_pathway),
        "pathways_with_measured_support": int(per_pathway["Measured_in_validation"].gt(0).sum()),
        "pathway_support_gene_relationships": len(detailed),
        "unique_theme_gene_direction_relationships": len(unique),
        "theme_directions": [
            {
                "theme": row["Theme"], "direction": row["Pathway_Direction"],
                "n_terms": int(row["Consensus_Pathway_Terms"]),
                "n_measured": int(row["Measurable_Genes"]),
                "n_replicated": int(row["Replicated_Both_Models"])
            }
            for row in summaries
        ],
        "method": "Descriptive same-direction/FDR replication of discovery-selected strict supporting genes from Phase 1 consensus pathways",
        "important_limitations": [
            "This is NOT independent enrichment of complete pathways in GSE32863; it tests replication of genes pre-selected using GSE19804.",
            "Pathway-supporting-gene sets can overlap, so pathway/theme results are not independent statistical tests.",
            "HGNC-recovered matches are annotation-supported but were not independently probe-sequence verified.",
            "Some strict supporting genes may not be among the 778 robust discovery genes; such genes are explicitly flagged rather than silently included.",
            "A formal pathway enrichment analysis on all validation DE results using a versioned full pathway-gene-set reference is needed for pathway-level statistical replication.",
            "The two validation limma models use the same patients and are not independent cohorts."
        ],
    }
    OUTPUTS["report"].write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    for file in OUTPUTS.values():
        print("Saved:", file)

    print("\n" + "=" * 74)
    print("FINAL STEP 21 REPORT")
    print("=" * 74)
    print("Discovery consensus pathway terms:", len(per_pathway))
    print("Terms with measurable supporting genes:", int(per_pathway["Measured_in_validation"].gt(0).sum()))
    print("Five expected biological theme directions:")
    for row in summaries:
        if row["Matches_Original_Dominant_Direction"]:
            print(f"  {row['Theme']} ({row['Pathway_Direction']}): "
                  f"{row['Replicated_Both_Models']}/{row['Measurable_Genes']} "
                  f"measurable support genes replicate; {row['Consensus_Pathway_Terms']} terms")
    print("Output files saved:", len(OUTPUTS))
    print("Formal independent pathway enrichment: NOT PERFORMED")
    print("Gene replication mapping status: PROVISIONAL, annotation-supported")
    print("STEP 21 COMPLETED — DISCOVERY PATHWAY-SUPPORT REPLICATION")


if __name__ == "__main__":
    main()
