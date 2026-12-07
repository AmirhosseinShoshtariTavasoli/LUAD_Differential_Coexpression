#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PHASE 2 — STEP 23
GSE19804 vs GSE32863: reproducible figures and descriptive tables.

Reads only the completed Step 20B.4, Step 21 and Step 22 CSV outputs.
Does NOT download data, rerun differential expression, or revise gene mappings.

Run from the project directory (or with an absolute script path):
    python Step23_Phase2_Figures_And_Tables.py

Outputs: ./Step23/ (six figures in PNG and vector PDF, five CSV tables,
                      captions, provenance/QA JSON, and a README).

Scientific definitions:
- Replicated: same-direction expression and FDR<0.05 in BOTH validation
  models, as defined in the integrated upstream analysis.
- 49 historical-symbol additions are annotation-supported, NOT independently
  probe-sequence verified; 640 is therefore PROVISIONAL.
- 'Pathway support' means replication of genes in discovery-derived pathway
  support lists, NOT independent pathway-enrichment significance.
"""

from __future__ import annotations

from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import textwrap

try:
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")  # Does not require a graphical display.
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
except ImportError as exc:
    raise SystemExit(
        f"Missing Python dependency: {exc}.\n"
        "Install with: python -m pip install pandas numpy matplotlib"
    ) from exc

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "Step20"
OUT = ROOT / "Step23"
FIG = OUT / "Figures"
TABLE = OUT / "Tables"

INPUTS = {
    "integrated": SOURCE / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv",
    "themes": SOURCE / "Step21_Five_Themes_By_Direction.csv",
    "pathways": SOURCE / "Step21_Pathway_Support_Summary.csv",
    "markers": SOURCE / "Step21_Representative_Marker_Check.csv",
    "unmatched": SOURCE / "Step22_All_84_Unmatched_Gene_Audit.csv",
}

EXACT = "EXACT_SYMBOL"
HIST = "HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED"
UNMATCHED = "UNMATCHED"

THEME_ORDER = [
    "Cell cycle and mitosis",
    "ECM and collagen remodeling",
    "Immune and inflammatory signaling",
    "Vascular and hemostatic functions",
    "GPCR and chemokine signaling",
]

C = {
    "navy": "#17324D",
    "blue": "#3979AD",
    "teal": "#258E82",
    "amber": "#D49A31",
    "light": "#A4B4C0",
    "gray": "#7F8C96",
    "red": "#B95751",
    "ink": "#263444",
    "grid": "#E3E9EE",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.titleweight": "semibold",
    "axes.labelsize": 10,
    "axes.labelcolor": C["ink"],
    "text.color": C["ink"],
    "xtick.color": C["ink"],
    "ytick.color": C["ink"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def require_columns(df: pd.DataFrame, keys: list[str], name: str) -> None:
    absent = [x for x in keys if x not in df.columns]
    if absent:
        raise ValueError(f"{name} missing columns: {absent}. Actual: {list(df.columns)}")


def read_csv(name: str, required: list[str]) -> pd.DataFrame:
    path = INPUTS[name]
    if not path.is_file():
        raise FileNotFoundError(f"Missing Step 23 input: {path}")
    data = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    data.columns = [c.strip() for c in data.columns]
    require_columns(data, required, path.name)
    print(f"Loaded: {path.name} ({len(data):,} rows)")
    return data


def bool_values(series: pd.Series, name: str) -> pd.Series:
    s = series.astype(str).str.strip().str.lower()
    true = {"true", "1", "yes", "y", "t"}
    false = {"false", "0", "no", "n", "f", "", "nan", "none"}
    invalid = sorted(set(s) - true - false)
    if invalid:
        raise ValueError(f"Unexpected boolean values in {name}: {invalid[:10]}")
    return s.isin(true)


def nums(df: pd.DataFrame, cols: list[str], *, allow_missing: bool = False) -> None:
    for col in cols:
        raw = df[col].astype(str).str.strip()
        values = pd.to_numeric(raw.replace({"": np.nan}), errors="coerce")
        if not allow_missing and values.isna().any():
            examples = df.index[values.isna()].tolist()[:5]
            raise ValueError(f"Missing/non-numeric {col} at rows: {examples}")
        bad = values.notna() & ~np.isfinite(values)
        if bad.any():
            raise ValueError(f"Non-finite values in {col}")
        df[col] = values


def check(cond: bool, message: str) -> None:
    if not bool(cond):
        raise ValueError("DATA QUALITY CHECK FAILED: " + message)


def write_table(df: pd.DataFrame, name: str) -> Path:
    path = TABLE / name
    df.to_csv(path, index=False, encoding="utf-8-sig")
    print("Saved table:", path.name)
    return path


def write_figure(fig, basename: str) -> None:
    fig.savefig(FIG / f"{basename}.png", dpi=320, bbox_inches="tight", pad_inches=0.16)
    fig.savefig(FIG / f"{basename}.pdf", bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print("Saved figure:", f"{basename}.png / .pdf")


def subtitle(fig, message: str, y: float = 0.02) -> None:
    fig.text(0.5, y, message, ha="center", va="center", fontsize=8.5, color=C["gray"])


def main() -> None:
    print("=" * 78)
    print("STEP 23 — PHASE 2 REPRODUCIBLE FIGURES AND DESCRIPTIVE TABLES")
    print("=" * 78)
    OUT.mkdir(exist_ok=True, parents=True)
    FIG.mkdir(exist_ok=True, parents=True)
    TABLE.mkdir(exist_ok=True, parents=True)

    print("\n=== STEP 1: LOAD INPUT DATA ===")
    genes = read_csv("integrated", [
        "Gene_Symbol", "Discovery_logFC", "Match_Type", "Validation_Gene_Symbol",
        "Adjusted_logFC", "Primary_FDR", "Adjusted_FDR",
        "Replicated_Both_Models", "Strong_Replicated_Both_Models",
    ])
    themes = read_csv("themes", [
        "Theme", "Original_Dominant_Direction", "Matches_Original_Dominant_Direction",
        "Consensus_Pathway_Terms", "Measurable_Genes", "Replicated_Both_Models",
        "Replicated_Exact", "Replicated_HGNC_Annotation_Supported",
    ])
    pathways = read_csv("pathways", [
        "Pathway_ID", "Database", "Direction", "Theme", "Term",
        "Measured_in_validation", "Replicated_both_models",
    ])
    markers = read_csv("markers", [
        "Theme", "Marker", "Discovery_logFC", "Validation_Symbol",
        "Adjusted_logFC", "Adjusted_FDR", "Same_Direction",
        "Validation_Primary_And_Adjusted_FDR_Significant", "Replicated_Within_778_Definition",
    ])
    unmatched = read_csv("unmatched", [
        "Discovery_Symbol", "Review_Class", "Candidate_Probe_Count",
        "Accepted_Candidate_Probe_Count", "Automatic_Gene_Recovery",
    ])

    print("\n=== STEP 2: VALIDATE INTEGRATED RESULTS ===")
    check(len(genes) == 778, f"Expected 778 discovery rows, got {len(genes)}")
    check(genes["Gene_Symbol"].is_unique, "Duplicate discovery gene symbols")
    check(set(genes["Match_Type"]).issubset({EXACT, HIST, UNMATCHED}),
          "Unexpected match type(s)")
    genes["rep"] = bool_values(genes["Replicated_Both_Models"], "Replicated_Both_Models")
    genes["strong"] = bool_values(genes["Strong_Replicated_Both_Models"],
                                   "Strong_Replicated_Both_Models")
    check(not (genes["strong"] & ~genes["rep"]).any(),
          "Strong replication without standard replication")
    match = genes["Match_Type"] != UNMATCHED
    check(not genes.loc[~match, "rep"].any(), "Unmatched genes marked as replicated")
    check(not genes.loc[match, "Validation_Gene_Symbol"].str.strip().eq("").any(),
          "Matched genes have blank validation symbols")
    check(genes.loc[match, "Validation_Gene_Symbol"].is_unique,
          "Duplicate validation gene symbol among integrated matches")
    nums(genes, ["Discovery_logFC"], allow_missing=False)
    nums(genes, ["Adjusted_logFC", "Primary_FDR", "Adjusted_FDR"], allow_missing=True)
    check(genes.loc[match, ["Adjusted_logFC", "Primary_FDR", "Adjusted_FDR"]].notna().all().all(),
          "Missing validation values for measured genes")
    valid = genes.loc[match].copy()
    actual = {
        "discovery": len(genes),
        "exact_matched": int((genes["Match_Type"] == EXACT).sum()),
        "historical_matched": int((genes["Match_Type"] == HIST).sum()),
        "unmatched": int((genes["Match_Type"] == UNMATCHED).sum()),
        "measured": int(match.sum()),
        "exact_replicated": int((genes["rep"] & (genes["Match_Type"] == EXACT)).sum()),
        "historical_replicated": int((genes["rep"] & (genes["Match_Type"] == HIST)).sum()),
        "replicated": int(genes["rep"].sum()),
        "strong_replicated": int(genes["strong"].sum()),
    }
    expected = {
        "discovery": 778,
        "exact_matched": 643,
        "historical_matched": 51,
        "unmatched": 84,
        "measured": 694,
        "exact_replicated": 591,
        "historical_replicated": 49,
        "replicated": 640,
        "strong_replicated": 349,
    }
    for key in expected:
        check(actual[key] == expected[key],
              f"{key}: expected {expected[key]}, found {actual[key]}")
    check(int((valid["rep"] & (
        (valid["Primary_FDR"] >= 0.05) | (valid["Adjusted_FDR"] >= 0.05)
    )).sum()) == 0, "Replicated flag conflicts with FDR threshold")
    same_direction = np.sign(valid["Discovery_logFC"]) == np.sign(valid["Adjusted_logFC"])
    check(not (valid["rep"].to_numpy() & ~same_direction.to_numpy()).any(),
          "Replicated genes contradict discovery/adjusted logFC directions")
    check(len(unmatched) == 84, "Step 22 audit must contain 84 rows")
    check(unmatched["Discovery_Symbol"].is_unique, "Repeated Step 22 genes")
    check(set(unmatched["Discovery_Symbol"]) ==
          set(genes.loc[~match, "Gene_Symbol"]),
          "Step 22 unmatched gene set differs from Step 20B.4")
    automatic = unmatched["Automatic_Gene_Recovery"].astype(str).str.strip().str.lower()
    check(not automatic.isin({"true", "1", "yes", "y", "recovered", "automatic"}).any(),
          "Step 22 unexpectedly reports automatically recovered genes")
    spearman = float(valid["Discovery_logFC"].corr(valid["Adjusted_logFC"], method="spearman"))
    check(np.isfinite(spearman), "Undefined cross-platform Spearman correlation")
    print("Validated:", actual)
    print("Spearman (discovery/adjusted):", round(spearman, 5))

    print("\n=== STEP 3: VERIFY THEME, PATHWAY AND MARKER RESULTS ===")
    themes["dominant"] = bool_values(
        themes["Matches_Original_Dominant_Direction"],
        "Matches_Original_Dominant_Direction"
    )
    dominant = themes.loc[themes["dominant"]].copy()
    check(len(dominant) == 5, f"Expected 5 dominant-direction theme rows, got {len(dominant)}")
    check(set(dominant["Theme"]) == set(THEME_ORDER),
          "Dominant-direction themes don't match the five discovery themes")
    nums(dominant, [
        "Measurable_Genes", "Replicated_Both_Models", "Replicated_Exact",
        "Replicated_HGNC_Annotation_Supported", "Consensus_Pathway_Terms",
    ])
    for _, row in dominant.iterrows():
        check(int(row["Replicated_Both_Models"]) <= int(row["Measurable_Genes"]),
              f"Theme replication exceeds measured genes: {row['Theme']}")
        check(int(row["Replicated_Exact"]) +
              int(row["Replicated_HGNC_Annotation_Supported"]) ==
              int(row["Replicated_Both_Models"]),
              f"Exact+historical discrepancy for theme {row['Theme']}")
    dominant["Theme"] = pd.Categorical(dominant["Theme"], THEME_ORDER, ordered=True)
    dominant = dominant.sort_values("Theme").reset_index(drop=True)
    dominant["Replication_Percent_Of_Measured"] = (
        100.0 * dominant["Replicated_Both_Models"] / dominant["Measurable_Genes"]
    )

    check(len(pathways) == 156, f"Expected 156 original consensus pathway terms, got {len(pathways)}")
    nums(pathways, ["Measured_in_validation", "Replicated_both_models"])
    check((pathways["Measured_in_validation"] > 0).all(),
          "Unexpected pathway term with zero measured supporting genes")
    check((pathways["Replicated_both_models"] <= pathways["Measured_in_validation"]).all(),
          "Pathway supporting gene counts are inconsistent")
    pathways["Supporting_Gene_Replication_Fraction"] = (
        pathways["Replicated_both_models"] / pathways["Measured_in_validation"]
    )
    check(len(markers) == 11, f"Expected 11 representative markers, got {len(markers)}")
    check(markers["Marker"].is_unique, "Duplicate representative markers")
    nums(markers, ["Discovery_logFC", "Adjusted_logFC", "Adjusted_FDR"])
    markers["rep"] = bool_values(markers["Replicated_Within_778_Definition"],
                                  "Replicated_Within_778_Definition")
    markers["same_direction"] = bool_values(markers["Same_Direction"], "Same_Direction")
    markers["validation_fdr_both"] = bool_values(
        markers["Validation_Primary_And_Adjusted_FDR_Significant"],
        "Validation_Primary_And_Adjusted_FDR_Significant"
    )
    check(not ((markers["rep"] & ~markers["validation_fdr_both"]) |
               (markers["rep"] & ~markers["same_direction"])).any(),
          "Replicated marker missing direction/FDR support")
    check(int(markers["rep"].sum()) == 10 and
          set(markers.loc[~markers["rep"], "Marker"]) == {"MMP7"},
          "Marker audit differs from Step 21 reported results")

    accepted_statuses = {
        "ACCEPTED_HGNC_ENTREZ_EVIDENCE__MANUAL_REVIEW",
        "ACCEPTED_ALIAS_ONLY_EVIDENCE__MANUAL_REVIEW",
    }
    excluded_status = "ANNOTATED_PROBES_ALL_EXCLUDED__NOT_MEASURED_IN_FINAL_MATRIX"
    other_statuses = {
        "NO_HGNC_LINK_OR_MATCHING_PROBE_ANNOTATION",
        "NO_MATCHING_PROBE_IN_EXPORTED_ANNOTATION",
        "HGNC_ALIAS_AMBIGUITY__NO_SUPPORTED_PROBE",
    }
    check(set(unmatched["Review_Class"]).issubset(
        accepted_statuses | {excluded_status} | other_statuses
    ), "Unexpected Step 22 review classification")
    accepted_n = int(unmatched["Review_Class"].isin(accepted_statuses).sum())
    excluded_n = int((unmatched["Review_Class"] == excluded_status).sum())
    no_probe_n = int(unmatched["Review_Class"].isin(other_statuses).sum())
    check((accepted_n, excluded_n, no_probe_n) == (39, 4, 41),
          "Expected 39 accepted-probe candidates, 4 excluded-only, 41 other")

    print("Original pathway terms:", len(pathways))
    print("Representative markers replicated:", int(markers["rep"].sum()), "/ 11")
    print("Unmatched audit: 39 accepted candidates, 4 excluded-only, 41 without supported probes")

    print("\n=== STEP 4: EXPORT DESCRIPTIVE TABLES ===")
    summary_rows = [
        ("Strictly robust discovery genes", 778, 778, 100.0,
         "GSE19804 discovery signature"),
        ("Measurable by exact gene symbol", 643, 778, 100 * 643 / 778,
         "Exact cross-platform symbol match"),
        ("Additional annotation-supported matches", 51, 778, 100 * 51 / 778,
         "Historical HGNC symbol + probe annotation; not sequence verified"),
        ("Total measurable discovery genes", 694, 778, 100 * 694 / 778,
         "Exact and historical matches"),
        ("Exact-symbol replicated genes", 591, 643, 100 * 591 / 643,
         "Same direction and both validation FDR values <0.05"),
        ("Additional historically mapped replications", 49, 51, 100 * 49 / 51,
         "Annotation-supported; not sequence verified"),
        ("Combined provisional replications", 640, 694, 100 * 640 / 694,
         "Independent validation cohort; two models on same 57 patients"),
        ("Combined strong provisional replications", 349, 694, 100 * 349 / 694,
         "Upstream strong criteria in both models"),
        ("Unmatched after harmonization", 84, 778, 100 * 84 / 778,
         "No accepted integrated mapping"),
        ("Unmatched with candidate accepted probes", 39, 84, 100 * 39 / 84,
         "Manual gene identity review required; no gene automatically recovered"),
    ]
    tbl1 = pd.DataFrame(summary_rows, columns=[
        "Metric", "Count", "Denominator", "Percent", "Interpretation"
    ])
    write_table(tbl1, "Step23_Table1_Cross_Cohort_Replication.csv")
    theme_cols = [
        "Theme", "Original_Dominant_Direction", "Consensus_Pathway_Terms",
        "Measurable_Genes", "Replicated_Exact",
        "Replicated_HGNC_Annotation_Supported", "Replicated_Both_Models",
        "Replication_Percent_Of_Measured",
    ]
    write_table(dominant[theme_cols], "Step23_Table2_Five_Theme_Replication.csv")
    marker_tbl = markers[[
        "Theme", "Marker", "Discovery_logFC", "Validation_Symbol",
        "Adjusted_logFC", "Adjusted_FDR", "same_direction", "validation_fdr_both", "rep"
    ]].rename(columns={
        "same_direction": "Same_Direction",
        "validation_fdr_both": "Significant_Both_Validation_Models",
        "rep": "Replicated_Within_Discovery_778",
    })
    write_table(marker_tbl, "Step23_Table3_Representative_Genes.csv")
    audit_tbl = pd.DataFrame([
        ("Accepted-probe candidate: manual verification pending", accepted_n),
        ("Candidates only among excluded probes", excluded_n),
        ("No supported matching probe annotation", no_probe_n),
    ], columns=["Review_Group", "Gene_Count"])
    write_table(audit_tbl, "Step23_Table4_Unmatched_Annotation_Status.csv")
    pathway_tbl = pathways[[
        "Pathway_ID", "Database", "Direction", "Theme", "Term",
        "Measured_in_validation", "Replicated_both_models",
        "Supporting_Gene_Replication_Fraction"
    ]].copy()
    write_table(pathway_tbl, "Step23_Table5_Pathway_Support_Descriptive.csv")

    print("\n=== STEP 5: GENERATE SIX FIGURES (PNG + VECTOR PDF) ===")
    # Figure 1 — discovery signature accounting, categories are disjoint.
    fig, ax = plt.subplots(figsize=(11.2, 3.35))
    sections = [
        ("Exact-symbol\nreplicated", actual["exact_replicated"], C["blue"]),
        ("Historically mapped\nreplicated*", actual["historical_replicated"], C["teal"]),
        ("Matched, not\nreplicated", actual["measured"] - actual["replicated"], C["amber"]),
        ("Unmatched", actual["unmatched"], C["light"]),
    ]
    left = 0
    for label, count, color in sections:
        ax.barh([0], [count], left=left, color=color, height=0.56,
                edgecolor="white", linewidth=1)
        center = left + count / 2
        if count >= 70:
            ax.text(center, 0, str(count), ha="center", va="center",
                    fontsize=12, weight="bold", color="white" if color != C["light"] else C["ink"])
        else:
            ax.annotate(str(count), xy=(center, 0.02), xytext=(center, 0.50),
                        ha="center", va="center", fontsize=10, weight="bold",
                        arrowprops=dict(arrowstyle="-", color=C["gray"], lw=1))
        left += count
    ax.set_xlim(0, 778)
    ax.set_ylim(-0.65, 0.9)
    ax.set_yticks([])
    ax.set_xlabel("Genes in the original GSE19804 robust signature (n=778)")
    ax.set_title("Cross-cohort replication: accounting for all 778 discovery genes", pad=15)
    ax.spines["left"].set_visible(False)
    legend = [Patch(color=color, label=f"{label.replace(chr(10), ' ')}: {count}")
              for label, count, color in sections]
    ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, -0.22),
              ncol=2, frameon=False, fontsize=9)
    ax.text(0.01, 0.96,
            "*Historical-symbol evidence: HGNC/probe annotation-supported; sequence not verified.",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.5, color=C["gray"])
    write_figure(fig, "Figure1_778_Gene_Replication_Accounting")

    # Figure 2 — cross-cohort fold-change concordance.
    fig, ax = plt.subplots(figsize=(7.7, 6.7))
    group_non = valid.loc[~valid["rep"]]
    group_exact = valid.loc[valid["rep"] & (valid["Match_Type"] == EXACT)]
    group_hist = valid.loc[valid["rep"] & (valid["Match_Type"] == HIST)]
    ax.scatter(group_non["Discovery_logFC"], group_non["Adjusted_logFC"],
               c=C["light"], s=27, alpha=0.72, marker="x", label=f"Measured, not replicated (n={len(group_non)})")
    ax.scatter(group_exact["Discovery_logFC"], group_exact["Adjusted_logFC"],
               c=C["blue"], s=23, alpha=0.57, linewidths=0,
               label=f"Exact-symbol replicated (n={len(group_exact)})")
    ax.scatter(group_hist["Discovery_logFC"], group_hist["Adjusted_logFC"],
               c=C["teal"], s=35, alpha=0.86, marker="^", edgecolors="white", linewidths=0.3,
               label=f"Historical-symbol replicated* (n={len(group_hist)})")
    ax.axhline(0, color=C["gray"], lw=0.9, alpha=0.8)
    ax.axvline(0, color=C["gray"], lw=0.9, alpha=0.8)
    lo = float(min(valid["Discovery_logFC"].min(), valid["Adjusted_logFC"].min()))
    hi = float(max(valid["Discovery_logFC"].max(), valid["Adjusted_logFC"].max()))
    ax.plot([lo, hi], [lo, hi], color=C["gray"], lw=1, ls="--", alpha=0.55,
            label="Equal log2FC reference")
    ax.set_xlabel("GSE19804 discovery log2 fold change")
    ax.set_ylabel("GSE32863 adjusted log2 fold change")
    ax.set_title("Effect-direction consistency between independent cohorts", pad=12)
    ax.text(0.02, 0.98, f"n={len(valid)} measured genes\nSpearman rho={spearman:.3f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=10,
            bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=C["grid"], alpha=0.95))
    ax.legend(loc="lower right", fontsize=8.5, frameon=False)
    ax.grid(color=C["grid"], alpha=0.6, lw=0.6)
    subtitle(fig, "*Historical-symbol evidence is annotation-supported, not sequence-verified. Fold changes are platform dependent.", y=-0.025)
    write_figure(fig, "Figure2_Discovery_vs_Validation_log2FC")

    # Figure 3 — dominant directions for the five original biological themes.
    fig, ax = plt.subplots(figsize=(11.2, 5.2))
    dplot = dominant.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(dplot))
    colors = [C["blue"] if str(x).strip().lower().startswith("up") else C["teal"]
              for x in dplot["Original_Dominant_Direction"]]
    ax.barh(y, dplot["Replication_Percent_Of_Measured"], color=colors,
            height=0.62, alpha=0.92)
    for i, row in dplot.iterrows():
        pct = row["Replication_Percent_Of_Measured"]
        ax.text(min(pct + 1.2, 102), i,
                f"{int(row['Replicated_Both_Models'])}/{int(row['Measurable_Genes'])} ({pct:.1f}%)",
                va="center", ha="left", fontsize=9)
    ax.set_yticks(y, [f"{name}  ({'UP' if str(direction).lower().startswith('up') else 'DOWN'})"
                       for name, direction in zip(dplot["Theme"], dplot["Original_Dominant_Direction"])])
    ax.set_xlim(0, 122)
    ax.set_xticks(np.arange(0, 101, 20))
    ax.set_xlabel("Supporting genes replicated among those measured (%)")
    ax.set_title("Replication of discovery pathway-supporting genes by biological theme", pad=14)
    ax.grid(axis="x", color=C["grid"], lw=0.7)
    ax.set_axisbelow(True)
    subtitle(fig, "Genes may support multiple terms/themes; this is NOT independent pathway enrichment.", y=-0.02)
    write_figure(fig, "Figure3_Five_Biological_Themes")

    # Figure 4 — direction and significance among 11 representative genes.
    mm = markers.copy()
    mm["Theme"] = pd.Categorical(mm["Theme"], THEME_ORDER, ordered=True)
    mm = mm.sort_values(["Theme", "Marker"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(9.6, 6.8))
    pos = np.arange(len(mm))[::-1]
    ax.hlines(pos, mm["Discovery_logFC"].values,
              mm["Adjusted_logFC"].values, lw=1.5, colors=C["light"], alpha=0.95)
    ax.scatter(mm["Discovery_logFC"], pos, marker="o", s=58,
               edgecolor="white", linewidth=0.6, color=C["blue"], zorder=3,
               label="Discovery log2FC")
    for i, row in mm.iterrows():
        color = C["teal"] if row["rep"] else C["red"]
        ax.scatter(row["Adjusted_logFC"], pos[i], marker="D", s=50,
                   edgecolor="white", linewidth=0.6, color=color, zorder=4)
        if not row["rep"]:
            ax.annotate(f"FDR={row['Adjusted_FDR']:.3g} (not replicated)",
                        xy=(row["Adjusted_logFC"], pos[i]),
                        xytext=(7, -13), textcoords="offset points", fontsize=8.2,
                        color=C["red"])
    ax.axvline(0, color=C["gray"], lw=1)
    ax.set_yticks(pos, [str(x) for x in mm["Marker"]])
    ax.set_xlabel("Tumor vs normal log2 fold change")
    ax.set_title("Representative genes: discovery vs adjusted validation effects", pad=14)
    ax.grid(axis="x", color=C["grid"], lw=0.7)
    ax.set_axisbelow(True)
    ax.legend(handles=[
        Line2D([0], [0], color=C["blue"], marker="o", lw=0, markersize=8,
               label="GSE19804 discovery"),
        Line2D([0], [0], color=C["teal"], marker="D", lw=0, markersize=7,
               label="GSE32863 replicated"),
        Line2D([0], [0], color=C["red"], marker="D", lw=0, markersize=7,
               label="GSE32863 not replicated"),
    ], frameon=False, fontsize=8.5, loc="lower right")
    subtitle(fig, "Replication requires matching direction and FDR<0.05 in both validation models.", y=-0.025)
    write_figure(fig, "Figure4_Eleven_Representative_Markers")

    # Figure 5 — unresolved annotation classification from Step 22.
    fig, ax = plt.subplots(figsize=(10.5, 3.75))
    ann_labels = [
        "Accepted-probe candidates\n(manual identity review)",
        "Candidate probes excluded\nduring preprocessing",
        "No supported matching\nprobe annotation",
    ]
    ann_counts = [accepted_n, excluded_n, no_probe_n]
    ann_colors = [C["blue"], C["amber"], C["gray"]]
    yp = np.arange(3)[::-1]
    ax.barh(yp, ann_counts, height=0.58, color=ann_colors, alpha=0.9)
    for y0, n in zip(yp, ann_counts):
        ax.text(n + 0.8, y0, str(n), ha="left", va="center", fontsize=11, weight="bold")
    ax.set_yticks(yp, ann_labels)
    ax.set_xlim(0, 50)
    ax.set_xlabel("Genes among the 84 unresolved discovery genes")
    ax.set_title("Remaining unmatched genes: annotation evidence and limitations", pad=14)
    ax.grid(axis="x", color=C["grid"])
    ax.set_axisbelow(True)
    subtitle(fig, "39 candidates are NOT included in the 640 provisional replications; manual review remains necessary.", y=-0.06)
    write_figure(fig, "Figure5_Remaining_84_Annotation_Audit")

    # Figure 6 — descriptive distribution of support-gene replication by term.
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    fraction = pathways["Supporting_Gene_Replication_Fraction"].to_numpy() * 100
    bins = np.linspace(0, 100, 11)
    ax.hist(fraction, bins=bins, color=C["blue"], alpha=0.85,
            edgecolor="white", linewidth=1)
    ax.axvline(float(np.median(fraction)), color=C["teal"], lw=1.7,
               ls="--", label=f"Median: {float(np.median(fraction)):.1f}%")
    ax.set_xlim(0, 100)
    ax.set_xlabel("Replicated supporting genes / measurable supporting genes (%)")
    ax.set_ylabel("Number of original consensus pathway terms")
    ax.set_title("Descriptive support-gene replication across 156 pathway terms", pad=15)
    ax.legend(frameon=False)
    ax.grid(axis="y", color=C["grid"])
    ax.set_axisbelow(True)
    subtitle(fig, "Pathway terms overlap and have different gene denominators; this does NOT show independent enrichment.", y=-0.025)
    write_figure(fig, "Figure6_Consensus_Pathway_Support_Distribution")

    print("\n=== STEP 6: SAVE CAPTIONS AND PROVENANCE ===")
    caption_text = """STEP 23 — DRAFT FIGURE CAPTIONS / INTERPRETATION LIMITATIONS

Figure 1. Accounting for the 778 robust discovery genes from GSE19804 after
comparison with GSE32863. Categories are mutually exclusive: 591 exact-symbol
replications, 49 additional HGNC/probe-annotation-supported replications, 54
measured genes not meeting both-model replication criteria, and 84 unmatched
genes. Historical mappings have not been independently sequence-verified.

Figure 2. Cross-cohort log2 fold-change agreement among 694 measurable discovery
genes, comparing the original GSE19804 estimates against the beadchip-adjusted
GSE32863 estimates. Spearman correlation is computed over the plotted genes.
The dashed diagonal is a visual reference, not an expectation that effect
magnitudes must match across different expression-array platforms.

Figure 3. Percentage of measurable discovery pathway-supporting genes that
satisfy same-direction and FDR<0.05 in both GSE32863 models, grouped into the
five original dominant biological themes. Theme membership may overlap. This
is not an independent gene-set enrichment test and does not provide new
pathway-level enrichment p-values.

Figure 4. Log2 fold-change agreement in the original 11 representative markers.
Of 11 markers, 10 satisfy the original cross-cohort replication criterion;
MMP7 shows concordant direction but fails adjusted validation FDR<0.05.

Figure 5. Annotation evidence among the 84 currently unmatched discovery genes.
Thirty-nine have potentially relevant retained probe evidence requiring manual
identity review, four have only excluded probe candidates, and 41 have no
supported matching probe annotation in the existing export. These are not
additional validated genes.

Figure 6. Distribution, across 156 original consensus pathway terms, of the
fraction of each term's measurable discovery-supporting genes that replicate
in GSE32863. Term lists overlap, and the denominator varies by term. This
is a descriptive replication summary, NOT independent pathway enrichment.

GENERAL LIMITATIONS
* The GSE32863 primary and technical-adjusted analyses use the same cohort
  (57 matched patient pairs), not two independent cohorts.
* The 49 historical-symbol replications are annotation-supported provisional
  mappings; probe-sequence-specific confirmation was not performed.
* Step 22's 39 accepted-probe candidates remain unresolved and are excluded
  from the integrated 640-gene replication count.
* FDR-based gene replication reflects the previously established upstream
  differential-expression models; this script performs no new DE inference.
"""
    (OUT / "Step23_Figure_Captions_And_Limitations.txt").write_text(
        caption_text, encoding="utf-8"
    )
    provenance = {
        "step": 23,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "analysis": "GSE19804/GSE32863 descriptive replication visualization",
        "counts": actual,
        "cross_platform_adjusted_logFC_spearman": spearman,
        "original_pathway_terms": len(pathways),
        "representative_markers": len(markers),
        "replicated_representative_markers": int(markers["rep"].sum()),
        "unreplicated_marker_names": markers.loc[~markers["rep"], "Marker"].tolist(),
        "remaining_unmatched_audit": {
            "accepted_probe_candidates_review_only": accepted_n,
            "excluded_probe_only": excluded_n,
            "no_supported_matching_probe_annotation": no_probe_n,
        },
        "limitations": [
            "640 gene replications provisional: 49 historical mappings lack sequence-level verification",
            "GSE32863 primary and adjusted models refer to same 57 matched pairs",
            "39 Step 22 probe candidates were not added to integrated matches",
            "156 original pathway terms evaluated descriptively; no independent pathway enrichment",
        ],
        "input_files": {
            name: {
                "file": str(path),
                "sha256": sha256(path.read_bytes()).hexdigest(),
                "bytes": path.stat().st_size,
            } for name, path in INPUTS.items()
        },
        "outputs": {
            "figures_png": sorted(x.name for x in FIG.glob("*.png")),
            "figures_pdf": sorted(x.name for x in FIG.glob("*.pdf")),
            "tables_csv": sorted(x.name for x in TABLE.glob("*.csv")),
        },
    }
    (OUT / "Step23_Provenance_And_QA_Report.json").write_text(
        json.dumps(provenance, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    readme = textwrap.dedent("""
        PHASE 2 — STEP 23 — OUTPUT INDEX
        =================================

        Figures/ : Six figures, each in high-resolution PNG (320 dpi) and
                   vector PDF (Matplotlib native text/vectors).
        Tables/  : Five reproducible descriptive CSV tables.
        Step23_Figure_Captions_And_Limitations.txt : Suggested captions and limitations.
        Step23_Provenance_And_QA_Report.json : Checks, summary counts, and SHA256 hashes.

        FIGURE INDEX
        1  778-gene accounting: exact vs historical vs unreplicated vs unmatched
        2  Discovery-vs-validation log2 fold-change scatter
        3  Five biological themes: supporting-gene replication
        4  Eleven representative gene markers (including MMP7 exception)
        5  Annotation status for remaining 84 unmatched genes
        6  Distribution of supporting-gene replication across 156 terms

        THIS IS A DESCRIPTIVE VISUALIZATION STEP, NOT A NEW ANALYSIS.
        The 640-gene total is provisional. No independent pathway enrichment,
        sequence-level probe validation or further remapping is performed.
    """).strip() + "\n"
    (OUT / "README_Step23.txt").write_text(readme, encoding="utf-8")

    print("\n" + "=" * 78)
    print("FINAL STEP 23 REPORT")
    print("=" * 78)
    print(f"Discovery robust genes: {actual['discovery']}")
    print(f"Matched genes: {actual['measured']} (exact {actual['exact_matched']}, historical {actual['historical_matched']})")
    print(f"Provisional replicated genes: {actual['replicated']} (exact {actual['exact_replicated']}, historical {actual['historical_replicated']})")
    print(f"Strong provisional replications: {actual['strong_replicated']}")
    print(f"Unmatched discovery genes: {actual['unmatched']}")
    print(f"Discovery/validation adjusted Spearman: {spearman:.5f}")
    print(f"Consensus terms summarized (not newly enriched): {len(pathways)}")
    print(f"Representative markers replicated: {int(markers['rep'].sum())} / {len(markers)}")
    print(f"Unmatched with accepted-probe candidate evidence: {accepted_n} (review only)")
    print("Output files: 6 PNG + 6 PDF figures; 5 CSV tables; captions, QA JSON, README")
    print("Output folder:", OUT)
    print("STEP 23 COMPLETED — NEXT: STEP 24 FINAL QC / MANUAL ANNOTATION REVIEW")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError, KeyError) as err:
        print("\nSTEP 23 STOPPED SAFELY:", err, file=sys.stderr)
        print("Earlier scientific results were not modified.", file=sys.stderr)
        raise SystemExit(1) from err
