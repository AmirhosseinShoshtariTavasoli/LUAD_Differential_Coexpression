#!/usr/bin/env python3
"""Phase 2, Step 20B.1: independent replication of GSE19804 robust genes in GSE32863.

Inputs (relative to this script's folder):
  Step20/Reference/GSE19804_35H_complete_comparison.csv
  Step20/Step20A2_Primary_vs_Adjusted.csv

No internet access or re-analysis of expression measurements is required.
Historical gene-symbol matching is exact; identifier harmonization remains pending.
"""

from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
STEP20 = ROOT / "Step20"
DISCOVERY_FILE = STEP20 / "Reference" / "GSE19804_35H_complete_comparison.csv"
VALIDATION_FILE = STEP20 / "Step20A2_Primary_vs_Adjusted.csv"

DISCOVERY_COLUMNS = {
    "gene_symbol", "median_logFC", "median_FDR", "strict_robust_strong"
}
VALIDATION_COLUMNS = {
    "Gene_Symbol", "Primary_logFC", "Primary_FDR",
    "Adjusted_logFC", "Adjusted_FDR"
}


def require_columns(frame, required, name):
    absent = sorted(required - set(frame.columns))
    if absent:
        raise ValueError(f"{name} missing columns: {', '.join(absent)}")


def clean_symbols(frame, column, name):
    if frame[column].isna().any():
        raise ValueError(f"{name} contains missing gene symbols")
    frame[column] = frame[column].astype(str).str.strip()
    if frame[column].eq("").any():
        raise ValueError(f"{name} contains blank gene symbols")
    duplicated = frame.loc[frame[column].duplicated(), column].head(6).tolist()
    if duplicated:
        raise ValueError(f"{name} contains duplicate gene symbols, e.g. {duplicated}")


def count_rate(label, mask, denominator):
    count = int(mask.sum())
    pct = 100.0 * count / denominator if denominator else 0.0
    print(f"{label}: {count:,} / {denominator:,} ({pct:.2f}%)")
    return count


def main():
    print("=" * 72)
    print("STEP 20B.1 — GSE19804 → GSE32863 CROSS-COHORT REPLICATION")
    print("=" * 72)

    print("\n=== STEP 1: LOAD VERIFIED INPUTS ===")
    for path in (DISCOVERY_FILE, VALIDATION_FILE):
        if not path.is_file():
            raise FileNotFoundError(f"Required input not found: {path}")
        print(f"Found: {path.name}")

    discovery = pd.read_csv(DISCOVERY_FILE, low_memory=False)
    validation = pd.read_csv(VALIDATION_FILE, low_memory=False)
    require_columns(discovery, DISCOVERY_COLUMNS, "Discovery")
    require_columns(validation, VALIDATION_COLUMNS, "Validation")
    clean_symbols(discovery, "gene_symbol", "Discovery")
    clean_symbols(validation, "Gene_Symbol", "Validation")

    if len(discovery) != 21655 or len(validation) != 24868:
        raise ValueError(
            "Unexpected gene counts. Expected discovery=21,655 and "
            f"validation=24,868; observed {len(discovery):,}, {len(validation):,}."
        )
    print(f"Discovery genes: {len(discovery):,}")
    print(f"Validation genes: {len(validation):,}")
    print("STEP 1: PASS")

    print("\n=== STEP 2: SELECT DISCOVERY'S STRICTLY ROBUST GENES ===")
    flags = discovery["strict_robust_strong"].astype(str).str.strip().str.lower()
    allowed_flags = {"true", "false", "1", "0"}
    unexpected = sorted(set(flags.unique()) - allowed_flags)
    if unexpected:
        raise ValueError(f"Unexpected strict_robust_strong values: {unexpected[:8]}")
    selected = flags.isin({"true", "1"})
    robust = discovery.loc[
        selected, ["gene_symbol", "median_logFC", "median_FDR"]
    ].rename(columns={
        "gene_symbol": "Gene_Symbol",
        "median_logFC": "Discovery_logFC",
        "median_FDR": "Discovery_FDR",
    }).copy()
    if len(robust) != 778:
        raise ValueError(f"Expected 778 strict robust genes; found {len(robust)}")
    for col in ("Discovery_logFC", "Discovery_FDR"):
        robust[col] = pd.to_numeric(robust[col], errors="raise")
    if not np.isfinite(robust[["Discovery_logFC", "Discovery_FDR"]].to_numpy(dtype=float)).all():
        raise ValueError("Discovery robust gene statistics include non-finite numbers")
    if ((robust["Discovery_FDR"] < 0) | (robust["Discovery_FDR"] > 1)).any():
        raise ValueError("Discovery FDR values are outside [0,1]")
    if robust["Discovery_logFC"].eq(0).any():
        raise ValueError("At least one strict robust discovery gene has zero logFC")
    discovery_up = int(robust["Discovery_logFC"].gt(0).sum())
    discovery_down = int(robust["Discovery_logFC"].lt(0).sum())
    print(f"Robust discovery genes: {len(robust):,}")
    print(f"Up: {discovery_up:,}; down: {discovery_down:,}")
    if (discovery_up, discovery_down) != (258, 520):
        raise ValueError("Discovery robust up/down counts do not match Step 18: 258/520")
    print("STEP 2: PASS")

    print("\n=== STEP 3: EXACT HISTORICAL GENE-SYMBOL MATCHING ===")
    numerical = ["Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"]
    for col in numerical:
        validation[col] = pd.to_numeric(validation[col], errors="raise")
    if not np.isfinite(validation[numerical].to_numpy(dtype=float)).all():
        raise ValueError("Validation statistics include missing/non-finite values")
    for col in ("Primary_FDR", "Adjusted_FDR"):
        if ((validation[col] < 0) | (validation[col] > 1)).any():
            raise ValueError(f"{col} has values outside [0,1]")

    merged = robust.merge(
        validation[["Gene_Symbol", *numerical]],
        on="Gene_Symbol", how="left", validate="one_to_one", indicator=True,
    )
    merged["Measured_in_validation"] = merged["_merge"].eq("both")
    merged.drop(columns=["_merge"], inplace=True)
    measured = merged["Measured_in_validation"]
    n_measured = int(measured.sum())
    print(f"Discovery genes found in validation: {n_measured:,} / 778 ({n_measured / 778 * 100:.2f}%)")
    print(f"Unmatched gene symbols: {int((~measured).sum()):,}")
    if n_measured < 3:
        raise ValueError("Fewer than 3 genes matched; check identifier types")
    print("STEP 3: PASS")

    print("\n=== STEP 4: INDEPENDENT REPLICATION CRITERIA ===")
    # Missing genes are False for every replication criterion.
    for model in ("Primary", "Adjusted"):
        logfc = merged[f"{model}_logFC"]
        fdr = merged[f"{model}_FDR"]
        same = measured & (np.sign(merged["Discovery_logFC"]) == np.sign(logfc))
        significant = measured & fdr.lt(0.05)
        strong = measured & significant & logfc.abs().ge(1.0)
        merged[f"Same_direction_{model}"] = same.fillna(False)
        merged[f"Significant_{model}"] = significant.fillna(False)
        merged[f"Strong_{model}"] = strong.fillna(False)
        merged[f"Replicated_{model}"] = (same & significant).fillna(False)
        merged[f"Strong_replicated_{model}"] = (same & strong).fillna(False)

    merged["Replicated_both_models"] = (
        merged["Replicated_Primary"] & merged["Replicated_Adjusted"]
    )
    merged["Strong_replicated_both_models"] = (
        merged["Strong_replicated_Primary"] & merged["Strong_replicated_Adjusted"]
    )
    covered = merged.loc[measured].copy()

    counts = {}
    for label, column in (
        ("Same direction (primary)", "Same_direction_Primary"),
        ("Same direction (adjusted)", "Same_direction_Adjusted"),
        ("FDR + direction replicated (primary)", "Replicated_Primary"),
        ("FDR + direction replicated (adjusted)", "Replicated_Adjusted"),
        ("FDR + direction replicated (BOTH)", "Replicated_both_models"),
        ("STRONG + direction replicated (BOTH)", "Strong_replicated_both_models"),
    ):
        counts[column] = count_rate(label, covered[column], n_measured)
    print("STEP 4: PASS")

    print("\n=== STEP 5: EFFECT-SIZE AGREEMENT ===")
    corr_primary = float(
        covered[["Discovery_logFC", "Primary_logFC"]].corr(method="spearman").iloc[0, 1]
    )
    corr_adjusted = float(
        covered[["Discovery_logFC", "Adjusted_logFC"]].corr(method="spearman").iloc[0, 1]
    )
    print(f"Spearman discovery vs primary logFC: {corr_primary:.5f}")
    print(f"Spearman discovery vs adjusted logFC: {corr_adjusted:.5f}")
    print("Note: Effect sizes are not assumed identical across microarray platforms.")
    print("STEP 5: PASS")

    print("\n=== STEP 6: SAVE RESULTS ===")
    STEP20.mkdir(exist_ok=True, parents=True)
    all_file = STEP20 / "Step20B1_All_778_Robust_Genes.csv"
    unmatched_file = STEP20 / "Step20B1_Unmatched_Robust_Genes.csv"
    replicated_file = STEP20 / "Step20B1_Replicated_Both_Models.csv"
    report_file = STEP20 / "Step20B1_Replication_Report.json"

    merged.to_csv(all_file, index=False)
    merged.loc[~measured].to_csv(unmatched_file, index=False)
    covered.loc[covered["Replicated_both_models"]].sort_values(
        "Adjusted_FDR"
    ).to_csv(replicated_file, index=False)

    report = {
        "discovery_dataset": "GSE19804",
        "validation_dataset": "GSE32863",
        "discovery_genes_total": len(discovery),
        "validation_genes_total": len(validation),
        "discovery_strict_robust_genes": len(robust),
        "discovery_robust_up": discovery_up,
        "discovery_robust_down": discovery_down,
        "matched_robust_genes": n_measured,
        "unmatched_robust_genes": len(robust) - n_measured,
        "matched_fraction_of_778": n_measured / len(robust),
        "counts_among_matched_genes": counts,
        "spearman_discovery_primary": corr_primary if np.isfinite(corr_primary) else None,
        "spearman_discovery_adjusted": corr_adjusted if np.isfinite(corr_adjusted) else None,
        "replication_criterion": "Same tumor-vs-normal direction and validation BH FDR < 0.05",
        "strong_replication_criterion": "Replication criterion plus validation |log2FC| >= 1 in both models",
        "matching_method": "Exact historical gene symbol; HGNC harmonization not yet performed",
        "interpretation_status": "Provisional pending cross-platform identifier review",
    }
    report_file.write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    for path in (all_file, unmatched_file, replicated_file, report_file):
        print("Saved:", path)

    print("\nTOP 12 REPLICATED GENES (sorted by adjusted FDR):")
    cols = [
        "Gene_Symbol", "Discovery_logFC", "Primary_logFC",
        "Adjusted_logFC", "Adjusted_FDR"
    ]
    top = covered.loc[covered["Replicated_both_models"]].sort_values(
        "Adjusted_FDR"
    ).head(12)
    print(top[cols].to_string(index=False) if len(top) else "No genes met criteria")

    print("\n" + "=" * 72)
    print("FINAL STEP 20B.1 REPORT")
    print("=" * 72)
    print(f"Discovery strictly robust: {len(robust):,}")
    print(f"Measured in validation: {n_measured:,}")
    print(f"Unmatched symbols: {len(robust) - n_measured:,}")
    print(f"Same-direction + FDR replication (primary): {counts['Replicated_Primary']:,}")
    print(f"Same-direction + FDR replication (adjusted): {counts['Replicated_Adjusted']:,}")
    print(f"Replicated in BOTH validation models: {counts['Replicated_both_models']:,}")
    print(f"STRONG replicated in BOTH: {counts['Strong_replicated_both_models']:,}")
    print(f"Spearman discovery/adjusted logFC: {corr_adjusted:.5f}")
    print("Files saved: 4")
    print("Gene-symbol harmonization: PENDING")
    print("STEP 20B.1 COMPLETED SUCCESSFULLY")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ValueError, AssertionError) as exc:
        print(f"\nSTEP 20B.1 STOPPED: {exc}", file=sys.stderr)
        sys.exit(1)
