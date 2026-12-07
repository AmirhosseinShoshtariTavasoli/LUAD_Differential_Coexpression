"""Phase 2, Step 20B.4 — integrate exact and annotation-supported gene replication.

Uses only existing local Step 20 results. Does not rerun DE or download data.
The 51 recovered historical-symbol matches are supported by the HGNC/Entrez
and *existing* Illumina probe-annotation audit, NOT independent sequence reannotation.
Outputs are explicitly provisional / annotation-supported.
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import math

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
STEP20 = ROOT / "Step20"
DISCOVERY = STEP20 / "Reference" / "GSE19804_35H_complete_comparison.csv"
VALIDATION = STEP20 / "Step20A2_Primary_vs_Adjusted.csv"
BASELINE = STEP20 / "Step20B1_Replicated_Both_Models.csv"
CANDIDATES = STEP20 / "Step20B2_Unique_HGNC_Candidates_REVIEW_ONLY.csv"
PROBE_AUDIT = STEP20 / "Step20B3_All_51_Probe_Annotation_Audit.csv"

OUT_ALL = STEP20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv"
OUT_REPLICATED = STEP20 / "Step20B4_Replicated_640_ANNOTATION_SUPPORTED.csv"
OUT_MISSING = STEP20 / "Step20B4_Remaining_Unmatched_84.csv"
OUT_REPORT = STEP20 / "Step20B4_Integrated_Replication_Report.json"

EXPECTED = {
    "all_discovery": 21655,
    "all_validation": 24868,
    "robust": 778,
    "exact": 643,
    "historical": 51,
    "unmatched": 84,
    "baseline_replicated": 591,
    "baseline_strong_replicated": 327,
    "additional_replicated": 49,
}


def require_columns(df: pd.DataFrame, fields: set[str], label: str) -> None:
    missing = fields.difference(df.columns)
    if missing:
        raise ValueError(f"{label}: missing columns {sorted(missing)}")


def read_csv(path: Path, fields: set[str], label: str) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"{label} is missing: {path}")
    df = pd.read_csv(path, dtype=str, keep_default_na=False, low_memory=False)
    require_columns(df, fields, label)
    for key in df.columns:
        df[key] = df[key].str.strip()
    print(f"Loaded: {path.name} ({len(df):,} rows)")
    return df


def unique_key(df: pd.DataFrame, col: str, label: str) -> None:
    if df[col].eq("").any() or df[col].duplicated().any():
        raise ValueError(f"{label}: blank or duplicated {col}")


def parse_bool(x: str) -> bool:
    value = str(x).strip().lower()
    if value in {"true", "1"}:
        return True
    if value in {"false", "0"}:
        return False
    raise ValueError(f"Unexpected boolean value {x!r}")


def finite_number(value: str, label: str) -> float:
    try:
        result = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{label}: invalid numeric value {value!r}") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label}: non-finite numeric value {value!r}")
    return result


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def ensure_close(a: float, b: float, name: str) -> None:
    if not math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError(f"Source statistics mismatch for {name}: {a} versus {b}")


def main() -> None:
    print("=" * 72)
    print("STEP 20B.4 — INTEGRATED CROSS-COHORT REPLICATION (PROVISIONAL)")
    print("=" * 72)

    print("\n=== STEP 1: LOAD EXISTING INPUT FILES ===")
    phase1 = read_csv(DISCOVERY, {"gene_symbol", "median_logFC", "median_FDR", "strict_robust_strong"}, "Phase 1")
    validation = read_csv(VALIDATION, {"Gene_Symbol", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"}, "Validation")
    baseline = read_csv(BASELINE, {"Gene_Symbol"}, "Step 20B.1 replicated genes")
    b2 = read_csv(CANDIDATES, {"Discovery_Symbol", "Candidate_Validation_Symbol", "HGNC_ID", "Candidate_FDR_Replicated_Both"}, "Step 20B.2 candidates")
    b3 = read_csv(PROBE_AUDIT, {
        "Discovery_Symbol", "Candidate_Validation_Symbol", "HGNC_ID",
        "Approved_Symbol", "HGNC_Entrez_ID", "Accepted_Probe_Count",
        "Annotation_Status", "Review_Reasons", "FDR_Direction_Replicated_Both_Models",
        "Candidate_Primary_logFC", "Candidate_Primary_FDR",
        "Candidate_Adjusted_logFC", "Candidate_Adjusted_FDR",
    }, "Step 20B.3 probe audit")
    for label, df, key in [
        ("Phase 1", phase1, "gene_symbol"),
        ("Validation", validation, "Gene_Symbol"),
        ("Step 20B.1 baseline", baseline, "Gene_Symbol"),
        ("Step 20B.2", b2, "Discovery_Symbol"),
        ("Step 20B.3", b3, "Discovery_Symbol"),
    ]:
        unique_key(df, key, label)
    if (len(phase1), len(validation)) != (EXPECTED["all_discovery"], EXPECTED["all_validation"]):
        raise ValueError("Full discovery/validation row counts differ from validated previous steps")

    robust_flags = phase1["strict_robust_strong"].map(parse_bool)
    robust = phase1.loc[robust_flags, ["gene_symbol", "median_logFC", "median_FDR"]].copy()
    robust = robust.rename(columns={
        "gene_symbol": "Gene_Symbol", "median_logFC": "Discovery_logFC", "median_FDR": "Discovery_FDR"
    })
    if len(robust) != EXPECTED["robust"]:
        raise ValueError(f"Expected 778 robust genes, got {len(robust)}")
    robust["Discovery_logFC"] = robust["Discovery_logFC"].map(lambda v: finite_number(v, "Discovery_logFC"))
    robust["Discovery_FDR"] = robust["Discovery_FDR"].map(lambda v: finite_number(v, "Discovery_FDR"))
    if ((robust["Discovery_FDR"] < 0) | (robust["Discovery_FDR"] > 1)).any():
        raise ValueError("Discovery FDR outside [0,1]")
    if (int((robust["Discovery_logFC"] > 0).sum()), int((robust["Discovery_logFC"] < 0).sum())) != (258, 520):
        raise ValueError("Discovery up/down counts differ from Step 18")
    numerical = ["Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"]
    for key in numerical:
        validation[key] = validation[key].map(lambda v: finite_number(v, key))
    for key in ("Primary_FDR", "Adjusted_FDR"):
        if ((validation[key] < 0) | (validation[key] > 1)).any():
            raise ValueError(f"{key} outside [0,1]")
    print("STEP 1: PASS")

    print("\n=== STEP 2: VERIFY HGNC AND PROBE-AUDIT MAPPINGS ===")
    if len(b2) != EXPECTED["historical"] or len(b3) != EXPECTED["historical"]:
        raise ValueError("Expected exactly 51 reviewed candidate rows in both input files")
    if set(b2["Discovery_Symbol"]) != set(b3["Discovery_Symbol"]):
        raise ValueError("Step 20B.2 and 20B.3 candidate sets differ")
    if b3["Annotation_Status"].ne("ANNOTATION_CONSISTENT__NOT_SEQUENCE_VERIFIED").any():
        raise ValueError("One or more candidates lack annotation support; review before integration")
    if b3["Review_Reasons"].ne("").any():
        raise ValueError("Probe audit still contains review reasons")
    for key in ["Candidate_Validation_Symbol", "HGNC_ID"]:
        unique_key(b3, key, "Step 20B.3")
    validation_set = set(validation["Gene_Symbol"])
    robust_set = set(robust["Gene_Symbol"])
    exact_set = robust_set & validation_set
    if len(exact_set) != EXPECTED["exact"]:
        raise ValueError("Exact symbol count changed from Step 20B.1")
    if set(b3["Discovery_Symbol"]) & exact_set:
        raise ValueError("An HGNC candidate duplicates an exact-matched discovery gene")
    if not set(b3["Discovery_Symbol"]).issubset(robust_set):
        raise ValueError("HGNC candidate not among the 778 original discovery genes")
    if not set(b3["Candidate_Validation_Symbol"]).issubset(validation_set):
        raise ValueError("An HGNC validation symbol is absent from Step 20A.2")
    if set(b3["Candidate_Validation_Symbol"]) & exact_set:
        raise ValueError("An HGNC candidate reuses a validation gene assigned to an exact robust gene")
    if not (b3["Accepted_Probe_Count"].map(lambda x: finite_number(x, "Accepted_Probe_Count")) >= 1).all():
        raise ValueError("Candidate has no accepted probes")

    b2_lookup = b2.set_index("Discovery_Symbol")
    val_lookup = validation.set_index("Gene_Symbol")
    for row in b3.itertuples(index=False):
        old = b2_lookup.loc[row.Discovery_Symbol]
        if (row.Candidate_Validation_Symbol != old["Candidate_Validation_Symbol"] or row.HGNC_ID != old["HGNC_ID"]):
            raise ValueError(f"HGNC identity mismatch for {row.Discovery_Symbol}")
        v = val_lookup.loc[row.Candidate_Validation_Symbol]
        for col in numerical:
            ensure_close(
                finite_number(getattr(row, "Candidate_" + col), row.Discovery_Symbol + ":" + col),
                float(v[col]),
                row.Discovery_Symbol + ":" + col,
            )
        disc_effect = float(robust.set_index("Gene_Symbol").loc[row.Discovery_Symbol, "Discovery_logFC"])
        same = (np.sign(disc_effect) == np.sign(v["Primary_logFC"])) and (np.sign(disc_effect) == np.sign(v["Adjusted_logFC"]))
        replication = bool(same and v["Primary_FDR"] < 0.05 and v["Adjusted_FDR"] < 0.05)
        if replication != parse_bool(row.FDR_Direction_Replicated_Both_Models):
            raise ValueError("Probe audit replication flag inconsistent for " + row.Discovery_Symbol)
        if replication != parse_bool(old["Candidate_FDR_Replicated_Both"]):
            raise ValueError("HGNC audit replication flag inconsistent for " + row.Discovery_Symbol)
    print("Candidates unique and non-overlapping: 51")
    print("HGNC IDs, accepted probe evidence, statistics and flags: PASS")
    print("STEP 2: PASS")

    print("\n=== STEP 3: CREATE THE 778-GENE INTEGRATED TABLE ===")
    candidate_lookup = b3.set_index("Discovery_Symbol")
    records = []
    for row in robust.itertuples(index=False):
        discovery_symbol = row.Gene_Symbol
        if discovery_symbol in exact_set:
            target = discovery_symbol
            match_type = "EXACT_SYMBOL"
            hg_id = ""
            approved = ""
            probes = ""
        elif discovery_symbol in candidate_lookup.index:
            c = candidate_lookup.loc[discovery_symbol]
            target = c["Candidate_Validation_Symbol"]
            match_type = "HGNC_PREVIOUS_SYMBOL__ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED"
            hg_id = c["HGNC_ID"]
            approved = c["Approved_Symbol"]
            probes = c["Accepted_Probe_Count"]
        else:
            target = ""
            match_type = "UNMATCHED"
            hg_id = ""
            approved = ""
            probes = ""
        result = {
            "Gene_Symbol": discovery_symbol,
            "Discovery_logFC": float(row.Discovery_logFC),
            "Discovery_FDR": float(row.Discovery_FDR),
            "Validation_Gene_Symbol": target,
            "Match_Type": match_type,
            "HGNC_ID": hg_id,
            "Approved_Symbol": approved,
            "Accepted_Probe_Count": probes,
            "Sequence_Verified": False,
        }
        if target:
            v = val_lookup.loc[target]
            for col in numerical:
                result[col] = float(v[col])
            primary_same = bool(np.sign(result["Discovery_logFC"]) == np.sign(result["Primary_logFC"]))
            adjusted_same = bool(np.sign(result["Discovery_logFC"]) == np.sign(result["Adjusted_logFC"]))
            result["Same_Direction_Primary"] = primary_same
            result["Same_Direction_Adjusted"] = adjusted_same
            result["Replicated_Primary"] = primary_same and result["Primary_FDR"] < 0.05
            result["Replicated_Adjusted"] = adjusted_same and result["Adjusted_FDR"] < 0.05
            result["Replicated_Both_Models"] = result["Replicated_Primary"] and result["Replicated_Adjusted"]
            result["Strong_Replicated_Both_Models"] = result["Replicated_Both_Models"] and abs(result["Primary_logFC"]) >= 1 and abs(result["Adjusted_logFC"]) >= 1
        else:
            for col in numerical:
                result[col] = np.nan
            for col in (
                "Same_Direction_Primary", "Same_Direction_Adjusted", "Replicated_Primary",
                "Replicated_Adjusted", "Replicated_Both_Models", "Strong_Replicated_Both_Models",
            ):
                result[col] = False
        records.append(result)
    result_df = pd.DataFrame(records)
    print("Integrated rows:", len(result_df))
    print("Match types:")
    for name, count in result_df["Match_Type"].value_counts().items():
        print(f"  {name}: {count}")
    print("STEP 3: PASS")

    print("\n=== STEP 4: REPRODUCE AND VERIFY REPLICATION COUNTS ===")
    match_exact = result_df["Match_Type"].eq("EXACT_SYMBOL")
    match_hist = result_df["Match_Type"].str.startswith("HGNC_PREVIOUS_SYMBOL")
    unmatch = result_df["Match_Type"].eq("UNMATCHED")
    rep = result_df["Replicated_Both_Models"]
    counts = {
        "exact_matched": int(match_exact.sum()),
        "historical_matched": int(match_hist.sum()),
        "still_unmatched": int(unmatch.sum()),
        "measured_total": int((~unmatch).sum()),
        "exact_replicated": int((match_exact & rep).sum()),
        "historical_replicated": int((match_hist & rep).sum()),
        "combined_replicated": int(rep.sum()),
        "combined_strong_replicated": int(result_df["Strong_Replicated_Both_Models"].sum()),
        "exact_strong_replicated": int((match_exact & result_df["Strong_Replicated_Both_Models"]).sum()),
        "primary_replicated": int(result_df["Replicated_Primary"].sum()),
        "adjusted_replicated": int(result_df["Replicated_Adjusted"].sum()),
    }
    if (counts["exact_matched"], counts["historical_matched"], counts["still_unmatched"]) != (
        EXPECTED["exact"], EXPECTED["historical"], EXPECTED["unmatched"]
    ):
        raise ValueError("Match group counts do not agree with validated preceding steps")
    if (counts["exact_replicated"], counts["historical_replicated"]) != (
        EXPECTED["baseline_replicated"], EXPECTED["additional_replicated"]
    ):
        raise ValueError("Independent replication totals differ from the recorded Step 20B.1/B.3 results")
    if counts["exact_strong_replicated"] != EXPECTED["baseline_strong_replicated"]:
        raise ValueError("Exact-symbol strong replication differs from Step 20B.1")
    original_591 = set(baseline["Gene_Symbol"])
    reconstructed_591 = set(result_df.loc[match_exact & rep, "Gene_Symbol"])
    if original_591 != reconstructed_591:
        raise ValueError("Reconstructed exact-symbol replicated gene identities differ from Step 20B.1")
    if counts["combined_replicated"] != 640 or counts["measured_total"] != 694:
        raise ValueError("Unexpected integrated total")

    covered = result_df.loc[~unmatch]
    rho_adjusted = float(covered[["Discovery_logFC", "Adjusted_logFC"]].corr(method="spearman").iloc[0, 1])
    rho_primary = float(covered[["Discovery_logFC", "Primary_logFC"]].corr(method="spearman").iloc[0, 1])
    print("Exact matched:", counts["exact_matched"])
    print("HGNC/annotation-supported matched:", counts["historical_matched"])
    print("Total measured:", counts["measured_total"])
    print("Remaining unmatched:", counts["still_unmatched"])
    print("Exact same-direction + FDR replication:", counts["exact_replicated"])
    print("Historical-symbol same-direction + FDR replication:", counts["historical_replicated"])
    print("Combined provisional replication:", counts["combined_replicated"])
    print("Combined strong replication:", counts["combined_strong_replicated"])
    print("Coverage of discovery genes:", f'{100 * counts["measured_total"] / 778:.2f}%')
    print("Replication of measured genes:", f'{100 * counts["combined_replicated"] / counts["measured_total"]:.2f}%')
    print("Replication of original 778:", f'{100 * counts["combined_replicated"] / 778:.2f}%')
    print(f"Spearman discovery vs adjusted logFC: {rho_adjusted:.5f}")
    print("STEP 4: PASS")

    print("\n=== STEP 5: SAVE REPRODUCIBLE RESULTS ===")
    result_df.to_csv(OUT_ALL, index=False)
    result_df.loc[rep].sort_values("Adjusted_FDR").to_csv(OUT_REPLICATED, index=False)
    result_df.loc[unmatch].to_csv(OUT_MISSING, index=False)
    input_files = (DISCOVERY, VALIDATION, BASELINE, CANDIDATES, PROBE_AUDIT)
    summary = {
        "step": "20B.4",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "cohorts": {"discovery": "GSE19804", "validation": "GSE32863"},
        "source_sha256": {file.name: sha256(file) for file in input_files},
        "counts": counts,
        "spearman_effect_size": {"primary": rho_primary, "adjusted": rho_adjusted},
        "replication_rule": "Same tumor-vs-normal fold-change direction and BH FDR < 0.05 in BOTH validation models",
        "strong_replication_rule": "Replication rule AND |log2FC| >= 1 in BOTH validation models",
        "symbol_audit": "51 accepted historical-nomenclature links supported by HGNC / Entrez / previously accepted GPL6884 annotations",
        "interpretation": "PROVISIONAL_ANNOTATION_SUPPORTED_NOT_SEQUENCE_VERIFIED",
        "limitations": [
            "No independent oligonucleotide probe sequence specificity or genomic alignment verification was performed.",
            "HGNC historical-symbol mapping is not a guarantee of modern assay target specificity.",
            "Primary and chip-adjusted models use the same validation cohort; they are not independent replications.",
            "Exact-symbol matches were not comprehensively reaudited by approved HGNC/Entrez identity in this step.",
        ],
    }
    OUT_REPORT.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    for path in (OUT_ALL, OUT_REPLICATED, OUT_MISSING, OUT_REPORT):
        print("Saved:", path)
    print("\nTop 10 annotation-supported additions (sorted by validation adjusted FDR):")
    additions = result_df.loc[match_hist & rep].sort_values("Adjusted_FDR").head(10)
    print(additions[[
        "Gene_Symbol", "Validation_Gene_Symbol", "Discovery_logFC", "Adjusted_logFC", "Adjusted_FDR"
    ]].to_string(index=False))

    print("\n" + "=" * 72)
    print("FINAL STEP 20B.4 REPORT")
    print("=" * 72)
    print("Original robust discovery genes:", 778)
    print("Exact symbol matches:", counts["exact_matched"])
    print("HGNC recovered matches:", counts["historical_matched"])
    print("Total matched:", counts["measured_total"])
    print("Unmatched:", counts["still_unmatched"])
    print("Exact replicated:", counts["exact_replicated"])
    print("New annotation-supported replicated:", counts["historical_replicated"])
    print("PROVISIONAL integrated replicated:", counts["combined_replicated"])
    print("PROVISIONAL integrated strongly replicated:", counts["combined_strong_replicated"])
    print(f"Spearman discovery/adjusted logFC: {rho_adjusted:.5f}")
    print("Output files saved: 4")
    print("Sequence-level verification: NOT PERFORMED")
    print("NEXT: BIOLOGICAL THEME / PATHWAY REPLICATION AND REMAINING ANNOTATION REVIEW")
    print("STEP 20B.4 COMPLETED")


if __name__ == "__main__":
    main()
