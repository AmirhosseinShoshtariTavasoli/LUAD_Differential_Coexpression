"""Phase 2, Step 20B.3: conservative GSE32863 probe-annotation audit.

Inputs: Step 19 original probe annotation and final mapping decisions; Step 20A.2
validation statistics; Step 20B.2 HGNC candidate list. Uses local files only.

Crucially, this checks agreement among EXISTING annotation sources. It does NOT
verify probe sequence specificity, independently reannotate the platform, or
alter the 591 exact-symbol statistical replications.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import math
import re

import pandas as pd

ROOT = Path(__file__).resolve().parent
STEP19 = ROOT / "Step19"
STEP20 = ROOT / "Step20"
CANDIDATES = STEP20 / "Step20B2_Unique_HGNC_Candidates_REVIEW_ONLY.csv"
SOURCE = STEP19 / "Step19B3_GPL6884_Probe_Annotation.csv"
DECISIONS = STEP19 / "Step19B5_Final_Probe_Mapping_Decisions.csv"
VALIDATION = STEP20 / "Step20A2_Primary_vs_Adjusted.csv"
DISCOVERY = STEP20 / "Reference" / "GSE19804_35H_complete_comparison.csv"

OUT_AUDIT = STEP20 / "Step20B3_All_51_Probe_Annotation_Audit.csv"
OUT_PROBES = STEP20 / "Step20B3_Candidate_Probe_Evidence.csv"
OUT_SUPPORT = STEP20 / "Step20B3_Annotation_Consistent_Candidates_REVIEW_ONLY.csv"
OUT_REPORT = STEP20 / "Step20B3_Probe_Annotation_Audit_Report.json"

EXPECTED_TOTAL_PROBES = 48803
EXPECTED_ACCEPTED_PROBES = 35206
EXPECTED_CANDIDATES = 51
BASELINE_EXACT_REPLICATIONS = 591

PROBE_COLUMNS = {
    "Probe_ID", "Original_Gene_Symbol", "Entrez_Gene_ID", "RefSeq_ID",
    "Gene_Symbol", "Mapping_Status",
}
POSITIVE_TOKENS = {
    "accept", "accepted", "keep", "kept", "retain", "retained",
    "include", "included", "pass", "passed", "use", "used", "valid",
    "eligible", "selected",
}
NEGATIVE_TOKENS = {
    "reject", "rejected", "exclude", "excluded", "drop", "dropped",
    "fail", "failed", "remove", "removed", "unmapped", "skip",
    "skipped", "invalid", "conflict", "ambiguous", "unannotated",
}


def read_table(path: Path, columns: set[str], label: str) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label}: {path}")
    frame = pd.read_csv(path, dtype=str, keep_default_na=False, low_memory=False)
    missing = columns - set(frame.columns)
    if missing:
        raise ValueError(f"{label} missing required columns: {sorted(missing)}")
    for col in frame.columns:
        frame[col] = frame[col].str.strip()
    print(f"Loaded: {path.name} ({len(frame):,} records)")
    return frame


def numeric_id(raw: str) -> str | None:
    """Return exactly one whole-number Entrez ID, otherwise None (fail closed)."""
    value = str(raw).strip()
    if not value:
        return None
    if re.fullmatch(r"\d+(?:\.0+)?", value):
        return str(int(float(value)))
    return None


def decision_positive(label: str) -> bool:
    tokens = set(re.findall(r"[a-z0-9]+", label.lower()))
    return bool(tokens & POSITIVE_TOKENS) and not bool(tokens & NEGATIVE_TOKENS)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def as_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"true", "1", "yes"}


def safe_float(raw: str) -> float:
    try:
        number = float(raw)
    except (ValueError, TypeError):
        raise ValueError(f"Expected a numeric statistical value; found {raw!r}")
    if not math.isfinite(number):
        raise ValueError(f"Non-finite statistical value: {raw!r}")
    return number


def compact(values: set[str], limit: int = 12) -> str:
    items = sorted(str(v) for v in values if str(v).strip())
    return "|".join(items[:limit]) + (f"|...({len(items)} total)" if len(items) > limit else "")


def main() -> None:
    print("=" * 72)
    print("STEP 20B.3 — CONSERVATIVE GSE32863 PROBE-ANNOTATION AUDIT")
    print("=" * 72)
    print("\n=== STEP 1: LOAD EXISTING LOCAL FILES ===")
    candidates = read_table(CANDIDATES, {
        "Discovery_Symbol", "HGNC_ID", "HGNC_Entrez_ID", "Approved_Symbol",
        "Candidate_Validation_Symbol", "Candidate_Primary_logFC",
        "Candidate_Primary_FDR", "Candidate_Adjusted_logFC",
        "Candidate_Adjusted_FDR", "Candidate_FDR_Replicated_Both",
    }, "HGNC candidates")
    src = read_table(SOURCE, PROBE_COLUMNS, "original probe annotation")
    mapping = read_table(DECISIONS, PROBE_COLUMNS | {"Mapping_Decision"}, "final probe decisions")
    validation = read_table(VALIDATION, {"Gene_Symbol", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"}, "validation statistics")
    phase1 = read_table(DISCOVERY, {"gene_symbol", "strict_robust_strong"}, "discovery genes")
    if len(candidates) != EXPECTED_CANDIDATES:
        raise ValueError(f"Expected {EXPECTED_CANDIDATES} HGNC candidates; found {len(candidates)}")
    if len(src) != EXPECTED_TOTAL_PROBES or len(mapping) != EXPECTED_TOTAL_PROBES:
        raise ValueError("Probe-table row count differs from the Step 19 expected 48,803. Inspect source files before proceeding.")
    for label, frame, key in [
        ("HGNC candidates", candidates, "Discovery_Symbol"),
        ("source probe annotation", src, "Probe_ID"),
        ("final mapping", mapping, "Probe_ID"),
        ("validation", validation, "Gene_Symbol"),
        ("discovery", phase1, "gene_symbol"),
    ]:
        if (frame[key] == "").any() or frame[key].duplicated().any():
            raise ValueError(f"Blank or duplicated key in {label}: {key}")
    if set(src["Probe_ID"]) != set(mapping["Probe_ID"]):
        raise ValueError("Original probe IDs do not match the final mapping probe IDs.")
    robust_symbols = set(phase1.loc[
        phase1["strict_robust_strong"].str.lower().isin(("true", "1")), "gene_symbol"
    ])
    if len(robust_symbols) != 778:
        raise ValueError("Expected 778 robust discovery genes")
    valid_symbols = set(validation["Gene_Symbol"])
    exact_robust_symbols = robust_symbols & valid_symbols
    if len(exact_robust_symbols) != 643:
        raise ValueError("Exact-matched discovery count differs from Step 20B.1 (643)")
    if set(candidates["Discovery_Symbol"]) & exact_robust_symbols:
        raise ValueError("Candidate list contains an already exact-matched discovery gene")
    print("Inputs and identifiers: PASS")

    print("\n=== STEP 2: CHECK ORIGINAL AND FINAL PROBE ANNOTATIONS ===")
    raw_idx = src.set_index("Probe_ID")
    mapped_idx = mapping.set_index("Probe_ID")
    shared_fields = sorted(PROBE_COLUMNS - {"Probe_ID"})
    differences = pd.Series(False, index=mapping["Probe_ID"].tolist())
    for field in shared_fields:
        differences |= raw_idx.loc[differences.index, field].ne(mapped_idx.loc[differences.index, field])
    inconsistent_ids = set(differences[ differences ].index)
    print("Probe rows with changed original annotation fields:", len(inconsistent_ids))
    if inconsistent_ids:
        print("These rows are flagged for review; no silent assumptions.")

    print("\n=== STEP 3: IDENTIFY PREVIOUSLY ACCEPTED PROBE DECISIONS ===")
    distribution = mapping["Mapping_Decision"].value_counts().to_dict()
    print("Recorded mapping decisions:")
    for label, n in distribution.items():
        print(f"  {label!r}: {n:,}")
    positive_labels = [label for label in distribution if decision_positive(label)]
    guessed_count = int(mapping["Mapping_Decision"].isin(positive_labels).sum())
    decisions_resolved = guessed_count == EXPECTED_ACCEPTED_PROBES
    print("Automatically recognized accepted probe rows:", guessed_count)
    print("Previously validated accepted probe rows:", EXPECTED_ACCEPTED_PROBES)
    if decisions_resolved:
        print("Accepted-probe classification: PASS (exact count match)")
        accepted = mapping.loc[mapping["Mapping_Decision"].isin(positive_labels)].copy()
    else:
        print("Accepted-probe classification: UNRESOLVED — fail closed")
        print("Annotation is audited, but no probe-level candidate is endorsed until decision labels are resolved.")
        accepted = mapping.iloc[0:0].copy()

    validation_lookup = validation.set_index("Gene_Symbol")
    candidate_symbol_counts = Counter(candidates["Candidate_Validation_Symbol"])
    all_accepted_entrez = defaultdict(set)
    if decisions_resolved:
        for record in accepted.itertuples(index=False):
            eid = numeric_id(record.Entrez_Gene_ID)
            if eid:
                all_accepted_entrez[eid].add(record.Gene_Symbol)
    accepted_by_symbol = {symbol: group for symbol, group in accepted.groupby("Gene_Symbol", sort=False)}
    source_by_id = src.set_index("Probe_ID")

    print("\n=== STEP 4: REVIEW 51 HGNC CANDIDATES AGAINST ORIGINAL PROBES ===")
    audit_rows = []
    probe_rows = []
    for c in candidates.to_dict(orient="records"):
        discovery_symbol = c["Discovery_Symbol"]
        symbol = c["Candidate_Validation_Symbol"]
        hg_id = c["HGNC_Entrez_ID"]
        canonical_entrez = numeric_id(hg_id)
        reasons = []
        is_statistically_replicated = as_bool(c["Candidate_FDR_Replicated_Both"])
        if symbol not in valid_symbols:
            reasons.append("VALIDATION_SYMBOL_MISSING")
        if symbol in exact_robust_symbols:
            reasons.append("VALIDATION_SYMBOL_ALREADY_EXACT_MATCHED")
        if candidate_symbol_counts[symbol] != 1:
            reasons.append("MULTIPLE_DISCOVERY_CANDIDATES_SAME_SYMBOL")
        if not canonical_entrez:
            reasons.append("HGNC_ENTREZ_MISSING_OR_AMBIGUOUS")
        if not decisions_resolved:
            reasons.append("ACCEPTED_MAPPING_DECISION_LABELS_UNRESOLVED")
        group = accepted_by_symbol.get(symbol)
        n_probes = int(len(group)) if group is not None else 0
        probe_ids = set(group["Probe_ID"]) if group is not None else set()
        candidate_ids = set()
        missing_or_complex_ids = 0
        inconsistent_probes = 0
        refseq_count = 0
        status_values = set()
        decision_values = set()
        if group is not None:
            for p in group.to_dict(orient="records"):
                pid = p["Probe_ID"]
                normalized = numeric_id(p["Entrez_Gene_ID"])
                if normalized:
                    candidate_ids.add(normalized)
                else:
                    missing_or_complex_ids += 1
                if p["RefSeq_ID"]:
                    refseq_count += 1
                status_values.add(p["Mapping_Status"])
                decision_values.add(p["Mapping_Decision"])
                original = source_by_id.loc[pid]
                source_consistent = pid not in inconsistent_ids
                if not source_consistent:
                    inconsistent_probes += 1
                probe_rows.append({
                    "Discovery_Symbol": discovery_symbol,
                    "Candidate_Validation_Symbol": symbol,
                    "HGNC_ID": c["HGNC_ID"],
                    "HGNC_Entrez_ID": hg_id,
                    "Probe_ID": pid,
                    "Original_Gene_Symbol": original["Original_Gene_Symbol"],
                    "Probe_Gene_Symbol": p["Gene_Symbol"],
                    "Probe_Entrez_Gene_ID": p["Entrez_Gene_ID"],
                    "Entrez_Matches_HGNC": bool(normalized and normalized == canonical_entrez),
                    "Original_And_Final_Annotations_Consistent": bool(source_consistent),
                    "RefSeq_ID": p["RefSeq_ID"],
                    "Mapping_Status": p["Mapping_Status"],
                    "Mapping_Decision": p["Mapping_Decision"],
                })
        if decisions_resolved and n_probes == 0:
            reasons.append("NO_ACCEPTED_PROBES_FOR_SYMBOL")
        if n_probes and (missing_or_complex_ids > 0 or len(candidate_ids) != 1):
            reasons.append("PROBE_ENTREZ_MISSING_OR_INCONSISTENT")
        if n_probes and canonical_entrez and candidate_ids != {canonical_entrez}:
            reasons.append("PROBE_ENTREZ_DOES_NOT_MATCH_HGNC")
        if n_probes and inconsistent_probes:
            reasons.append("ORIGINAL_VERSUS_FINAL_ANNOTATION_CHANGED")
        if n_probes and canonical_entrez:
            other_symbols = all_accepted_entrez.get(canonical_entrez, set()) - {symbol}
            if other_symbols:
                reasons.append("SAME_ENTREZ_USED_BY_OTHER_ACCEPTED_SYMBOL")
        else:
            other_symbols = set()
        if symbol in validation_lookup.index:
            v = validation_lookup.loc[symbol]
            for key in ("Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"):
                src_key = "Candidate_" + key
                if not math.isclose(safe_float(c[src_key]), safe_float(v[key]), rel_tol=1e-8, abs_tol=1e-12):
                    reasons.append("CANDIDATE_STATISTICS_DIFFER_FROM_STEP20A2")
                    break
        if reasons:
            annotation_status = "REQUIRES_REVIEW"
        else:
            annotation_status = "ANNOTATION_CONSISTENT__NOT_SEQUENCE_VERIFIED"
        audit_rows.append({
            "Discovery_Symbol": discovery_symbol,
            "Approved_Symbol": c["Approved_Symbol"],
            "HGNC_ID": c["HGNC_ID"],
            "HGNC_Entrez_ID": hg_id,
            "Candidate_Validation_Symbol": symbol,
            "Candidate_Validation_Gene_In_Expression": symbol in valid_symbols,
            "Accepted_Probe_Count": n_probes,
            "Accepted_Probe_Ids": compact(probe_ids),
            "Accepted_Probe_Entrez_Ids": compact(candidate_ids),
            "Accepted_Probe_Missing_Or_Complex_Entrez_Count": missing_or_complex_ids,
            "RefSeq_Annotated_Probe_Count": refseq_count,
            "Original_Final_Mismatched_Probe_Count": inconsistent_probes,
            "Accepted_Mapping_Status_Values": compact(status_values),
            "Accepted_Mapping_Decision_Values": compact(decision_values),
            "Other_Accepted_Symbols_Same_Entrez": compact(other_symbols),
            "Annotation_Status": annotation_status,
            "Review_Reasons": "|".join(sorted(set(reasons))),
            "FDR_Direction_Replicated_Both_Models": is_statistically_replicated,
            "Candidate_Primary_logFC": c["Candidate_Primary_logFC"],
            "Candidate_Primary_FDR": c["Candidate_Primary_FDR"],
            "Candidate_Adjusted_logFC": c["Candidate_Adjusted_logFC"],
            "Candidate_Adjusted_FDR": c["Candidate_Adjusted_FDR"],
        })

    audit = pd.DataFrame(audit_rows)
    evidence = pd.DataFrame(probe_rows, columns=[
        "Discovery_Symbol", "Candidate_Validation_Symbol", "HGNC_ID", "HGNC_Entrez_ID", "Probe_ID",
        "Original_Gene_Symbol", "Probe_Gene_Symbol", "Probe_Entrez_Gene_ID",
        "Entrez_Matches_HGNC", "Original_And_Final_Annotations_Consistent", "RefSeq_ID",
        "Mapping_Status", "Mapping_Decision",
    ])
    supported = audit[audit["Annotation_Status"] == "ANNOTATION_CONSISTENT__NOT_SEQUENCE_VERIFIED"].copy()
    supported_sig = supported[supported["FDR_Direction_Replicated_Both_Models"]].copy()
    print("HGNC candidates reviewed:", len(audit))
    print("Annotation-consistent candidates:", len(supported))
    print("Annotation-consistent and statistically replicating:", len(supported_sig))
    print("Candidates requiring further review:", len(audit) - len(supported))
    print("Note: This is an annotation audit, not an independent sequence-level assay check.")
    print("Original exact-symbol replications remain:", BASELINE_EXACT_REPLICATIONS)
    print("\nCandidate review table:")
    print(audit[[
        "Discovery_Symbol", "Candidate_Validation_Symbol", "Accepted_Probe_Count",
        "Annotation_Status", "Review_Reasons",
    ]].to_string(index=False, max_colwidth=65))

    print("\n=== STEP 5: SAVE AUDIT RESULTS ===")
    STEP20.mkdir(parents=True, exist_ok=True)
    audit.to_csv(OUT_AUDIT, index=False)
    evidence.to_csv(OUT_PROBES, index=False)
    supported.to_csv(OUT_SUPPORT, index=False)
    report = {
        "step": "20B.3",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "purpose": "Cross-check existing GSE32863 probe annotation, mapping decisions, and HGNC Entrez links",
        "source_hashes_sha256": {
            p.name: sha256(p) for p in [CANDIDATES, SOURCE, DECISIONS, VALIDATION, DISCOVERY]
        },
        "original_platform_probes": len(src),
        "final_mapping_probe_rows": len(mapping),
        "mapping_decision_counts": {str(k): int(v) for k, v in distribution.items()},
        "recognized_positive_decision_labels": positive_labels,
        "inferred_accepted_count": guessed_count,
        "expected_accepted_count": EXPECTED_ACCEPTED_PROBES,
        "accepted_decisions_resolved": decisions_resolved,
        "source_vs_final_annotation_field_mismatch_probes": len(inconsistent_ids),
        "original_discovery_robust": 778,
        "exact_symbol_matched": len(exact_robust_symbols),
        "hg_nc_candidate_links_reviewed": len(audit),
        "annotation_consistent_candidates_pending_sequence_review": len(supported),
        "annotation_consistent_statistical_replications_pending_review": len(supported_sig),
        "review_reason_counts": dict(Counter(
            reason for value in audit["Review_Reasons"] if value
            for reason in value.split("|")
        )),
        "exact_symbol_statistical_replications_UNCHANGED": BASELINE_EXACT_REPLICATIONS,
        "automatic_additions_to_replication": 0,
        "limitations": [
            "Historical Illumina probe and Entrez annotations are not independent sequence-level validation.",
            "Unique nomenclature matches remain review-only until evidence is accepted.",
            "No probe sequence or genomic alignment was inspected in this step.",
        ],
    }
    OUT_REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    for path in [OUT_AUDIT, OUT_PROBES, OUT_SUPPORT, OUT_REPORT]:
        print("Saved:", path)
    print("\n" + "=" * 72)
    print("FINAL STEP 20B.3 AUDIT REPORT")
    print("=" * 72)
    print("HGNC candidates:", len(audit))
    print("Accepted probe decisions resolved:", "YES" if decisions_resolved else "NO")
    print("Annotation-consistent (sequence not verified):", len(supported))
    print("Statistical replications within annotation-consistent candidates:", len(supported_sig))
    print("Require review:", len(audit) - len(supported))
    print("Original 591 exact-symbol replications: UNCHANGED")
    print("STEP 20B.3 AUDIT COMPLETED")


if __name__ == "__main__":
    main()
