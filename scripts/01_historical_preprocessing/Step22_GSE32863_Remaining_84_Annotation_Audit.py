#!/usr/bin/env python3
"""Phase 2, Step 22 — Conservative audit of the 84 unmatched GSE19804 genes.

Uses only existing Step 19–20 outputs and the locally downloaded HGNC TSV.
It does NOT assign new matches, alter DE results, or change replication counts.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import json
import re
import sys

import pandas as pd

BASE = Path(__file__).resolve().parent
S19 = BASE / "Step19"
S20 = BASE / "Step20"
REF = S20 / "Reference"
INPUTS = {
    "remaining": S20 / "Step20B4_Remaining_Unmatched_84.csv",
    "hgnc_audit": S20 / "Step20B2_All_135_HGNC_Audit.csv",
    "raw_probes": S19 / "Step19B3_GPL6884_Probe_Annotation.csv",
    "decisions": S19 / "Step19B5_Final_Probe_Mapping_Decisions.csv",
    "hgnc": REF / "hgnc_complete_set.txt",
    "validation": S20 / "Step20A2_Primary_vs_Adjusted.csv",
    "integrated": S20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv",
}
OUTPUTS = {
    "audit": S20 / "Step22_All_84_Unmatched_Gene_Audit.csv",
    "probe_evidence": S20 / "Step22_Candidate_Probe_Evidence_REVIEW_ONLY.csv",
    "priority": S20 / "Step22_Manual_Review_Priorities.csv",
    "report": S20 / "Step22_Remaining_84_Audit_Report.json",
}


def require_columns(frame: pd.DataFrame, required: list[str], name: str) -> None:
    missing = sorted(set(required).difference(frame.columns))
    if missing:
        raise ValueError(f"{name} missing columns: {missing}\nAvailable: {list(frame.columns)}")


def read_csv(name: str) -> pd.DataFrame:
    path = INPUTS[name]
    if not path.is_file():
        raise FileNotFoundError(f"Required local input is missing: {path}")
    data = pd.read_csv(path, dtype=str, keep_default_na=False, low_memory=False)
    print(f"Loaded: {path.name} ({len(data):,} rows)")
    return data


def norm(value: object) -> str:
    return str(value).strip().upper() if value is not None else ""


def symbol_tokens(value: object) -> set[str]:
    value = str(value).strip()
    if not value:
        return set()
    # HGNC previous and alias symbols are pipe-delimited. GPL records may
    # additionally use '///', semicolons, or comma-separated symbol lists.
    result = set()
    for item in re.split(r"\s*(?:\|+|///|;|,)\s*", value):
        t = norm(item)
        if t and t not in {"-", "NA", "N/A", "NULL", "NONE"}:
            result.add(t)
    return result


def entrez_tokens(value: object) -> set[str]:
    return set(re.findall(r"(?<!\d)\d+(?!\d)", str(value)))


def digest(path: Path) -> str:
    h = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    print("=" * 76)
    print("STEP 22 — REMAINING 84 GENE ANNOTATION & PROBE-EVIDENCE AUDIT")
    print("=" * 76)
    print("No downloads; no new differential expression; no automatic remapping.")

    print("\n=== STEP 1: LOAD EXISTING FILES AND VERIFY COHORT COUNTS ===")
    remaining = read_csv("remaining")
    previous_audit = read_csv("hgnc_audit")
    integrated = read_csv("integrated")
    validation = read_csv("validation")
    require_columns(remaining, ["Gene_Symbol", "Match_Type", "Discovery_logFC"], "Remaining 84")
    require_columns(previous_audit,
                    ["Discovery_Symbol", "Review_Status", "HGNC_ID", "Approved_Symbol"],
                    "HGNC audit")
    require_columns(integrated, ["Gene_Symbol", "Match_Type"], "Integrated 778")
    require_columns(validation, ["Gene_Symbol"], "Validation DE")
    if not (len(remaining) == 84 and len(previous_audit) == 135 and
            len(integrated) == 778 and len(validation) == 24868):
        raise ValueError("Unexpected input row counts: check the Step 20 results.")
    for frame, col, label in [
        (remaining, "Gene_Symbol", "Remaining"),
        (previous_audit, "Discovery_Symbol", "HGNC audit"),
        (integrated, "Gene_Symbol", "Integrated"),
        (validation, "Gene_Symbol", "Validation"),
    ]:
        if frame[col].duplicated().any():
            raise ValueError(f"Duplicate gene identifiers in {label}.")
    if set(remaining["Gene_Symbol"]) != set(
        integrated.loc[integrated["Match_Type"] == "UNMATCHED", "Gene_Symbol"]
    ):
        raise ValueError("The 84-gene list does not match the integrated 778-gene table.")
    if not set(remaining["Gene_Symbol"]).issubset(set(previous_audit["Discovery_Symbol"])):
        raise ValueError("At least one unmatched gene is absent from the previous HGNC audit.")
    prev_by_gene = previous_audit.set_index("Discovery_Symbol")
    validation_symbols = set(validation["Gene_Symbol"].map(norm))
    if set(remaining["Gene_Symbol"].map(norm)) & validation_symbols:
        raise ValueError("Unexpected exact validation match in the 84-gene unmatched list.")
    print("84 unmatched genes, 135 HGNC audit rows, 778 integrated rows: PASS")

    print("\n=== STEP 2: VERIFY ORIGINAL GPL6884 PROBE DECISIONS ===")
    raw = read_csv("raw_probes")
    decisions = read_csv("decisions")
    core_cols = ["Probe_ID", "Original_Gene_Symbol", "Entrez_Gene_ID",
                 "RefSeq_ID", "Gene_Symbol", "Mapping_Status"]
    require_columns(raw, core_cols, "Original probe annotation")
    require_columns(decisions, core_cols + ["Mapping_Decision"], "Final probe decisions")
    if len(raw) != 48803 or len(decisions) != 48803:
        raise ValueError("Expected 48,803 probes in each original Step 19 mapping table.")
    if raw["Probe_ID"].duplicated().any() or decisions["Probe_ID"].duplicated().any():
        raise ValueError("Duplicate probe IDs found.")
    checked = raw.merge(decisions[core_cols + ["Mapping_Decision"]],
                        on="Probe_ID", how="inner", validate="one_to_one",
                        suffixes=("_raw", "_final"))
    if len(checked) != 48803:
        raise ValueError("Original/final probe ID sets disagree.")
    for col in core_cols[1:]:
        if not (checked[f"{col}_raw"] == checked[f"{col}_final"]).all():
            raise ValueError(f"Original/final annotation disagreement in {col}.")
    accepted_n = (decisions["Mapping_Decision"] == "ACCEPTED").sum()
    if accepted_n != 35206:
        raise ValueError(f"Accepted-probe count {accepted_n:,} != expected 35,206.")
    # The original annotation columns are unchanged; use final decisions for review.
    probe_data = decisions.reset_index(drop=True)
    symbol_index: dict[str, set[int]] = defaultdict(set)
    entrez_index: dict[str, set[int]] = defaultdict(set)
    original_tokens: list[set[str]] = []
    final_tokens: list[set[str]] = []
    probe_entrez: list[set[str]] = []
    for ix, row in probe_data.iterrows():
        orig = symbol_tokens(row["Original_Gene_Symbol"])
        final = symbol_tokens(row["Gene_Symbol"])
        ids = entrez_tokens(row["Entrez_Gene_ID"])
        original_tokens.append(orig)
        final_tokens.append(final)
        probe_entrez.append(ids)
        for symbol in orig | final:
            symbol_index[symbol].add(ix)
        for entrez in ids:
            entrez_index[entrez].add(ix)
    print("Accepted: 35,206 / 48,803; original-to-final annotation unchanged: PASS")

    print("\n=== STEP 3: READ LOCAL APPROVED HGNC REFERENCE ===")
    hgnc = pd.read_csv(INPUTS["hgnc"], sep="\t", dtype=str,
                       keep_default_na=False, low_memory=False)
    require_columns(hgnc, ["hgnc_id", "symbol", "status", "prev_symbol",
                           "alias_symbol", "entrez_id"], "HGNC reference")
    hgnc = hgnc[hgnc["status"].str.strip().str.lower() == "approved"].copy()
    if hgnc["hgnc_id"].duplicated().any():
        raise ValueError("HGNC reference contains duplicate approved HGNC IDs.")
    hgnc_index = hgnc.set_index("hgnc_id")
    if len(hgnc) < 40000:
        raise ValueError("HGNC reference appears incomplete (fewer than 40,000 entries).")
    print(f"Approved HGNC records: {len(hgnc):,}")
    print("HGNC SHA256:", digest(INPUTS["hgnc"]))

    print("\n=== STEP 4: REVIEW THE REMAINING 84 GENES ===")
    gene_records: list[dict] = []
    probe_records: list[dict] = []
    for _, gene_row in remaining.iterrows():
        gene = gene_row["Gene_Symbol"]
        discovery_token = norm(gene)
        prior = prev_by_gene.loc[gene]
        audit_status = str(prior["Review_Status"]).strip()
        hgnc_id = str(prior["HGNC_ID"]).strip()
        official = str(prior["Approved_Symbol"]).strip()
        reference_found = bool(hgnc_id) and hgnc_id in hgnc_index.index
        strong_names = {discovery_token}
        alias_names: set[str] = set()
        canonical_entrez: set[str] = set()
        if reference_found:
            record = hgnc_index.loc[hgnc_id]
            approved = norm(record["symbol"])
            if official and approved != norm(official):
                raise ValueError(f"HGNC approved-symbol mismatch for {gene}: "
                                 f"audit={official}, reference={approved}")
            strong_names.add(approved)
            strong_names |= symbol_tokens(record["prev_symbol"])
            alias_names |= symbol_tokens(record["alias_symbol"])
            canonical_entrez |= entrez_tokens(record["entrez_id"])
            # Keep the HGNC identity anchored to the previous audit.
        else:
            approved = norm(official)
            if approved:
                strong_names.add(approved)
        alias_names -= strong_names
        candidate_indices: set[int] = set()
        for tok in strong_names | alias_names:
            candidate_indices |= symbol_index.get(tok, set())
        for identifier in canonical_entrez:
            candidate_indices |= entrez_index.get(identifier, set())

        all_hits = []
        for idx in sorted(candidate_indices):
            row = probe_data.iloc[idx]
            original = original_tokens[idx]
            final = final_tokens[idx]
            ids = probe_entrez[idx]
            strong_evidence = (original | final) & strong_names
            alias_evidence = (original | final) & alias_names
            canonical_evidence = ids & canonical_entrez
            rules = []
            if discovery_token in original | final:
                rules.append("ORIGINAL_DISCOVERY_SYMBOL")
            if strong_evidence - {discovery_token}:
                rules.append("APPROVED_OR_PREVIOUS_HGNC_SYMBOL")
            if canonical_evidence:
                rules.append("HGNC_ENTREZ_ID")
            if alias_evidence:
                rules.append("HGNC_ALIAS_ONLY")
            if not rules:
                continue
            accepted = str(row["Mapping_Decision"]).strip() == "ACCEPTED"
            if canonical_entrez:
                entrez_check = (
                    "MATCH" if canonical_evidence else
                    "CONFLICT" if ids else "PROBE_ENTREZ_UNAVAILABLE"
                )
            else:
                entrez_check = "HGNC_ENTREZ_UNAVAILABLE"
            # A symbol-only or alias-only record must not become an accepted
            # cross-cohort mapping without a further, independent check.
            supported = (bool(canonical_evidence) and reference_found)
            evidence_strength = (
                "ENTREZ_LINKED" if supported else
                "SYMBOL_LINKED_REQUIRES_REVIEW" if strong_evidence else
                "ALIAS_ONLY_REQUIRES_REVIEW"
            )
            evidence = {
                "Discovery_Symbol": gene,
                "Previous_HGNC_Review_Status": audit_status,
                "HGNC_ID": hgnc_id,
                "Approved_Symbol": approved,
                "Probe_ID": row["Probe_ID"],
                "Original_Gene_Symbol": row["Original_Gene_Symbol"],
                "Final_Gene_Symbol": row["Gene_Symbol"],
                "Probe_Entrez_Gene_ID": row["Entrez_Gene_ID"],
                "HGNC_Entrez_ID": "|".join(sorted(canonical_entrez)),
                "Mapping_Status": row["Mapping_Status"],
                "Mapping_Decision": row["Mapping_Decision"],
                "Accepted_Probe": accepted,
                "Entrez_Consistency": entrez_check,
                "Evidence_Rules": "|".join(rules),
                "Evidence_Strength": evidence_strength,
                "Final_Symbol_Present_In_Validation_DE": norm(row["Gene_Symbol"]) in validation_symbols,
            }
            all_hits.append(evidence)
            probe_records.append(evidence)

        accepted = [item for item in all_hits if item["Accepted_Probe"]]
        accepted_entrez = [item for item in accepted
                           if item["Evidence_Strength"] == "ENTREZ_LINKED"]
        accepted_symbol = [item for item in accepted
                           if item["Evidence_Strength"] == "SYMBOL_LINKED_REQUIRES_REVIEW"]
        excluded = [item for item in all_hits if not item["Accepted_Probe"]]
        if accepted_entrez:
            classification = "ACCEPTED_HGNC_ENTREZ_EVIDENCE__MANUAL_REVIEW"
            priority = 1
        elif accepted_symbol:
            classification = "ACCEPTED_SYMBOL_EVIDENCE__MANUAL_REVIEW"
            priority = 2
        elif accepted:
            classification = "ACCEPTED_ALIAS_ONLY_EVIDENCE__MANUAL_REVIEW"
            priority = 3
        elif excluded:
            classification = "ANNOTATED_PROBES_ALL_EXCLUDED__NOT_MEASURED_IN_FINAL_MATRIX"
            priority = 4
        elif audit_status == "ALIAS_ONLY_REQUIRES_MANUAL_REVIEW":
            classification = "HGNC_ALIAS_AMBIGUITY__NO_SUPPORTED_PROBE"
            priority = 5
        elif audit_status == "NO_HGNC_SYMBOL_LINK":
            classification = "NO_HGNC_LINK_OR_MATCHING_PROBE_ANNOTATION"
            priority = 6
        else:
            classification = "NO_MATCHING_PROBE_IN_EXPORTED_ANNOTATION"
            priority = 6

        matched_final_symbols = sorted({str(r["Final_Gene_Symbol"])
                                        for r in accepted if r["Final_Gene_Symbol"]})
        excluded_decisions = dict(Counter(r["Mapping_Decision"] for r in excluded))
        gene_records.append({
            "Discovery_Symbol": gene,
            "Discovery_logFC": gene_row["Discovery_logFC"],
            "Discovery_FDR": gene_row.get("Discovery_FDR", ""),
            "Previous_HGNC_Review_Status": audit_status,
            "HGNC_ID": hgnc_id,
            "Approved_Symbol": approved,
            "HGNC_Record_Verified": reference_found,
            "HGNC_Entrez_ID": "|".join(sorted(canonical_entrez)),
            "Candidate_Probe_Count": len(all_hits),
            "Accepted_Candidate_Probe_Count": len(accepted),
            "Accepted_Entrez_Linked_Probe_Count": len(accepted_entrez),
            "Accepted_Symbol_Linked_Probe_Count": len(accepted_symbol),
            "Excluded_Candidate_Probe_Count": len(excluded),
            "Excluded_Decisions": json.dumps(excluded_decisions, sort_keys=True),
            "Possible_Accepted_Final_Symbols": "|".join(matched_final_symbols),
            "Possible_Final_Symbols_In_DE": "|".join(sorted({
                n for n in matched_final_symbols if norm(n) in validation_symbols
            })),
            "Review_Class": classification,
            "Review_Priority": priority,
            "Automatic_Gene_Recovery": False,
        })

    audit = pd.DataFrame(gene_records)
    evidence = pd.DataFrame(probe_records)
    priorities = audit.sort_values(
        by=["Review_Priority", "Accepted_Candidate_Probe_Count",
            "Candidate_Probe_Count", "Discovery_Symbol"],
        ascending=[True, False, False, True]
    ).reset_index(drop=True)
    if len(audit) != 84 or audit["Discovery_Symbol"].duplicated().any():
        raise ValueError("Audit rows are not exactly the 84 unique original unmatched genes.")

    print("Original unmatched genes reviewed:", len(audit))
    print("Genes with any candidate probe annotation:",
          int((audit["Candidate_Probe_Count"] > 0).sum()))
    print("Genes with accepted-probe candidate evidence:",
          int((audit["Accepted_Candidate_Probe_Count"] > 0).sum()))
    print("Genes with only excluded probe candidates:",
          int(((audit["Candidate_Probe_Count"] > 0) &
               (audit["Accepted_Candidate_Probe_Count"] == 0)).sum()))
    print("Genes with no matching annotated probe:",
          int((audit["Candidate_Probe_Count"] == 0).sum()))
    print("\nReview classifications:")
    for label, amount in audit["Review_Class"].value_counts().items():
        print(f"  {label}: {amount}")
    print("\nHighest-priority cases (up to 15):")
    print(priorities[["Discovery_Symbol", "Review_Class", "Candidate_Probe_Count",
                      "Accepted_Candidate_Probe_Count", "Possible_Accepted_Final_Symbols"]]
          .head(15).to_string(index=False))
    print("STEP 4: PASS")

    print("\n=== STEP 5: SAVE TRACEABLE AUDIT OUTPUTS ===")
    S20.mkdir(parents=True, exist_ok=True)
    audit.to_csv(OUTPUTS["audit"], index=False)
    evidence.to_csv(OUTPUTS["probe_evidence"], index=False)
    priorities.to_csv(OUTPUTS["priority"], index=False)
    prior_distribution = {
        str(k): int(v) for k, v in
        audit["Previous_HGNC_Review_Status"].value_counts().items()
    }
    class_distribution = {
        str(k): int(v) for k, v in audit["Review_Class"].value_counts().items()
    }
    report = {
        "analysis": "Phase 2 Step 22: unmatched-gene annotation audit",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "original_robust_discovery_genes": 778,
        "original_exact_symbol_replications": 591,
        "existing_annotation_supported_provisional_replications": 640,
        "original_unmatched_reviewed": 84,
        "previous_hgnc_status_counts": prior_distribution,
        "review_class_counts": class_distribution,
        "genes_with_any_candidate_probe_annotation": int(
            (audit["Candidate_Probe_Count"] > 0).sum()),
        "genes_with_accepted_probe_candidates": int(
            (audit["Accepted_Candidate_Probe_Count"] > 0).sum()),
        "genes_with_accepted_entrez_id_linked_candidates": int(
            (audit["Accepted_Entrez_Linked_Probe_Count"] > 0).sum()),
        "genes_with_only_excluded_probe_candidates": int(
            ((audit["Candidate_Probe_Count"] > 0) &
             (audit["Accepted_Candidate_Probe_Count"] == 0)).sum()),
        "genes_without_candidate_probe_annotation": int(
            (audit["Candidate_Probe_Count"] == 0).sum()),
        "candidate_probe_rows": int(len(evidence)),
        "accepted_original_probes_reproduced": int(accepted_n),
        "reference_hgnc_approved_records": int(len(hgnc)),
        "reference_hgnc_sha256": digest(INPUTS["hgnc"]),
        "mapping_policy": (
            "CANDIDATES ONLY. Exact HGNC approved/previous names and Entrez "
            "IDs examined; alias-only matches remain ambiguous. No new "
            "gene matches or replications automatically accepted."
        ),
        "limitations": [
            "No independent probe-sequence specificity verification.",
            "No genome-coordinate remapping or raw-platform reannotation.",
            "Absence of matching annotation is not proof of absent assay coverage or expression.",
            "All original 640 provisional replications remain unchanged.",
        ],
        "outputs": {name: str(path) for name, path in OUTPUTS.items()},
    }
    OUTPUTS["report"].write_text(json.dumps(report, indent=2), encoding="utf-8")
    for name, path in OUTPUTS.items():
        print(f"Saved: {path}")

    print("\n" + "=" * 76)
    print("FINAL STEP 22 REPORT")
    print("=" * 76)
    print("Remaining original unmatched reviewed: 84")
    print("Any candidate probe annotation:",
          report["genes_with_any_candidate_probe_annotation"])
    print("Accepted-probe candidate evidence:",
          report["genes_with_accepted_probe_candidates"])
    print("All candidate probes excluded:",
          report["genes_with_only_excluded_probe_candidates"])
    print("No candidate probe annotation:",
          report["genes_without_candidate_probe_annotation"])
    print("Review-priority cases:",
          int((audit["Review_Priority"] <= 3).sum()))
    print("Original provisional replications: 640 (UNCHANGED)")
    print("Output files saved: 4")
    print("STEP 22 COMPLETED — QUALIFIED ANNOTATION LIMITATIONS DOCUMENTED")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as exc:
        print("\nSTEP 22 STOPPED SAFELY:", exc, file=sys.stderr)
        sys.exit(1)
