#!/usr/bin/env python3
"""Phase 3 — Step 28: conservative triage of 39 unresolved GSE19804 genes.

Reads archived Phase 2 outputs. Prepares per-probe evidence, exploratory
validation statistics and a manual adjudication worksheet. It NEVER changes
original 640 provisional replications or auto-accepts additional gene matches.
No internet; no re-normalization; no DE rerun; no gene-set retrieval.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import json
import math
import re

import numpy as np
import pandas as pd

PHASE3 = Path(__file__).resolve().parents[1]
PROJECT = PHASE3.parent
PHASE2 = PROJECT / "phase 2" / "step-19"
STEP19 = PHASE2 / "Step19"
STEP20 = PHASE2 / "Step20"
STEP24 = PHASE2 / "Step24"
OUT = PHASE3 / "Results" / "Step28"

INPUTS = {
    "manual39": STEP24 / "Step24_39_Unresolved_Manual_Review.csv",
    "unmatched84": STEP20 / "Step22_All_84_Unmatched_Gene_Audit.csv",
    "probe_evidence": STEP20 / "Step22_Candidate_Probe_Evidence_REVIEW_ONLY.csv",
    "probe_decisions": STEP19 / "Step19B5_Final_Probe_Mapping_Decisions.csv",
    "validation": STEP20 / "Step20A2_Primary_vs_Adjusted.csv",
    "integrated": STEP20 / "Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv",
    "hgnc": STEP20 / "Reference" / "hgnc_complete_set.txt",
}


def require_columns(df: pd.DataFrame, fields: list[str], title: str) -> None:
    missing = [c for c in fields if c not in df.columns]
    if missing:
        raise ValueError(f"{title}: missing columns {missing}; available {list(df.columns)}")


def read_csv(key: str) -> pd.DataFrame:
    path = INPUTS[key]
    if not path.is_file():
        raise FileNotFoundError(f"Missing required Phase 2 file:\n{path}")
    if key == "hgnc":
        result = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    else:
        result = pd.read_csv(path, dtype=str, keep_default_na=False, low_memory=False)
    print(f"Loaded: {path.name} ({len(result):,} records)")
    return result


def norm_id(text: str) -> str:
    s = str(text).strip()
    if s.endswith(".0") and s[:-2].isdigit():
        s = s[:-2]
    return s if s.isdigit() else ""


def id_tokens(s: str) -> set[str]:
    return set(re.findall(r"(?<!\d)\d+(?!\d)", str(s)))


def nfloat(text: str) -> float:
    try:
        return float(str(text).strip())
    except (ValueError, TypeError):
        return float("nan")


def file_hash(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def only_one(items: set[str]) -> str:
    return next(iter(items)) if len(items) == 1 else ""


def main() -> None:
    print("=" * 77)
    print("STEP 28 — 39 UNRESOLVED GENE MAPPINGS: PROBE AND STATISTICS TRIAGE")
    print("=" * 77)
    print("Read-only Phase 2 inputs | no sequence validation | no new replications")

    print("\n=== STEP 1: LOAD EXISTING EVIDENCE AND VERIFY PRIOR COUNTS ===")
    manual = read_csv("manual39")
    unmatched = read_csv("unmatched84")
    integrated = read_csv("integrated")
    validation = read_csv("validation")
    evidence = read_csv("probe_evidence")
    decisions = read_csv("probe_decisions")
    hgnc = read_csv("hgnc")

    require_columns(manual, ["Discovery_Symbol", "Discovery_logFC", "HGNC_ID",
                             "HGNC_Entrez_ID", "Review_Class", "Manual_Decision"], "Manual39")
    require_columns(unmatched, ["Discovery_Symbol", "Review_Class",
                                "Accepted_Candidate_Probe_Count"], "Unmatched84")
    require_columns(integrated, ["Gene_Symbol", "Validation_Gene_Symbol",
                                 "Match_Type", "Replicated_Both_Models"], "Integrated778")
    require_columns(validation, ["Gene_Symbol", "Primary_logFC", "Primary_FDR",
                                 "Adjusted_logFC", "Adjusted_FDR"], "Validation limma")
    require_columns(evidence, ["Discovery_Symbol", "Probe_ID", "Final_Gene_Symbol",
                               "Probe_Entrez_Gene_ID", "Mapping_Decision",
                               "Evidence_Strength", "Entrez_Consistency", "HGNC_ID"],
                    "Step22 probe evidence")
    require_columns(decisions, ["Probe_ID", "Gene_Symbol", "Entrez_Gene_ID",
                                "Mapping_Decision"], "Final probe decisions")
    require_columns(hgnc, ["hgnc_id", "symbol", "status", "entrez_id"], "HGNC")

    if not (len(manual) == 39 and len(unmatched) == 84 and len(integrated) == 778):
        raise ValueError("Unexpected Phase 2 gene counts; stop rather than recompute from altered files.")
    if not (manual["Discovery_Symbol"].is_unique and unmatched["Discovery_Symbol"].is_unique
            and validation["Gene_Symbol"].is_unique and decisions["Probe_ID"].is_unique):
        raise ValueError("Duplicated gene or probe identifiers detected.")
    if set(manual["Discovery_Symbol"]) != set(
        unmatched.loc[unmatched["Accepted_Candidate_Probe_Count"].astype(int).gt(0),
                      "Discovery_Symbol"]
    ):
        raise ValueError("The 39 manual-review genes disagree with Step 22's 84-gene audit.")
    matched = integrated.loc[integrated["Match_Type"] != "UNMATCHED"]
    if len(matched) != 694:
        raise ValueError("Expected 694 previously matched discovery genes.")
    if int(integrated["Replicated_Both_Models"].str.lower().eq("true").sum()) != 640:
        raise ValueError("The archived 640 provisional replications have changed.")
    if not set(manual["Discovery_Symbol"]).isdisjoint(set(matched["Gene_Symbol"])):
        raise ValueError("A pending candidate is already counted as a matched discovery gene.")
    if len(decisions.loc[decisions["Mapping_Decision"] == "ACCEPTED"]) != 35206:
        raise ValueError("Step 19 accepted-probe count differs from 35,206.")
    print("PASS: 39 pending, 84 unmatched, 694 matched and 640 provisional replications")

    print("\n=== STEP 2: VERIFY HGNC RECORDS AND ORIGINAL PROBE DECISIONS ===")
    approved = hgnc.loc[hgnc["status"].str.strip().str.lower() == "approved"].copy()
    if approved["hgnc_id"].duplicated().any():
        raise ValueError("Duplicate approved HGNC identifiers.")
    approved_by_id = approved.set_index("hgnc_id")
    by_probe = decisions.set_index("Probe_ID")
    val_by_symbol = validation.set_index("Gene_Symbol")
    mapped_symbols = set(matched["Validation_Gene_Symbol"])
    manual_by_gene = manual.set_index("Discovery_Symbol")

    scoped_evidence = evidence.loc[evidence["Discovery_Symbol"].isin(
        set(manual["Discovery_Symbol"]))].copy()
    if scoped_evidence.empty:
        raise ValueError("No Step 22 probe evidence for the 39 reviewed genes.")
    if scoped_evidence.duplicated(["Discovery_Symbol", "Probe_ID"]).any():
        raise ValueError("Duplicate gene/probe records in Step22 evidence.")
    missing_probes = set(scoped_evidence["Probe_ID"]) - set(by_probe.index)
    if missing_probes:
        raise ValueError(f"Evidence refers to nonexistent probes: {sorted(missing_probes)[:8]}")
    # Confirm that the Step22 recorded probe annotations still match the
    # original, accepted Step19 mapping decisions.
    checked = scoped_evidence.merge(
        decisions[["Probe_ID", "Gene_Symbol", "Entrez_Gene_ID", "Mapping_Decision"]],
        on="Probe_ID", how="left", validate="many_to_one", suffixes=("", "_Step19"))
    if not (
        (checked["Final_Gene_Symbol"] == checked["Gene_Symbol"]).all()
        and (checked["Probe_Entrez_Gene_ID"] == checked["Entrez_Gene_ID"]).all()
        and (checked["Mapping_Decision"] == checked["Mapping_Decision_Step19"]).all()
    ):
        raise ValueError("Probe-level evidence disagrees with Step19; cannot continue.")
    print(f"PASS: {len(scoped_evidence)} probe-evidence rows agree with Step19")

    print("\n=== STEP 3: ASSESS THE 39 GENE CANDIDATES WITHOUT ACCEPTING THEM ===")
    gene_rows: list[dict] = []
    probe_rows: list[dict] = []
    for _, rec in manual.iterrows():
        gene = rec["Discovery_Symbol"]
        gene_probes = scoped_evidence.loc[scoped_evidence["Discovery_Symbol"] == gene]
        kept = gene_probes.loc[gene_probes["Mapping_Decision"] == "ACCEPTED"]
        if kept.empty:
            raise ValueError(f"Manual-review gene {gene} unexpectedly has no accepted probe.")
        hgnc_id = rec["HGNC_ID"].strip()
        audit_entrez = norm_id(rec["HGNC_Entrez_ID"])
        hgnc_present = bool(hgnc_id) and hgnc_id in approved_by_id.index
        reference_entrez = norm_id(approved_by_id.loc[hgnc_id]["entrez_id"]) if hgnc_present else ""
        hgnc_symbol = str(approved_by_id.loc[hgnc_id]["symbol"]) if hgnc_present else ""
        hgnc_consistent = bool(hgnc_present and reference_entrez and reference_entrez == audit_entrez)
        # Candidates must use an accepted probe whose Entrez ID matches the
        # reviewed HGNC record. Alias-only evidence is not promoted by naming.
        linked = kept.loc[
            kept.apply(lambda row: (
                hgnc_consistent and audit_entrez in id_tokens(row["Probe_Entrez_Gene_ID"])
                and row["Entrez_Consistency"] == "MATCH"
                and row["Evidence_Strength"] == "ENTREZ_LINKED"
                and row["HGNC_ID"].strip() == hgnc_id
            ), axis=1)
        ]
        linked_symbols = set(linked["Final_Gene_Symbol"].str.strip()) - {""}
        eligible_symbols = {s for s in linked_symbols if s in val_by_symbol.index}
        candidate = only_one(eligible_symbols)
        multiple_gene_symbols = len(linked_symbols) > 1
        reused_target = bool(candidate and candidate in mapped_symbols)
        for _, p in kept.iterrows():
            probe_rows.append({
                "Discovery_Symbol": gene,
                "HGNC_ID": hgnc_id,
                "HGNC_Approved_Symbol": hgnc_symbol,
                "HGNC_Entrez_ID": audit_entrez,
                "Probe_ID": p["Probe_ID"],
                "Probe_Final_Symbol": p["Final_Gene_Symbol"],
                "Probe_Entrez_ID": p["Probe_Entrez_Gene_ID"],
                "Evidence_Strength": p["Evidence_Strength"],
                "Entrez_Consistency": p["Entrez_Consistency"],
                "Entrez_Anchored_To_Approved_HGNC": bool(
                    hgnc_consistent and audit_entrez in id_tokens(p["Probe_Entrez_Gene_ID"])
                ),
                "Original_Mapping_Decision": p["Mapping_Decision"],
                "Sequence_Verified": "NO",
            })
        discovery_logfc = nfloat(rec["Discovery_logFC"])
        primary_fc = primary_q = adjusted_fc = adjusted_q = float("nan")
        same_dir = repl = strong = None
        if candidate:
            v = val_by_symbol.loc[candidate]
            primary_fc = nfloat(v["Primary_logFC"])
            primary_q = nfloat(v["Primary_FDR"])
            adjusted_fc = nfloat(v["Adjusted_logFC"])
            adjusted_q = nfloat(v["Adjusted_FDR"])
            if all(math.isfinite(x) for x in (
                discovery_logfc, primary_fc, primary_q, adjusted_fc, adjusted_q
            )):
                same_dir = bool(np.sign(discovery_logfc) == np.sign(primary_fc)
                                == np.sign(adjusted_fc))
                repl = bool(same_dir and primary_q < .05 and adjusted_q < .05)
                strong = bool(repl and abs(primary_fc) >= 1 and abs(adjusted_fc) >= 1)
        if not hgnc_consistent:
            category = "HGNC_ID_OR_ENTREZ_UNRESOLVED"
        elif multiple_gene_symbols or len(eligible_symbols) != 1:
            category = "NON_UNIQUE_OR_MISSING_ENTREZ_TARGET"
        elif reused_target:
            category = "TARGET_ALREADY_USED_BY_MATCHED_DISCOVERY_GENE"
        elif repl is True:
            category = "EXPLORATORY_REPLICATION__SEQUENCE_AND_MANUAL_REVIEW_REQUIRED"
        else:
            category = "EXPLORATORY_NON_REPLICATION__SEQUENCE_AND_MANUAL_REVIEW_REQUIRED"
        gene_rows.append({
            "Discovery_Symbol": gene,
            "Discovery_logFC": discovery_logfc,
            "Discovery_HGNC_ID": hgnc_id,
            "Approved_HGNC_Symbol": hgnc_symbol,
            "HGNC_Entrez_ID": audit_entrez,
            "HGNC_Reference_Agreement": hgnc_consistent,
            "Previous_Review_Class": rec["Review_Class"],
            "Accepted_Probe_Rows": len(kept),
            "Direct_Entrez_Linked_Probe_Rows": len(linked),
            "Entrez_Linked_Final_Symbols": "|".join(sorted(linked_symbols)),
            "Unique_Entrez_Linked_Validation_Symbol": candidate,
            "Existing_694_Gene_Target_Collision": reused_target,
            "Primary_logFC_Exploratory": primary_fc,
            "Primary_FDR_Exploratory": primary_q,
            "Adjusted_logFC_Exploratory": adjusted_fc,
            "Adjusted_FDR_Exploratory": adjusted_q,
            "Same_Direction_Both_Models_Exploratory": same_dir,
            "FDR_Replicated_Both_Models_Exploratory": repl,
            "Strong_Replicated_Both_Models_Exploratory": strong,
            "Triage_Category": category,
            "Original_640_Gene_Count_Changed": False,
        })

    triage = pd.DataFrame(gene_rows)
    # Flag cases where more than one previously unmatched discovery gene
    # proposes the same target, even if each individual link is one-to-one.
    proposed = triage.loc[triage["Unique_Entrez_Linked_Validation_Symbol"] != ""]
    target_counts = proposed["Unique_Entrez_Linked_Validation_Symbol"].value_counts()
    triage["Candidate_Target_Multiple_Discovery_Genes"] = triage[
        "Unique_Entrez_Linked_Validation_Symbol"
    ].map(lambda s: bool(s and target_counts.get(s, 0) > 1))
    collide = triage["Candidate_Target_Multiple_Discovery_Genes"]
    triage.loc[collide, "Triage_Category"] = "MANY_TO_ONE_DISCOVERY_TO_VALIDATION_CONFLICT"
    if len(triage) != 39 or not triage["Discovery_Symbol"].is_unique:
        raise ValueError("Triage must contain exactly 39 unique discovery genes.")
    if triage["Original_640_Gene_Count_Changed"].any():
        raise ValueError("Replication count was incorrectly modified.")
    triage = triage.sort_values(["Triage_Category", "Discovery_Symbol"]).reset_index(drop=True)
    probes_out = pd.DataFrame(probe_rows).sort_values(["Discovery_Symbol", "Probe_ID"])

    print("HGNC/Entrez-linked unique target proposals:", int(
        triage["Unique_Entrez_Linked_Validation_Symbol"].ne("").sum()))
    print("Exploratory FDR+direction agreement (NOT accepted):", int(
        triage["FDR_Replicated_Both_Models_Exploratory"].eq(True).sum()))
    print("Manual/sequence-verified additional genes: 0")
    print("\nTriage categories:")
    for category, count in triage["Triage_Category"].value_counts().items():
        print(f"  {category}: {int(count)}")

    print("\n=== STEP 4: PREPARE MANUAL ADJUDICATION TABLE ===")
    review = triage[["Discovery_Symbol", "Discovery_HGNC_ID", "Approved_HGNC_Symbol",
                     "HGNC_Entrez_ID", "Unique_Entrez_Linked_Validation_Symbol",
                     "Accepted_Probe_Rows", "Direct_Entrez_Linked_Probe_Rows",
                     "Triage_Category", "Existing_694_Gene_Target_Collision",
                     "Candidate_Target_Multiple_Discovery_Genes",
                     "FDR_Replicated_Both_Models_Exploratory"]].copy()
    review["Reviewer_Decision"] = "PENDING"
    review["Sequence_Identity_Verified"] = "NO"
    review["Probe_Sequence_Source"] = ""
    review["Current_Genome_Alignment_Reference"] = ""
    review["Cross_Hybridization_Reviewed"] = "NO"
    review["Independent_Gene_Identity_Source"] = ""
    review["Reviewer_Notes"] = ""
    review["Accepted_For_Replication_Recalculation"] = "NO"

    print("\n=== STEP 5: SAVE TRACEABLE OUTPUTS ===")
    OUT.mkdir(parents=True, exist_ok=True)
    paths = {
        "triage": OUT / "Step28_All_39_Candidate_Triage.csv",
        "probes": OUT / "Step28_Accepted_Probe_Evidence.csv",
        "manual": OUT / "Step28_Manual_Adjudication_Template.csv",
        "manifest": OUT / "Step28_Input_SHA256_Manifest.csv",
        "report": OUT / "Step28_Triage_Report.json",
        "readme": OUT / "Step28_README.txt",
    }
    triage.to_csv(paths["triage"], index=False)
    probes_out.to_csv(paths["probes"], index=False)
    review.to_csv(paths["manual"], index=False)
    pd.DataFrame([{
        "Input": key,
        "File": str(path),
        "Bytes": path.stat().st_size,
        "SHA256": file_hash(path),
    } for key, path in INPUTS.items()]).to_csv(paths["manifest"], index=False)
    report = {
        "step": "Phase 3, Step 28 — conservative remaining-gene triage",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "reviewed_unresolved_genes": 39,
        "original_provisional_replicated_genes_unchanged": 640,
        "new_gene_mappings_accepted": 0,
        "new_gene_replications_accepted": 0,
        "entrez_anchored_unique_candidates": int(triage[
            "Unique_Entrez_Linked_Validation_Symbol"].ne("").sum()),
        "exploratory_fdr_and_direction_candidates": int(triage[
            "FDR_Replicated_Both_Models_Exploratory"].eq(True).sum()),
        "triage_categories": {k: int(v) for k, v in
                              triage["Triage_Category"].value_counts().items()},
        "scientific_status": "MANUAL_ADJUDICATION_PENDING__NO_SEQUENCE_VALIDATION",
        "limitations": [
            "Original probe sequences, cross-hybridization and genomic specificity have NOT been checked.",
            "Historical gene symbols and Entrez IDs alone do not prove probe-target specificity.",
            "Candidate limma statistics are exploratory and do not change the original 640 result.",
            "Manual decisions must be backed by traceable external assay/gene identity evidence.",
        ],
        "outputs": {k: str(v) for k, v in paths.items()},
    }
    paths["report"].write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    paths["readme"].write_text(
        "STEP 28 — MANUAL GENE-ID ADJUDICATION PREPARATION\n"
        "============================================\n"
        "The 39 candidate genes were NOT added to the 640 provisional replicated genes.\n"
        "Per-gene fold changes and significance are exploratory only.\n"
        "Next manual review: retrieve the exact probe sequences, assess genomic target\n"
        "specificity and cross-hybridization, verify HGNC/Entrez ID histories, and\n"
        "document evidence for each decision. Never promote a gene solely because\n"
        "its fold change and FDR agree with the discovery cohort.\n",
        encoding="utf-8")
    for path in paths.values():
        print("Saved:", path)

    print("\n" + "=" * 77)
    print("FINAL STEP 28 REPORT")
    print("=" * 77)
    print("Unresolved discovery genes reviewed: 39")
    print("Entrez-anchored unique proposals:", report["entrez_anchored_unique_candidates"])
    print("Exploratory statistical replications:", report["exploratory_fdr_and_direction_candidates"])
    print("New accepted replications: 0")
    print("Original provisional replications: 640 (UNCHANGED)")
    print("Manual sequence/gene-identity adjudication: PENDING")
    print("Output files:", len(paths))
    print("STEP 28 TRIAGE COMPLETED")


if __name__ == "__main__":
    main()
