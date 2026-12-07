"""Phase 2, Step 20B.2: cautious HGNC-based audit of 135 unmatched genes.

This is an IDENTIFIER AUDIT, not an automatic reanalysis or final validation.
Requires Step 20A.2 and Phase 1 summary already in project.
The script downloads HGNC's complete official table once (~17 MB) if absent.
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
STEP20 = ROOT / "Step20"
REF = STEP20 / "Reference"
PHASE1 = REF / "GSE19804_35H_complete_comparison.csv"
VALIDATION = STEP20 / "Step20A2_Primary_vs_Adjusted.csv"
PREVIOUS_UNMATCHED = STEP20 / "Step20B1_Unmatched_Robust_Genes.csv"
HGNC = REF / "hgnc_complete_set.txt"
HGNC_URL = (
    "https://storage.googleapis.com/public-download-files/"
    "hgnc/tsv/tsv/hgnc_complete_set.txt"
)


def require_columns(df: pd.DataFrame, columns: set[str], label: str) -> None:
    missing = columns - set(df.columns)
    if missing:
        raise ValueError(f"{label}: missing columns {sorted(missing)}")


def split_symbols(text: str | None) -> set[str]:
    return {part.strip() for part in (text or "").split("|") if part.strip()}


def download_once() -> None:
    if HGNC.is_file() and HGNC.stat().st_size > 100_000:
        print(f"Using cached HGNC file: {HGNC}")
        return
    REF.mkdir(parents=True, exist_ok=True)
    print("Downloading official HGNC complete TSV once (~17 MB)...")
    request = Request(HGNC_URL, headers={"User-Agent": "Research-HGNC-Audit/1.0"})
    tmp = HGNC.with_suffix(".txt.partial")
    try:
        with urlopen(request, timeout=70) as response, tmp.open("wb") as handle:
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                handle.write(chunk)
        if tmp.stat().st_size < 100_000:
            raise ValueError("Downloaded HGNC file is suspiciously small")
        tmp.replace(HGNC)
    except Exception as exc:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(
            "Automatic HGNC download failed. Save the official TSV manually to\n"
            f"{HGNC}\nDownload: {HGNC_URL}\nOriginal error: {exc}"
        ) from exc
    print(f"HGNC reference saved: {HGNC.name} ({HGNC.stat().st_size:,} bytes)")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_hgnc():
    approved = defaultdict(set)
    previous = defaultdict(set)
    alias = defaultdict(set)
    details = {}
    with HGNC.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        must = {"hgnc_id", "symbol", "status", "prev_symbol", "alias_symbol"}
        if not must.issubset(columns):
            raise ValueError(f"Unexpected HGNC columns: missing {sorted(must - columns)}")
        for row in reader:
            if row["status"].strip() != "Approved":
                continue
            gid = row["hgnc_id"].strip()
            symbol = row["symbol"].strip()
            if not gid or not symbol:
                continue
            if gid in details and details[gid]["symbol"] != symbol:
                raise ValueError(f"HGNC ID unexpectedly duplicated: {gid}")
            details[gid] = {
                "symbol": symbol,
                "entrez_id": row.get("entrez_id", "").strip(),
                "ensembl_gene_id": row.get("ensembl_gene_id", "").strip(),
            }
            approved[symbol].add(gid)
            for token in split_symbols(row.get("prev_symbol")):
                previous[token].add(gid)
            for token in split_symbols(row.get("alias_symbol")):
                alias[token].add(gid)
    return approved, previous, alias, details


def main() -> None:
    print("=" * 72)
    print("STEP 20B.2 — CONSERVATIVE HGNC GENE-SYMBOL AUDIT")
    print("=" * 72)
    print("\n=== STEP 1: CHECK LOCAL ANALYSIS FILES ===")
    for p in (PHASE1, VALIDATION, PREVIOUS_UNMATCHED):
        if not p.is_file():
            raise FileNotFoundError(f"Missing file: {p}")
        print("Found:", p.name)

    phase1 = pd.read_csv(PHASE1, dtype={"gene_symbol": "string"}, low_memory=False)
    valid = pd.read_csv(VALIDATION, dtype={"Gene_Symbol": "string"}, low_memory=False)
    old_missing = pd.read_csv(PREVIOUS_UNMATCHED, dtype={"Gene_Symbol": "string"}, low_memory=False)
    require_columns(phase1, {"gene_symbol", "strict_robust_strong", "median_logFC"}, "Phase1")
    require_columns(valid, {"Gene_Symbol", "Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"}, "Validation")
    require_columns(old_missing, {"Gene_Symbol"}, "Previously unmatched")
    for df, key in [(phase1, "gene_symbol"), (valid, "Gene_Symbol"), (old_missing, "Gene_Symbol")]:
        df[key] = df[key].str.strip()
        if df[key].isna().any() or df[key].duplicated().any():
            raise ValueError(f"Missing or duplicated gene symbols in {key}")

    mask = phase1["strict_robust_strong"].astype(str).str.strip().str.lower().isin(("true", "1"))
    robust = phase1.loc[mask, ["gene_symbol", "median_logFC"]].copy()
    robust = robust.rename(columns={"gene_symbol": "Gene_Symbol", "median_logFC": "Discovery_logFC"})
    if len(robust) != 778:
        raise ValueError(f"Expected 778 robust genes; got {len(robust)}")
    validation_symbols = set(valid["Gene_Symbol"].tolist())
    exact = set(robust["Gene_Symbol"]) & validation_symbols
    missing_set = set(robust["Gene_Symbol"]) - validation_symbols
    if missing_set != set(old_missing["Gene_Symbol"]):
        raise ValueError("Mismatch with Step20B.1's unmatched list. Nothing was changed.")
    print(f"Exact robust gene matches: {len(exact)}")
    print(f"Unmatched robust gene symbols: {len(missing_set)}")
    print("STEP 1: PASS")

    print("\n=== STEP 2: READ HGNC NOMENCLATURE REFERENCE ===")
    download_once()
    reference_sha = sha256(HGNC)
    approved, previous, alias, details = read_hgnc()
    print("Approved HGNC records:", len(details))
    print("HGNC reference SHA256:", reference_sha)
    print("STEP 2: PASS")

    def id_set(symbol: str):
        # Approved and formally previous symbols ONLY. Aliases are review-only.
        return approved.get(symbol, set()) | previous.get(symbol, set())

    print("\n=== STEP 3: MAP VALIDATION SYMBOLS CONSERVATIVELY ===")
    valid_by_hgnc = defaultdict(set)
    for symbol in valid["Gene_Symbol"].tolist():
        ids = id_set(symbol)
        if len(ids) == 1:
            valid_by_hgnc[next(iter(ids))].add(symbol)
    valid_lookup = valid.set_index("Gene_Symbol")

    rows = []
    for row in robust.itertuples(index=False):
        symbol = str(row.Gene_Symbol)
        if symbol not in missing_set:
            continue
        ids = id_set(symbol)
        rec = {
            "Discovery_Symbol": symbol,
            "Discovery_logFC": row.Discovery_logFC,
            "Review_Status": "",
            "HGNC_ID": "",
            "Approved_Symbol": "",
            "HGNC_Entrez_ID": "",
            "HGNC_Ensembl_ID": "",
            "Candidate_Validation_Symbol": "",
            "Candidate_Type": "",
            "Possible_Alias_HGNC_IDs": "|".join(sorted(alias.get(symbol, set()))),
            "Candidate_Primary_logFC": np.nan,
            "Candidate_Primary_FDR": np.nan,
            "Candidate_Adjusted_logFC": np.nan,
            "Candidate_Adjusted_FDR": np.nan,
            "Candidate_Direction_Consistent_Both": "",
            "Candidate_FDR_Replicated_Both": "",
        }
        if len(ids) > 1:
            rec["Review_Status"] = "AMBIGUOUS_DISCOVERY_HGNC_ID"
            rec["HGNC_ID"] = "|".join(sorted(ids))
        elif len(ids) == 0:
            rec["Review_Status"] = (
                "ALIAS_ONLY_REQUIRES_MANUAL_REVIEW" if alias.get(symbol) else "NO_HGNC_SYMBOL_LINK"
            )
        else:
            gid = next(iter(ids))
            details_row = details[gid]
            rec["HGNC_ID"] = gid
            rec["Approved_Symbol"] = details_row["symbol"]
            rec["HGNC_Entrez_ID"] = details_row["entrez_id"]
            rec["HGNC_Ensembl_ID"] = details_row["ensembl_gene_id"]
            matches = valid_by_hgnc.get(gid, set())
            if not matches:
                rec["Review_Status"] = "NO_VALIDATION_SYMBOL_FOR_HGNC_ID"
            elif len(matches) > 1:
                rec["Review_Status"] = "MULTIPLE_VALIDATION_SYMBOLS_SAME_HGNC_ID"
                rec["Candidate_Validation_Symbol"] = "|".join(sorted(matches))
            else:
                candidate = next(iter(matches))
                rec["Candidate_Validation_Symbol"] = candidate
                rec["Candidate_Type"] = (
                    "Discovery_approved__Validation_previous"
                    if symbol in approved and gid in approved[symbol] and candidate in previous and gid in previous[candidate]
                    else "Discovery_previous__Validation_approved"
                    if symbol in previous and gid in previous[symbol] and candidate in approved and gid in approved[candidate]
                    else "Formal_HGNC_symbol_equivalence"
                )
                if candidate in exact:
                    rec["Review_Status"] = "ALREADY_USED_IN_EXACT_ROBUST_MATCH"
                else:
                    rec["Review_Status"] = "UNIQUE_HGNC_LINK__VERIFY_PROBES_BEFORE_COUNTING"
                    v = valid_lookup.loc[candidate]
                    for key in ("Primary_logFC", "Primary_FDR", "Adjusted_logFC", "Adjusted_FDR"):
                        rec["Candidate_" + key] = float(v[key])
                    direction = (
                        np.sign(float(row.Discovery_logFC)) == np.sign(float(v["Primary_logFC"]))
                        and np.sign(float(row.Discovery_logFC)) == np.sign(float(v["Adjusted_logFC"]))
                    )
                    sig = direction and float(v["Primary_FDR"]) < 0.05 and float(v["Adjusted_FDR"]) < 0.05
                    rec["Candidate_Direction_Consistent_Both"] = bool(direction)
                    rec["Candidate_FDR_Replicated_Both"] = bool(sig)
        rows.append(rec)

    audit = pd.DataFrame(rows)
    if len(audit) != 135:
        raise ValueError(f"Expected 135 audit rows; got {len(audit)}")

    # Do not let two different discovery genes claim the same validation row.
    candidates = audit.loc[audit["Review_Status"] == "UNIQUE_HGNC_LINK__VERIFY_PROBES_BEFORE_COUNTING"]
    collisions = set(candidates.loc[candidates["Candidate_Validation_Symbol"].duplicated(keep=False), "Candidate_Validation_Symbol"])
    if collisions:
        audit.loc[audit["Candidate_Validation_Symbol"].isin(collisions), "Review_Status"] = (
            "COLLIDING_DISCOVERY_SYMBOLS__MANUAL_REVIEW"
        )

    print("\n=== STEP 4: CONSERVATIVE SUMMARY ===")
    counts = audit["Review_Status"].value_counts()
    for status, n in counts.items():
        print(f"{status}: {n}")

    eligible = audit[audit["Review_Status"] == "UNIQUE_HGNC_LINK__VERIFY_PROBES_BEFORE_COUNTING"]
    candidate_sig = int((eligible["Candidate_FDR_Replicated_Both"] == True).sum())
    print("Unique nomenclature candidates (NOT yet accepted):", len(eligible))
    print("Candidates showing FDR+direction in both models:", candidate_sig)
    print("No original replication counts have been modified.")

    print("\nFirst 25 original unmatched symbols and audit status:")
    cols = ["Discovery_Symbol", "Approved_Symbol", "Candidate_Validation_Symbol", "Review_Status"]
    print(audit[cols].head(25).to_string(index=False, max_colwidth=47))

    print("\n=== STEP 5: SAVE REPRODUCIBLE AUDIT FILES ===")
    detailed_file = STEP20 / "Step20B2_All_135_HGNC_Audit.csv"
    candidates_file = STEP20 / "Step20B2_Unique_HGNC_Candidates_REVIEW_ONLY.csv"
    report_file = STEP20 / "Step20B2_HGNC_Audit_Report.json"
    audit.to_csv(detailed_file, index=False)
    eligible.to_csv(candidates_file, index=False)
    report = {
        "step": "20B.2",
        "mode": "identifier_audit_only__no_auto_merge",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "reference_url": HGNC_URL,
        "reference_sha256": reference_sha,
        "discovery_strict_robust": 778,
        "exact_symbol_matched": len(exact),
        "unmatched_symbols_audited": len(audit),
        "review_status_counts": {str(k): int(v) for k, v in counts.items()},
        "unique_formal_HGNC_candidates_pending_review": len(eligible),
        "candidates_FDR_direction_both_pending_review": candidate_sig,
        "original_confirmed_FDR_direction_both": 591,
        "original_confirmed_strong_both": 327,
        "no_auto_added_to_replication": True,
        "pending": "Review original platform probe and Entrez mappings before recomputing replication",
    }
    report_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
    for p in (detailed_file, candidates_file, report_file):
        print("Saved:", p)

    print("\n" + "=" * 72)
    print("FINAL STEP 20B.2 AUDIT REPORT")
    print("=" * 72)
    print("Original unmatched:", len(audit))
    print("Unique formal HGNC candidates (pending review):", len(eligible))
    print("Candidate statistical replications (pending review):", candidate_sig)
    print("Original reported validated genes (unchanged): 591")
    print("STEP 20B.2 COMPLETED — MANUAL / PROBE REVIEW NEXT")


if __name__ == "__main__":
    main()
