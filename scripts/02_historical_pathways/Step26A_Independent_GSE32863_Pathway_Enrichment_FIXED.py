#!/usr/bin/env python3
"""
PHASE 3, STEP 26A — Independent GSE32863 over-representation analysis (ORA).

Input (read-only):
    ../phase 2/step-19/Step20/Step20A2_Chip_Adjusted_Limma.csv
    ../phase 2/step-19/Step20/Reference/hgnc_complete_set.txt

Place this script in phase 3/Scripts/ (preferred) or directly in phase 3/.
Requires pandas, numpy, scipy; uses Python standard library for downloads.

Methods:
- Analyze complete adjusted limma results, not discovery-filtered genes.
- Conservative HGNC approved/unique-previous-symbol harmonization (never alias-only).
- Exclude unresolved and colliding gene mappings rather than double-count genes.
- For each Enrichr library, background = all uniquely mapped, assayed genes
  annotated in at least one set of that library (library-specific testable universe).
- Test UP and DOWN gene lists separately (adjusted p < 0.05, no |log2FC| gate).
- One-sided hypergeometric over-representation; BH-FDR within library x direction.
- GMT gene sets saved with SHA256 checksums for reproducibility.

Scientific caveats:
- ORA is threshold dependent; subsequent rank-based GSEA is recommended.
- Gene sets overlap; pathways are not statistically independent.
- Gene-symbol harmonization isn't sequence-level probe validation.
- Results are independent of *discovery-gene selection*, but gene-set knowledge
  and cohort/platform confounders are not entirely independent.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

EXPECTED_ROWS = 24868
FDR_CUTOFF = 0.05
MIN_SET_SIZE = 10
MAX_SET_SIZE = 500

LIBRARIES = {
    "GO_Biological_Process_2025": 1500,
    "Reactome_Pathways_2024": 800,
    "KEGG_2021_Human": 150,
}

ENRICHR_ENDPOINT = "https://maayanlab.cloud/Enrichr/geneSetLibrary"

HERE = Path(__file__).resolve().parent
PHASE3 = HERE.parent if HERE.name.lower() == "scripts" else HERE
PROJECT = PHASE3.parent
PHASE2 = PROJECT / "phase 2" / "step-19"
INPUT = PHASE2 / "Step20" / "Step20A2_Chip_Adjusted_Limma.csv"
HGNC = PHASE2 / "Step20" / "Reference" / "hgnc_complete_set.txt"
OUTPUT = PHASE3 / "Results" / "Step26A"
GMT_DIR = OUTPUT / "GeneSet_Libraries"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_limma(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Validation limma CSV not found: {path}")
    # Keep gene symbols literally: pandas otherwise treats strings such as
    # "NA" and "NULL" as missing. This is inappropriate for identifier fields.
    d = pd.read_csv(
        path, dtype={"Gene_Symbol": str}, keep_default_na=False,
        low_memory=False,
    )
    required = {"Gene_Symbol", "logFC", "adj.P.Val", "P.Value", "t"}
    if not required.issubset(d.columns):
        raise ValueError(f"Missing columns: {sorted(required - set(d.columns))}")
    if len(d) != EXPECTED_ROWS:
        raise ValueError(f"Expected {EXPECTED_ROWS:,} genes; found {len(d):,}")

    raw = d["Gene_Symbol"].astype(str).str.strip()
    blanks = raw.eq("")
    if blanks.any():
        # Never silently invent names or discard truly unlabelled assayed genes.
        rows = (np.flatnonzero(blanks.to_numpy())[:10] + 2).tolist()
        raise ValueError(
            f"Limma input has {int(blanks.sum())} genuinely empty gene "
            f"symbol(s); example CSV line numbers: {rows}. "
            "Inspect the original CSV rather than automatically dropping rows."
        )
    duplicates = raw.duplicated(keep=False)
    if duplicates.any():
        examples = raw.loc[duplicates].drop_duplicates().head(10).tolist()
        raise ValueError(
            f"Limma input has {int(duplicates.sum())} rows with exactly "
            f"duplicated gene symbols; examples: {examples}. "
            "Check Step 20A.2 preprocessing before pathway analysis."
        )

    # Uppercasing is for conservative HGNC lookups ONLY. Two originally
    # distinct case variants can collide; they are not an input-file failure.
    # The harmonize() function excludes every colliding canonical identifier
    # from ORA and records the reason in the audit.
    normalized = raw.str.upper()
    case_conflicts = normalized.duplicated(keep=False)
    if case_conflicts.any():
        examples = raw.loc[case_conflicts].head(12).tolist()
        print(
            f"NOTE: {int(case_conflicts.sum())} input rows share a gene "
            f"symbol after case normalization; will audit and exclude "
            f"colliding canonical IDs. Examples: {examples}", flush=True,
        )
    d["Raw_Gene_Symbol"] = raw
    d["Gene_Symbol"] = normalized
    for c in ("logFC", "adj.P.Val", "P.Value", "t"):
        d[c] = pd.to_numeric(d[c], errors="raise")
        if not np.isfinite(d[c].to_numpy(dtype=float)).all():
            raise ValueError(f"Non-finite values in {c}")
    if not d["adj.P.Val"].between(0, 1).all():
        raise ValueError("Adjusted p-values outside [0,1]")
    if not d["P.Value"].between(0, 1).all():
        raise ValueError("P-values outside [0,1]")
    return d


def hgnc_index(path: Path):
    if not path.is_file():
        raise FileNotFoundError(
            "Local HGNC reference not found: " + str(path)
            + "\nThis was already downloaded during Step 20B.2; do not download again."
        )
    h = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    if not {"hgnc_id", "symbol", "prev_symbol"}.issubset(h.columns):
        raise ValueError("HGNC file does not have hgnc_id, symbol, and prev_symbol")
    if "status" in h.columns:
        h = h[h["status"].str.strip().eq("Approved")].copy()
    approved = set(h["symbol"].str.strip().str.upper()) - {""}
    previous: dict[str, set[str]] = {}
    for approved_symbol, old_symbols in zip(h["symbol"], h["prev_symbol"]):
        current = approved_symbol.strip().upper()
        for old in old_symbols.split("|"):
            old = old.strip().upper()
            if old and old != current:
                previous.setdefault(old, set()).add(current)
    return approved, previous, len(h)


def harmonize(d: pd.DataFrame, approved: set[str], previous: dict[str, set[str]]):
    rows = []
    for orig in d["Gene_Symbol"]:
        if orig in approved:
            rows.append((orig, "APPROVED_EXACT"))
        elif orig in previous and len(previous[orig]) == 1:
            rows.append((next(iter(previous[orig])), "UNIQUE_HGNC_PREVIOUS_SYMBOL"))
        elif orig in previous:
            rows.append(("", "AMBIGUOUS_HGNC_PREVIOUS_SYMBOL"))
        else:
            rows.append(("", "NOT_APPROVED_OR_UNIQUE_PREVIOUS"))
    audit = d[["Raw_Gene_Symbol", "Gene_Symbol", "logFC", "adj.P.Val"]].copy()
    audit.columns = ["Original_Symbol", "Lookup_Symbol", "logFC", "adj.P.Val"]
    audit["Canonical_Symbol"] = [r[0] for r in rows]
    audit["Mapping_Status"] = [r[1] for r in rows]
    valid = audit["Canonical_Symbol"] != ""
    duplicate_canon = audit.loc[valid, "Canonical_Symbol"].value_counts()
    collisions = set(duplicate_canon.index[duplicate_canon > 1])
    audit["Included_In_ORA"] = valid & ~audit["Canonical_Symbol"].isin(collisions)
    audit.loc[valid & ~audit["Included_In_ORA"], "Mapping_Status"] = "COLLISION_EXCLUDED"
    mapped = audit.loc[audit["Included_In_ORA"]].copy()
    if mapped["Canonical_Symbol"].duplicated().any():
        raise AssertionError("Canonical symbols must be unique after collision exclusion")
    return audit, mapped, collisions


def read_gmt(path: Path) -> dict[str, set[str]]:
    terms = {}
    with path.open("r", encoding="utf-8-sig", errors="replace") as stream:
        for line_num, line in enumerate(stream, start=1):
            line = line.rstrip("\r\n")
            if not line or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            # Standard GMT has term, description, gene1, gene2, ...;
            # Enrichr's export uses a blank description (two tabs).
            if len(parts) < 3:
                continue
            term = parts[0].strip().strip('"')
            if not term:
                continue
            genes = set()
            for token in parts[2:]:
                # Enrichr sometimes appends annotation/weight after a comma.
                gene = token.strip().strip('"').split(",", 1)[0].strip().upper()
                if gene and gene not in {"NA", "N/A", "NULL", "NAN"}:
                    genes.add(gene)
            if genes:
                terms.setdefault(term, set()).update(genes)
    return terms


def download_or_load_library(lib: str, min_terms: int):
    GMT_DIR.mkdir(parents=True, exist_ok=True)
    target = GMT_DIR / f"{lib}.gmt"
    url = f"{ENRICHR_ENDPOINT}?mode=text&libraryName={quote(lib)}"
    if not target.is_file():
        print(f"Downloading {lib} (one-time, cached for reproducibility)...", flush=True)
        req = Request(url, headers={
            "User-Agent": "Mozilla/5.0 (compatible; academic-pathway-analysis/1.0)",
            "Accept": "text/plain, */*",
        })
        try:
            with urlopen(req, timeout=120) as response:
                content = response.read()
        except (HTTPError, URLError, TimeoutError, OSError) as exc:
            raise RuntimeError(
                f"Could not download Enrichr gene-set library {lib}: {exc}\n"
                f"Please open this exact URL in a browser:\n{url}\n"
                f"Save the original text directly as: {target}\n"
                "Then rerun the script. Existing downloads will be reused."
            ) from exc
        if len(content) < 5000 or b"<html" in content[:2000].lower():
            raise RuntimeError(f"Invalid or truncated response for {lib}; URL: {url}")
        temp = target.with_suffix(".gmt.part")
        temp.write_bytes(content)
        parsed = read_gmt(temp)
        if len(parsed) < min_terms:
            temp.unlink(missing_ok=True)
            raise RuntimeError(
                f"Downloaded {lib} contained only {len(parsed)} gene sets,"
                f" expected at least {min_terms}. URL: {url}"
            )
        temp.replace(target)
    parsed = read_gmt(target)
    if len(parsed) < min_terms:
        raise RuntimeError(
            f"Cached file {target} contains only {len(parsed)} gene sets. "
            "Replace it with the complete original GMT from " + url
        )
    print(f"  {lib}: {len(parsed):,} original gene sets, SHA256 {sha256(target)[:16]}...")
    return parsed, target, url


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    if p.size == 0:
        return p.copy()
    if not np.isfinite(p).all() or not ((p >= 0) & (p <= 1)).all():
        raise ValueError("Invalid hypergeometric p-values")
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = np.minimum.accumulate((ranked * len(p) / np.arange(1, len(p)+1))[::-1])[::-1]
    result = np.empty_like(q)
    result[order] = np.clip(q, 0, 1)
    return result


def analyze_library(lib: str, raw_sets: dict[str, set[str]], mapped: pd.DataFrame):
    measured = set(mapped["Canonical_Symbol"])
    union_annotated = set().union(*raw_sets.values()) if raw_sets else set()
    universe = measured & union_annotated
    if len(universe) < 250:
        raise RuntimeError(f"Too few measured genes in {lib} annotation universe: {len(universe)}")

    records = []
    eligible_terms = []
    for term, genes in raw_sets.items():
        in_universe = genes & universe
        if MIN_SET_SIZE <= len(in_universe) <= MAX_SET_SIZE:
            eligible_terms.append((term, in_universe))
    if len(eligible_terms) < 50:
        raise RuntimeError(f"Too few eligible gene sets in {lib}: {len(eligible_terms)}")

    sig = mapped.loc[mapped["adj.P.Val"] < FDR_CUTOFF]
    directions = {
        "UP": set(sig.loc[sig["logFC"] > 0, "Canonical_Symbol"]) & universe,
        "DOWN": set(sig.loc[sig["logFC"] < 0, "Canonical_Symbol"]) & universe,
    }
    if any(len(s) == 0 for s in directions.values()):
        raise RuntimeError(f"No UP or DOWN genes after background filtering for {lib}")

    for direction, selected in directions.items():
        M = len(universe)
        N = len(selected)
        subset = []
        for term, s in eligible_terms:
            K = len(s)
            overlap = selected & s
            k = len(overlap)
            p = float(hypergeom.sf(k - 1, M, K, N)) if k > 0 else 1.0
            fold = (k / N) / (K / M) if K and N else 0.0
            subset.append({
                "Library": lib,
                "Direction": direction,
                "Pathway": term,
                "Background_N": M,
                "Selected_Genes_N": N,
                "Pathway_Measured_K": K,
                "Overlap_k": k,
                "P_Value": p,
                "Fold_Enrichment": fold,
                "Overlap_Genes": ";".join(sorted(overlap)),
            })
        q = bh_fdr(np.asarray([x["P_Value"] for x in subset]))
        for rec, adjusted in zip(subset, q):
            rec["BH_FDR"] = float(adjusted)
            rec["Significant"] = bool(adjusted < 0.05 and rec["Overlap_k"] >= 3)
        records.extend(subset)
    return pd.DataFrame(records), universe, directions, len(eligible_terms)


def main():
    print("=" * 77)
    print("STEP 26A — INDEPENDENT GSE32863 PATHWAY OVER-REPRESENTATION (ORA)")
    print("=" * 77)
    print("No discovery-gene filtering; no DE rerun; versioned gene-set references")
    OUTPUT.mkdir(parents=True, exist_ok=True)

    print("\n=== STEP 1: VERIFY INDEPENDENT GSE32863 LIMMA INPUT ===")
    limma = load_limma(INPUT)
    sig = limma[limma["adj.P.Val"] < FDR_CUTOFF]
    up = int((sig["logFC"] > 0).sum())
    down = int((sig["logFC"] < 0).sum())
    print(f"Genes: {len(limma):,} | FDR < 0.05: {len(sig):,} | UP: {up:,} | DOWN: {down:,}")
    print("STEP 1: PASS")

    print("\n=== STEP 2: CONSERVATIVE NOMENCLATURE HARMONIZATION ===")
    approved, prev, approved_count = hgnc_index(HGNC)
    mapping_audit, mapped, collisions = harmonize(limma, approved, prev)
    mapped_count = len(mapped)
    print(f"HGNC approved records: {approved_count:,}")
    print(f"Unique canonical, measurable symbols: {mapped_count:,}")
    print("Mapping outcomes:")
    for label, count in mapping_audit["Mapping_Status"].value_counts().items():
        print(f"  {label}: {count:,}")
    print(f"Canonical-symbol collisions excluded: {len(collisions):,} distinct symbols")
    if mapped_count < 10000:
        raise RuntimeError("HGNC mapping coverage unexpectedly low (<10,000 genes)")
    mapping_file = OUTPUT / "Step26A_Gene_Mapping_Audit.csv"
    mapping_audit.to_csv(mapping_file, index=False)
    print("STEP 2: PASS")

    print("\n=== STEP 3: LOAD ORIGINAL PATHWAY GENE SETS ===")
    all_results = []
    manifest = []
    enrichment_summary = []
    universe_by_library = {}
    for lib, min_terms in LIBRARIES.items():
        raw, file, url = download_or_load_library(lib, min_terms)
        print(f"\n=== STEP 4: ORA — {lib} ===")
        result, background, direction_lists, term_count = analyze_library(lib, raw, mapped)
        all_results.append(result)
        universe_by_library[lib] = background
        manifest.append({
            "Library": lib, "Source_URL": url, "Local_File": str(file),
            "SHA256": sha256(file), "Original_Terms": len(raw),
            "Tested_Terms_Per_Direction": term_count,
            "Assayed_Annotated_Background": len(background),
            "Selected_Up": len(direction_lists["UP"]),
            "Selected_Down": len(direction_lists["DOWN"]),
        })
        for direction in ("UP", "DOWN"):
            s = result[result["Direction"] == direction]
            n = int(s["Significant"].sum())
            enrichment_summary.append({
                "Library": lib, "Direction": direction,
                "Background_Genes": len(background),
                "DE_Selected_Within_Background": len(direction_lists[direction]),
                "Tested_Terms": len(s), "BH_FDR_Significant_Terms": n,
            })
            print(f"{direction}: background {len(background):,}, selected {len(direction_lists[direction]):,}, "
                  f"tested {len(s):,}, BH-FDR<0.05 (k>=3): {n:,}")

    print("\n=== STEP 5: SAVE REPRODUCIBLE RESULTS ===")
    all_df = pd.concat(all_results, ignore_index=True)
    all_df = all_df.sort_values(
        ["Library", "Direction", "BH_FDR", "P_Value", "Pathway"],
        kind="mergesort"
    ).reset_index(drop=True)
    significant = all_df[all_df["Significant"]].copy()
    top = all_df.groupby(["Library", "Direction"], sort=True).head(20).copy()
    manifest_df = pd.DataFrame(manifest)
    summary_df = pd.DataFrame(enrichment_summary)

    files = {
        "Step26A_All_ORA_Tests.csv": all_df,
        "Step26A_Significant_Pathways.csv": significant,
        "Step26A_Top20_Per_Library_Direction.csv": top,
        "Step26A_Gene_Set_Manifest.csv": manifest_df,
        "Step26A_Enrichment_Summary.csv": summary_df,
        "Step26A_Mapped_Gene_Statistics.csv": mapped,
    }
    for name, df in files.items():
        path = OUTPUT / name
        df.to_csv(path, index=False)
        print(f"Saved: {name} ({len(df):,} rows)")
    report = {
        "Analysis": "Step26A independent cohort ORA",
        "Timestamp_UTC": datetime.now(timezone.utc).isoformat(),
        "Dataset": "GSE32863",
        "Contrasts": "Tumor vs Normal; paired adjusted limma",
        "Input": str(INPUT),
        "Input_SHA256": sha256(INPUT),
        "HGNC_SHA256": sha256(HGNC),
        "Tested_Genes": int(len(limma)),
        "Original_FDR_Significant": int(len(sig)),
        "Original_FDR_Significant_UP": up,
        "Original_FDR_Significant_DOWN": down,
        "Canonical_Mapped_Eligible_Genes": int(mapped_count),
        "Canonical_Collisions_Excluded": len(collisions),
        "Gene_Set_Size_Min_Max": [MIN_SET_SIZE, MAX_SET_SIZE],
        "Multiple_Testing": "Benjamini-Hochberg within each library and direction over all tested terms",
        "Significance": "BH_FDR < 0.05 AND overlap >= 3 for reporting",
        "Method": "One-tailed hypergeometric over-representation, separate UP/DOWN",
        "Universe": "Per-library intersection of assayed uniquely mapped HGNC genes and the full union of library gene sets",
        "HGNC_Mapping": "Approved symbols and unique formally previous symbols; exclude aliases, unresolvable and collisions",
        "Gene_Set_Manifest": manifest,
        "Per_Library_Direction": enrichment_summary,
        "Independent_Of_Discovery_Selection": True,
        "Formal_Enrichment_Performed": True,
        "Ranked_GSEA_Performed": False,
        "Caveats": [
            "No independent probe-sequence verification of historical symbols",
            "ORA is threshold-dependent and uses a gene-set-annotated background per library",
            "Enrichment of a DOWN gene list does not imply pathway inhibition or causation",
            "Pathways overlap and are not independent; separate libraries contain redundant concepts",
            "Do not directly compare FDR values across libraries as if a single test family",
            "Results do not change Phase 2's provisional gene replication counts",
        ],
    }
    (OUTPUT / "Step26A_Report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    readme = (
        "STEP 26A — INDEPENDENT GSE32863 ORA\n\n"
        "Inputs: full adjusted paired-limma results from Phase 2, local HGNC complete TSV, "
        "three cached version-named Enrichr GMT libraries.\n"
        "Method: gene symbols normalized through approved HGNC or uniquely previous-approved symbols; "
        "ambiguous mappings, alias-only matches, and collisions excluded.\n"
        "For each gene-set library, the background comprises every unique tested/mapped gene "
        "that is annotated in at least one gene set from that library.\n"
        "UP and DOWN genes selected at adjusted limma p < 0.05 without a fold-change cutoff.\n"
        "Hypergeometric upper-tail tests for all gene sets with 10-500 background genes.\n"
        "BH separately across all tested terms per library and per direction.\n"
        "Significant summary requires BH FDR < 0.05 and at least 3 overlapping genes.\n"
        "Gene sets and checksums are saved. No Phase 1 result is used in enrichment selection.\n"
        "Important: This is independent over-representation testing, not ranked GSEA; "
        "downregulated-gene enrichment does not establish pathway inhibition.\n"
        "Next step: compare enriched pathway terms with Phase 1 discovery patterns, "
        "inspect gene-level drivers, and consider rank-based GSEA as sensitivity analysis.\n"
    )
    (OUTPUT / "Step26A_README.txt").write_text(readme, encoding="utf-8")
    print("Saved: Step26A_Report.json, Step26A_README.txt, Step26A_Gene_Mapping_Audit.csv")

    print("\n" + "=" * 77)
    print("FINAL STEP 26A REPORT")
    print("=" * 77)
    print(f"Tested validation genes: {len(limma):,}")
    print(f"Eligible unique HGNC-mapped genes: {mapped_count:,}")
    print(f"Original adjusted-limma FDR<0.05: UP {up:,}, DOWN {down:,}")
    print(f"Total pathway tests (including zero overlap): {len(all_df):,}")
    print(f"BH-significant pathways (per library and direction): {len(significant):,}")
    for row in enrichment_summary:
        print(f"  {row['Library']} / {row['Direction']}: {row['BH_FDR_Significant_Terms']} "
              f"of {row['Tested_Terms']} terms")
    print("Gene-set source snapshots: cached with SHA256 checksums")
    print("Phase 2 gene replication results: UNCHANGED")
    print(f"Output directory: {OUTPUT}")
    print("STEP 26A COMPLETED — NEXT: INDEPENDENT PATHWAY COMPARISON")


if __name__ == "__main__":
    main()
