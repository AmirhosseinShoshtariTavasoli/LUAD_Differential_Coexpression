# Cross-cohort replication of differential co-expression networks in lung adenocarcinoma with transcriptomic and proteomic evidence

Research reproducibility archive accompanying the manuscript entitled **Cross-cohort replication of differential co-expression networks in lung adenocarcinoma with transcriptomic and proteomic evidence**, currently under consideration at Biology Direct.

**Release status: publicly accessible research reproducibility archive, not an independently validated end-to-end rerun.**

The original analysis distinguished frozen RNA validation, competitive module preservation, descriptive sensitivity analyses, protein and cellular-context evidence, and a negative comparative methodological benchmark. This repository does not establish clinical utility or algorithmic superiority.

## Repository map

| Directory | Purpose |
| --- | --- |
| `scripts/` | Ordered original Python/R analysis and figure-generation scripts |
| `data/` | Source catalog and frozen discovery targets, not raw expression |
| `protocols/` | Original statistical protocol, amendments and archived designs |
| `results/` | Main, supplementary and step-level derived outputs |
| `figures/` | Main, supplementary and audit figures |
| `reproducibility/` | Archived reproducibility packages and staging utilities |
| `environment/` | Recorded environment and replay dependencies |
| `manifests/` | Execution order, source lineage, archive audits and hashes |
| `tests/` | Portable archive-derived verification |
| `docs/` | Reproduction instructions, limitations and outstanding release requirements |

## Quick check

From the repository root, run:

    python tests/verify_repository.py

Requires Python 3.10 or later, with no third-party packages.

This checks packaged hashes and recomputes selected counts from saved edge tables. It does not rerun inference from expression matrices.

Read [REPRODUCE.md](docs/REPRODUCE.md), [MISSING_INPUTS.md](docs/MISSING_INPUTS.md), and [RELEASE_REVIEW.md](docs/RELEASE_REVIEW.md) before attempting to reproduce the analyses.

See [script_execution_index.csv](manifests/script_execution_index.csv) for step order and version status.

## Cohorts

- GSE19804: 60 historical discovery pairs.
- GSE32863: 57 historical replication and methodological development pairs.
- GSE40419: 77 primary paired RNA validation pairs.
- GSE140343: 49 frozen methodological holdout pairs.
- CPTAC-LUAD (PDC000153): 101 matched protein pairs, with edge-specific complete cases.
- Human Protein Atlas v23.0: reference lung cellular expression clusters.

See [source_catalog.csv](data/source_catalog.csv).

## Citation and licensing

The associated manuscript is currently under consideration at Biology Direct.

**Author:** Amirhossein Shoshtari Tavasoli

**ORCID:** https://orcid.org/0009-0005-9985-1423

The publication DOI and final bibliographic information will be added upon publication.

Third-party datasets remain subject to their original licensing and redistribution requirements.

See [CITATION.cff](CITATION.cff) and [LICENSE_STATUS.md](LICENSE_STATUS.md) for further information.

## Verified computational replay

The original M06/M08 generators ran successfully against staged recovered archives: all 3 main and 50 supplementary CSVs matched the archived bytes.

See the [reproduction test report](docs/REPRODUCTION_TEST_REPORT.md).

This is not a full expression-to-result rerun.
