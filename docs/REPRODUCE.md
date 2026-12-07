# Reproduction guide

## A. Inspect the archived result tables
1. Run `python tests/verify_repository.py` at repository root.
2. Start with `results/by_step/98/Step98_Claim_Ledger.csv`, `results/by_step/97/Step97_Integrated_Edge_Evidence.csv`, main and supplementary tables.
3. Check `manifests/archive_member_audit.csv` and `manifests/extracted_payload_provenance.csv`. Original ZIP bytes are kept because downstream scripts pin SHA-256 values.

## B. Regenerate publication figures and supplementary package
From the repository root (PowerShell or shell), in a new environment:

```text
python -m venv .venv
# activate the environment for your platform
python -m pip install -r environment/requirements-figure-replay.txt
python reproducibility/stage_archives.py --local-only ../LOCAL_ONLY_DO_NOT_UPLOAD --out ../LUAD_replay_archives
python scripts/10_manuscript_outputs/M06_Generate_Figures_Tables.py --archives ../LUAD_replay_archives --out ../LUAD_replay_main
python scripts/10_manuscript_outputs/M08_Build_Supplement.py --source-dir ../LUAD_replay_archives
```

Use the bundled `LOCAL_ONLY_DO_NOT_UPLOAD` sibling directory, not a public GitHub clone alone. The helper requires all recovered originals so their bytes can be checked; the plotting scripts recheck their own dependencies. Output images may differ at the byte level with fonts/software versions. Do not silently replace frozen reference outputs.

## C. Recreate original analytical workspace
The repository order is for browsing, **not an executable linear pipeline**. Original scripts use `Path(__file__).resolve().parent.parent` and cross-phase paths, and some expect specific historical data files, reports, Python/R runtimes, frozen archive digests and recorded manual-review attestations. Restore original directory names (e.g. `phase 11/Scripts`, `phase 11/Results/Step86`, `phase 12/Scripts`, `phase 12/Results/Step87`, `phase 13/Results/Step94`, `phase 14/Scripts`, `phase 15/Scripts`, `phase 10/References`). Use the execution index and inspect each script's argument parser and path constants; historical phases 1–4 have additional nested paths. Run only a reviewed final variant where superseded versions exist, preserving original filenames for imports. Step94C uses Step94B with `--run-fresh-simulations` and the reviewed freeze SHA; it is not a missing standalone Step94C script. Never use attestation flags to assert an untrue precondition. Do not bypass pinned hashes.

Order: historical preprocessing/discovery (1–46; incomplete recovery), protocol and historical inventory (81–83), cohort metadata/calibration/input lock (84–86), primary inference and uncertainty (87–89), modules/robustness (90–91), development and benchmarks/holdout (92–94), orthogonal evidence (95–97), final audit (98), figure/supplement generation (M06/M08). Historical clinical/drug branches 47–80 are outside the manuscript scope.

For a source-to-result rerun, obtain missing original files listed in `MISSING_INPUTS.md`, reconstruct the original workspace, record exact dependency versions, acquire the source datasets under their terms, revalidate pairing and mapping, then compare new result summaries to frozen outputs. A full rerun was not performed for this package.

## Packaging replay verification
See [REPRODUCTION_TEST_REPORT.md](REPRODUCTION_TEST_REPORT.md). Both original publication-output generators ran successfully in the packaging environment; all 53 main and supplementary CSV files matched their archived bytes.
