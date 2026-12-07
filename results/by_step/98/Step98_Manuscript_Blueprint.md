# Manuscript preparation — proposed scope, not final submission

## Working title
Cross-cohort replication of lung adenocarcinoma differential coexpression networks with protein and cellular-context evidence

## Central question and structure
Evaluate whether discovery-selected tumor–adjacent-normal differential correlations recur in a separate patient-paired RNA study, with a frozen global directional statistic and secondary edge procedure. Treat competitive module preservation and sensitivity analyses as separate objectives. Benchmark reproducibility-aware edge weighting against established ranking baselines in fresh simulations and a frozen independent-study holdout. Provide descriptive orthogonal protein and reference lung cell context. Do not frame the candidate as a superior algorithm.

## Proposed manuscript sections
1. Introduction: differential expression versus rewiring; replication gap; contributions and limits. Verify current novelty literature and citations before submission.
2. Methods: cohort roles and pairing; discovery selection; annotation and processing; protocol amendments and bounded calibration; primary and secondary hypotheses; bootstrap uncertainty; competitive module testing and sensitivity analyses; benchmark firewall; protein completeness and HPA threshold; post-analysis convergence rule.
3. Results: lead with global and secondary RNA results, then historical agreement, module preservation, robustness, negative benchmark result, protein coverage and cellular context. Report denominators and missingness throughout.
4. Discussion: reproducibility evidence, modest protein effect magnitudes, method limitations, selection, confounding and missingness. No clinical or causal claims. Legacy clinical prediction and drug screens belong in separate exploratory supplementary context or separate manuscripts, not in the primary claim.
5. Reproducibility: publish permissible source identifiers, frozen protocol, amendments, versioned scripts, environment and result tables; review redistribution terms and any clinical identifiers before release.

## Study roles
- GSE19804: historical discovery (60 paired patients).
- GSE32863: historical replication/development (57 paired patients); variants reuse individuals.
- GSE40419: independent-study primary RNA validation (77 paired patients; 198/200 mapped edges), not used for method tuning.
- GSE140343: frozen methodological holdout (49 paired patients; 998/1000 genes), not a new significance test of the 200-edge family.
- CPTAC-LUAD PDC000153 via LinkedOmics: paired protein context (101 matched patients; edge-specific complete subsets).
- HPA v23.0: 27 reference-lung clusters, 11 labels; reference expression context only.

## Claim ledger
Use Step98_Claim_Ledger.csv as the quantitative source of truth; historical items are explicitly cached, not newly reproduced from raw data.

## Three RNA-confirmed edges with descriptive convergent evidence
| Gene pair | RNA aligned delta r | Protein aligned delta r | Complete protein pairs |
|---|---:|---:|---:|
| PTGDS – FABP4 | 0.6964 | 0.0339 | 101 |
| ENPP2 – IL7R | 0.8266 | 0.2864 | 61 |
| RASGRP1 – PPP1R14A | 0.5104 | 0.0582 | 40 |

## Figure and table plan
- Main workflow schematic: cohorts, roles, protocol freeze and separate evidence families (draft still required).
- RNA primary figure: global effect and descriptive bootstrap interval, plus edge-level outcomes (use Step87–88; review labels and units).
- Module/robustness figure: separate competitive preservation and descriptive sensitivities (Step90–91).
- Prepared Figure1: stacked evidence coverage using the original 200 denominator; cellular criterion is reference detection, not direction agreement.
- Prepared Figure2: fresh non-null simulation mean F1 and independent holdout direction agreement, separate axes and distinct denominators; proposed method highlighted, not claimed best.
- Supplementary tables: all 200 frozen edges and flags, calibration cells, module tests, benchmark per-scenario summaries and negative results, protein availability, HPA profile coverage.

## Mandatory qualifications and remaining publication checks
- Archive-level verification of cached outputs and arithmetic; no full source-to-result rerun, independent refitting, or raw-data reanalysis in Step98.
- Primary RNA global and secondary decisions use a fixed simulation-calibrated procedure with bounded tested scenarios, not universal type-I/FWER guarantees. Bootstrap percentile intervals are descriptive. No experiment-wide joint error-control claim.
- Historical RNA cohorts were used for discovery or development. GSE40419 is a separate primary validation study; GSE140343 is a frozen algorithm holdout, not a second confirmatory test of the 200-edge family. Donor-level independence is not established by accession differences.
- RNA platforms, transcript aggregation, tissue mixture, batch, selection bias and residual composition/purity confounding remain. Sensitivity analyses are descriptive.
- Competitive module preservation tests are conditional on gene-label exchangeability, not the full NetRep procedure. Module connectivity change is descriptive.
- The candidate does not consistently outperform Fisher. Fixed-density ranking selects edges in null simulations; no calibrated edge-selection FDR or new community optimizer claim. DGCA verifies ranking implementation; full MetaDCN comparison unavailable.
- Protein coverage is selective (68/200), complete-case subsets differ between edges, and only four of 20 RNA-confirmed edges are measurable. No protein-level significance tests.
- HPA v23.0 cluster-level reference expression is not within-cell coexpression, direct interaction, disease-specific single-cell validation, or control for tumor composition.
- The 23 convergent and three confirmed-convergent edges arise from post-analysis descriptive intersection, not a new significance tier or biological causal proof.
- Legacy DE, survival, tissue classification, prognostic modeling and drug annotation are separate evidence families. Historical-symbol replications remain provisional, prior clinical outcome inspection limits blinding, incremental C-index intervals include zero, and no drug efficacy or safety has been verified.
- Historical figure visual review and full model/raw-data reruns are still pending. Manuscript drafting, author review, figure review, reference verification, licensing and journal submission requirements remain outside automated QC.
