# Step 82B — Scientific gap assessment
Source: Step82_Inventory_Package.zip (75 cached reports, 10 archive inventory entries, 4/4 internal output hashes verified; archive CRC passed). Original archived bytes and historical execution hashes were not checked in this audit. No biological analyses were rerun. Phase 1 has no JSON report in the inventory; its archive is listed and referenced by Step25.

| Source report | Reusable finding | Limitation / planned action |
|---|---|---|
| Step25 / Step31 | 778 discovery DEGs; 591 exact-symbol and 49 historical-symbol provisional replications (640 total); 349 strong provisional; 87 same-direction significant exact-name pathways | Historical probe sequence not verified; independent ORA terms not independent biological mechanisms. Harmonize identifiers, preserve provisional status (84–86). |
| Step32C / Step33A | 15,228 common nonconstant genes; 1,000 selected by discovery pooled within-condition SD; 60 and 57 patient pairs | Discovery technical metadata missing; validation beadchip and batch sensitivity necessary. Test alternative universes and technical/cell composition effects (86,91,94). |
| Step41 / Step43 / Step44 / Step46 | 34 focus modules; 91 robust hub symbols; 157/200 directional edge agreements; 77/200 pointwise CI support; 27/34 module directional agreements | Existing cohorts explored; selected edges subject to winner's curse; no formal edge FDR or preservation; paired bootstrap pointwise only. Independent confirmation and formal inference (87–90). |
| Step56 | 25 externally replicated prognostic genes, 12 prioritized with adjusted TCGA support | GSE31210 only 30 deaths, prior outcome inspection, PH violations and endpoint uncertainty. Secondary evidence only. |
| Step64 | Internal ROC AUC 0.9902778; external 0.9966143; 25 selected features | Tissue classification not screening; previously explored external cohort; ranks require 15,228 genes. Secondary evidence only. |
| Step72 | Combined internal C-index 0.67625, external 0.73080; incremental intervals include zero | Incremental benefit uncertain, calibration absent, external cohort previously inspected. Secondary/negative evidence. |
| Step80 | 25 reviewed P1 pairs, 21 ingredient-target groups, two preclinical leads | 66 P2 pairs unassessed; no efficacy or safety verification; not a treatment claim. Secondary evidence only. |

## Decision
Primary manuscript: independent replication of paired differential coexpression and stable differential communities, with a possible benchmarked uncertainty-aware method. Do not equate module overlap, differential expression, enrichment, or drug annotations with causal regulation. Preserve original 80 steps. Novelty remains provisional; MetaDCN already targets cross-study differential modules. Proceed to Step83 protocol design and freeze before examining any new validation expression outcomes. Source-to-result rerun and actual figure review remain pending (Step98).
