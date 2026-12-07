# Scope and outstanding publication checks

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

## Review before publication
- [ ] Visually inspect all final figures, including historical figures selected for publication.
- [ ] Resolve any legacy missing or mismatched files; phase 2/3 archives without pinned prior digest have only current hash/CRC checks.
- [ ] Perform or document independent raw-data/model reruns as appropriate; not performed in this audit.
- [ ] Verify literature novelty, source references and reporting requirements.
- [ ] Check redistribution permissions and redact sensitive individual data.
- [ ] Author review, journal scope, manuscript editing and submission.
