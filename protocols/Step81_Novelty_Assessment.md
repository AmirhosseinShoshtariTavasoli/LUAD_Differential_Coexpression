# Step 81 — Targeted novelty assessment
Date: 2026-12-05
Status: TARGETED_PRELIMINARY_REVIEW; novelty not established.
Scope: paired tumor–adjacent-normal lung adenocarcinoma differential coexpression, module discovery and preservation, cross-cohort replication, and biological confounding.
Search approach: targeted web searches for lung adenocarcinoma differential coexpression and GSE19804/GSE32863; differential module detection and multi-cohort methods; dependent correlation comparisons; cell composition and mean-expression confounding; recent literature. Not a systematic database search, no exhaustive inclusion/exclusion flow.

| Reference | Established contribution | Implication for proposed method |
|---|---|---|
| DiffCoEx (2010), https://doi.org/10.1186/1471-2105-11-497 | De novo differential coexpression modules | Benchmark differential modules, not just ordinary coexpression |
| Module preservation (2011), https://doi.org/10.1371/journal.pcbi.1001057 | Formal preservation statistics | Overlap alone is insufficient |
| DICER (2013), https://pmc.ncbi.nlm.nih.gov/articles/PMC3591264/ | Differential correlation meta-modules | Compare modular differential structure |
| LUAD network rewiring (2013), https://www.nature.com/articles/ncomms2660 | Paired lung cancer expression/network investigation | LUAD rewiring is not itself novel |
| DGCA (2016), https://doi.org/10.1186/s12918-016-0349-1 | Differential correlation testing | Standard independent-label permutation cannot be assumed valid for paired data |
| NetRep (2016), https://www.sciencedirect.com/science/article/pii/S2405471216302174 | Permutation module preservation | Use established formal preservation baseline |
| MetaDCN (2017), https://doi.org/10.1093/bioinformatics/btw788 | Cross-study consensus differential coexpression modules | Closest methodological competitor; cross-cohort consistency alone is not novel |
| Differential network inference (2019), https://pmc.ncbi.nlm.nih.gov/articles/PMC6659630/ | Statistical differential network inference in GSE32863 | Same cohort already studied |
| Differential coexpression methods comparison (2019), https://doi.org/10.1186/s13059-019-1851-8 | Taxonomy and benchmarking of existing methods | Evaluate fair task-matched baselines |
| Farahbod and Pavlidis (2020), https://pubmed.ncbi.nlm.nih.gov/32580998/ | Cell composition effects on bulk coexpression | Separate tissue-level associations from composition-adjusted associations |
| MetaGSCA (2021), https://pubmed.ncbi.nlm.nih.gov/33945541/ | Multi-study differential coexpression of predefined gene sets | Relevant fixed-module inference comparator |
| DICOSAR (2023), https://doi.org/10.1002/sim.9747 | Robust two-sample equality of correlations testing | Do not assume validity for dependent paired correlations |
| Dependent nonoverlapping correlations, https://search.r-project.org/CRAN/refmans/cocor/html/cocor.dep.groups.nonoverlap.html | Tests for dependent nonoverlapping correlations | Candidate comparator for four-variable paired design |
| Mean-expression confounding, https://pubmed.ncbi.nlm.nih.gov/29982380/ | Differential coexpression related to expression level | Include mean/variance and measurement sensitivity checks |

## Candidate contribution (not established)
Patient-paired uncertainty-aware differential network construction, community stability, locked independent replication, and composition-aware interpretation. Compare with MetaDCN, DiffCoEx, and appropriate paired inference baselines. Separate discovery/tuning from confirmation. An ordinary within-pair label swap is not automatically a valid test of equal correlations when marginal distributions differ; validate inference under realistic unequal marginals and within-patient dependence before locking the primary test. Avoid claiming causal regulation, clinical utility, or algorithm superiority without evidence.

## Decision
Proceed to Step 82 source and scientific gap audit. No new cohort expression outcomes inspected here. Step 83 must freeze endpoints, inference, eligibility, development/holdout roles, and benchmarking rules. If the proposed framework does not improve over existing methods, report that result or revise the research focus; do not force novelty.
