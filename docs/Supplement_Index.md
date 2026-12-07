# Supplementary materials — working submission package

Tables S1 and S2 preserve the numbering already cited in Results. Each lettered component is an exact archived CSV, not a new analysis. Empty values and unavailable categories retain their original semantics. No raw expression matrices or clinical patient tables are included. Review source redistribution terms and any potentially identifying fields before public release.

## Table S1. Global simulation calibration

- S1a: `Tables/S1a_Fit.csv` (8 data rows).
- S1b: `Tables/S1b_Independent_Null.csv` (14 data rows).
- S1c: `Tables/S1c_Power.csv` (6 data rows).

## Table S2. Secondary edge calibration

- S2a: `Tables/S2a_Step85B3_Null_Recalibration.csv` (288 data rows).
- S2b: `Tables/S2b_Step85B3_Power.csv` (45 data rows).
- S2c: `Tables/S2c_Step85B3_Family_Error.csv` (9 data rows).

## Table S3. Frozen RNA family and feature mapping

- S3a: `Tables/S3a_Frozen_Edge_Family.csv` (200 data rows).
- S3b: `Tables/S3b_Frozen_Supported_Features.csv` (250 data rows).
- S3c: `Tables/S3c_Excluded_Unsupported_Features.csv` (10 data rows).
- S3d: `Tables/S3d_Excluded_Frozen_Edges.csv` (2 data rows).

## Table S4. Primary RNA effects and uncertainty

- S4a: `Tables/S4a_Step88_All_Edge_Uncertainty.csv` (200 data rows).
- S4b: `Tables/S4b_Step88_Confirmed_Edges.csv` (20 data rows).

## Table S5. Historical and primary RNA concordance

- S5a: `Tables/S5a_Step89_All_Edges.csv` (200 data rows).
- S5b: `Tables/S5b_Step89_Cohort_Summary.csv` (5 data rows).
- S5c: `Tables/S5c_Step89_Pairwise_Concordance.csv` (10 data rows).

## Table S6. Module preservation and connectivity

- S6a: `Tables/S6a_Step90C2_All_Tests.csv` (68 data rows).
- S6b: `Tables/S6b_Step90E_Integrated_Module_Results.csv` (34 data rows).
- S6c: `Tables/S6c_Step90E_Group_Summary.csv` (4 data rows).
- S6d: `Tables/S6d_Frozen_Module_Memberships.csv` (3304 data rows).
- S6e: `Tables/S6e_Frozen_Module_Coverage.csv` (34 data rows).

## Table S7. Sensitivity and robustness

- S7a: `Tables/S7a_Step91E_Integrated_Edge_Robustness.csv` (198 data rows).
- S7b: `Tables/S7b_Step91E_Sensitivity_Summary.csv` (13 data rows).
- S7c: `Tables/S7c_Step91C_Leave_One_Pair.csv` (77 data rows).

## Table S8. Penalty and density ablation

- S8a: `Tables/S8a_Step94A_Grid_Summary.csv` (294 data rows).
- S8b: `Tables/S8b_Step94A_Replicate_Metrics.csv` (8820 data rows).

## Table S9. Fresh simulation benchmark

- S9a: `Tables/S9a_Step94C_Scenario_Summary.csv` (140 data rows).
- S9b: `Tables/S9b_Step94C_Replicate_Metrics.csv` (14000 data rows).
- S9c: `Tables/S9c_Step94C_Paired_Contrasts.csv` (6 data rows).

## Table S10. Frozen holdout networks and evaluation

- S10a: `Tables/S10a_Step94B_Frozen_Edges.csv` (59940 data rows).
- S10b: `Tables/S10b_Step94B_Frozen_Communities.csv` (12000 data rows).
- S10c: `Tables/S10c_Step94D4_Edge_Results.csv` (59940 data rows).
- S10d: `Tables/S10d_Step94D4_Module_Results.csv` (1678 data rows).
- S10e: `Tables/S10e_Step94D4_Network_Summary.csv` (12 data rows).
- S10f: `Tables/S10f_Step94D4_Module_Summary.csv` (12 data rows).
- S10g: `Tables/S10g_Step94D4_Method_Contrasts.csv` (8 data rows).

## Table S11. Protein mapping, eligibility and directional results

- S11a: `Tables/S11a_Step95B2_Frozen_Mapping.csv` (153 data rows).
- S11b: `Tables/S11b_Step95B2_Edge_QC.csv` (200 data rows).
- S11c: `Tables/S11c_Step95C_Protein_Edge_Results.csv` (200 data rows).
- S11d: `Tables/S11d_Step95C_Protein_Summary.csv` (3 data rows).

## Table S12. Reference cellular expression and context

- S12a: `Tables/S12a_Step96A_Lung_Clusters.csv` (27 data rows).
- S12b: `Tables/S12b_Step96B_Gene_Cluster_Profiles.csv` (4131 data rows).
- S12c: `Tables/S12c_Step96B_Gene_Cell_Type_Profiles.csv` (1683 data rows).
- S12d: `Tables/S12d_Step96B_Gene_Summary.csv` (153 data rows).
- S12e: `Tables/S12e_Step96C_Edge_Context.csv` (200 data rows).
- S12f: `Tables/S12f_Step96C_Cluster_And_Cell_Type_Counts.csv` (152 data rows).
- S12g: `Tables/S12g_Step96C_Context_Summary.csv` (4 data rows).

## Table S13. Integrated biological evidence

- S13a: `Tables/S13a_Step97_Integrated_Edge_Evidence.csv` (200 data rows).
- S13b: `Tables/S13b_Step97_RNA_Confirmed_Evidence.csv` (20 data rows).
- S13c: `Tables/S13c_Step97_Evidence_Summary.csv` (5 data rows).
- S13d: `Tables/S13d_Step97_Separate_Evidence_Families.csv` (4 data rows).

## Supplementary figures

**Figure S1.** Global calibration in the reduced 198-edge family. Points show empirical rejection fractions; whiskers show archived Monte Carlo bounds. Dashed line denotes the nominal 0.05 error target in the null panel.

**Figure S2.** Validation mean signed module differential correlations for all 34 focus modules with descriptive paired-bootstrap percentile intervals. These are not multiplicity-adjusted tests.

**Figure S3.** Scenario-specific mean F1 across directions for the proposed method and two primary comparator rankings. Only the six non-null fresh simulation scenarios are displayed; all ten methods and the null scenario are retained in Table S9.

## Protocols and provenance

The Protocols folder includes the original statistical protocol, amendments, calibration configurations, holdout freeze and biological evidence definitions. Source_manifest.csv records the exact source member and verified digest. Figures are derived from the exported tables; use the build script with --source-dir pointing to a directory containing the original review archives and Step83 protocol to regenerate them (Python, pandas, NumPy and Matplotlib required). No end-to-end raw-data rerun was undertaken.
