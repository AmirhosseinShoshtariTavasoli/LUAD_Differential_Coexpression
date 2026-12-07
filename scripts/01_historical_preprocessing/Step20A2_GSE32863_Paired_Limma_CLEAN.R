# ======================================================================
# PHASE 2 — STEP 20A.2
# GSE32863 — paired limma differential-expression analysis
# Primary model: matched-patient fixed effects
# Sensitivity model: matched patient + batch-by-beadchip adjustment
# Uses existing Step19 outputs; no downloads or renormalization.
# ======================================================================

suppressPackageStartupMessages(library(limma))

ROOT <- getwd()
INPUT <- file.path(ROOT, "Step19")
OUT <- file.path(ROOT, "Step20")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat(strrep("=", 68), "\n")
cat("STEP 20A.2 — GSE32863 PAIRED LIMMA ANALYSIS\n")
cat(strrep("=", 68), "\n")

# 1. Load and validate source tables
cat("\n=== STEP 1: LOAD INPUT DATA ===\n")
expression_file <- file.path(INPUT, "Step19B5_GSE32863_Gene_Expression.csv.gz")
pairs_file <- file.path(INPUT, "Step19B_GSE32863_Validated_Pairs.csv")
metadata_file <- file.path(INPUT, "Step19B2_Full_GEO_Metadata.csv")

for (f in c(expression_file, pairs_file, metadata_file)) {
  if (!file.exists(f)) stop("Missing input file: ", f)
}

expression <- read.csv(gzfile(expression_file), row.names = 1,
                       check.names = FALSE)
E <- as.matrix(expression)
storage.mode(E) <- "double"
pairs <- read.csv(pairs_file, colClasses = "character", check.names = FALSE)
metadata <- read.csv(metadata_file, colClasses = "character",
                     check.names = FALSE)

stopifnot(
  identical(dim(E), c(24868L, 116L)),
  nrow(pairs) == 57L,
  !anyDuplicated(rownames(E)),
  !anyDuplicated(colnames(E)),
  !anyDuplicated(metadata$GSM),
  !anyDuplicated(pairs$Patient_ID),
  all(is.finite(E))
)
cat("Genes:", nrow(E), "\n")
cat("All samples:", ncol(E), "\n")
cat("Matched patients:", nrow(pairs), "\n")
cat("STEP 1: PASS\n")

# 2. Construct patient-aligned data, Normal then Tumor per patient
cat("\n=== STEP 2: MATCHED SAMPLE DESIGN ===\n")
sample_ids <- as.vector(rbind(pairs$Normal, pairs$Tumor))
stopifnot(length(sample_ids) == 114L,
          !anyDuplicated(sample_ids),
          all(sample_ids %in% colnames(E)),
          all(sample_ids %in% metadata$GSM))

meta <- metadata[match(sample_ids, metadata$GSM), , drop = FALSE]
stopifnot(identical(meta$GSM, sample_ids),
          identical(meta$Patient_ID, rep(pairs$Patient_ID, each = 2L)),
          identical(meta$Condition, rep(c("Normal", "Tumor"), 57L)))

meta$patient <- factor(meta$Patient_ID, levels = pairs$Patient_ID)
meta$condition <- factor(meta$Condition, levels = c("Normal", "Tumor"))
meta$batch <- trimws(meta$batch)
meta$beadchip <- trimws(meta$beadchip)
if (anyNA(meta$batch) || anyNA(meta$beadchip) ||
    any(meta$batch == "") || any(meta$beadchip == "")) {
  stop("Missing technical metadata")
}
E <- E[, sample_ids, drop = FALSE]
paired_differences <- E[, pairs$Tumor, drop = FALSE] -
  E[, pairs$Normal, drop = FALSE]
mean_paired_change <- rowMeans(paired_differences)
cat("Matched expression matrix:", paste(dim(E), collapse = " x "), "\n")
cat("STEP 2: PASS\n")

# 3. Primary paired limma model
cat("\n=== STEP 3: PRIMARY PAIRED LIMMA ===\n")
design_primary <- model.matrix(~ patient + condition, data = meta)
coef_name <- "conditionTumor"
stopifnot(coef_name %in% colnames(design_primary),
          qr(design_primary)$rank == ncol(design_primary))
fit_primary <- eBayes(lmFit(E, design_primary))
primary <- topTable(fit_primary, coef = coef_name, number = Inf,
                    adjust.method = "BH", sort.by = "none")
primary$Gene_Symbol <- rownames(primary)
primary <- primary[, c("Gene_Symbol",
                       setdiff(colnames(primary), "Gene_Symbol"))]
reference_indices <- match(primary$Gene_Symbol, rownames(E))
stopifnot(!anyNA(reference_indices))
max_error <- max(abs(primary$logFC -
                     mean_paired_change[reference_indices]))
stopifnot(nrow(primary) == 24868L,
          all(is.finite(primary$P.Value)),
          all(is.finite(primary$adj.P.Val)),
          max_error < 1e-7)
primary_sig <- sum(primary$adj.P.Val < 0.05)
primary_up <- sum(primary$adj.P.Val < 0.05 & primary$logFC >= 1)
primary_down <- sum(primary$adj.P.Val < 0.05 & primary$logFC <= -1)
cat("Design rank:", qr(design_primary)$rank, "\n")
cat("Residual degrees of freedom:",
    nrow(design_primary) - ncol(design_primary), "\n")
cat("Maximum logFC agreement error:", max_error, "\n")
cat("FDR < 0.05:", primary_sig, "\n")
cat("Strong upregulated:", primary_up, "\n")
cat("Strong downregulated:", primary_down, "\n")
cat("STEP 3: PASS\n")

# 4. Technical adjustment: unique recorded batch x beadchip categories.
# Patient is nested within batch, so do not add batch again.
cat("\n=== STEP 4: TECHNICAL DESIGN ===\n")
meta$chip_group <- interaction(meta$batch, meta$beadchip,
                               drop = TRUE, sep = "__")
nuisance <- model.matrix(~ patient + chip_group, data = meta)
qr_nuisance <- qr(nuisance, tol = 1e-9)
selected_columns <- sort(qr_nuisance$pivot[seq_len(qr_nuisance$rank)])
nuisance_independent <- nuisance[, selected_columns, drop = FALSE]
design_adjusted <- cbind(nuisance_independent,
                         conditionTumor = as.numeric(meta$condition == "Tumor"))
adjusted_rank <- qr(design_adjusted, tol = 1e-9)$rank
stopifnot(adjusted_rank == ncol(design_adjusted),
          adjusted_rank == ncol(nuisance_independent) + 1L,
          nrow(design_adjusted) > adjusted_rank)
adjusted_df <- nrow(design_adjusted) - adjusted_rank
cat("Recorded batch/chip categories:", nlevels(meta$chip_group), "\n")
cat("Adjusted design rank:", adjusted_rank, "\n")
cat("Residual degrees of freedom:", adjusted_df, "\n")
cat("Condition effect identifiable: YES\n")
cat("STEP 4: PASS\n")

# 5. Adjusted limma model
cat("\n=== STEP 5: ADJUSTED LIMMA ===\n")
fit_adjusted <- eBayes(lmFit(E, design_adjusted))
adjusted <- topTable(fit_adjusted, coef = coef_name, number = Inf,
                     adjust.method = "BH", sort.by = "none")
adjusted$Gene_Symbol <- rownames(adjusted)
adjusted <- adjusted[, c("Gene_Symbol",
                         setdiff(colnames(adjusted), "Gene_Symbol"))]
stopifnot(nrow(adjusted) == 24868L,
          all(is.finite(adjusted$P.Value)),
          all(is.finite(adjusted$adj.P.Val)))
adjusted_sig <- sum(adjusted$adj.P.Val < 0.05)
adjusted_up <- sum(adjusted$adj.P.Val < 0.05 & adjusted$logFC >= 1)
adjusted_down <- sum(adjusted$adj.P.Val < 0.05 & adjusted$logFC <= -1)
cat("FDR < 0.05:", adjusted_sig, "\n")
cat("Strong upregulated:", adjusted_up, "\n")
cat("Strong downregulated:", adjusted_down, "\n")
cat("STEP 5: PASS\n")

# 6. Compare effects
cat("\n=== STEP 6: MODEL COMPARISON ===\n")
idx <- match(primary$Gene_Symbol, adjusted$Gene_Symbol)
stopifnot(!anyNA(idx))
comparison <- data.frame(
  Gene_Symbol = primary$Gene_Symbol,
  Primary_logFC = primary$logFC,
  Primary_FDR = primary$adj.P.Val,
  Adjusted_logFC = adjusted$logFC[idx],
  Adjusted_FDR = adjusted$adj.P.Val[idx]
)
comparison$Same_direction <- sign(comparison$Primary_logFC) ==
  sign(comparison$Adjusted_logFC)
comparison$Significant_in_both <- comparison$Primary_FDR < 0.05 &
  comparison$Adjusted_FDR < 0.05
comparison$Strong_in_both <- comparison$Significant_in_both &
  abs(comparison$Primary_logFC) >= 1 &
  abs(comparison$Adjusted_logFC) >= 1 &
  comparison$Same_direction
fc_correlation <- cor(comparison$Primary_logFC,
                      comparison$Adjusted_logFC, method = "spearman")
cat("Spearman logFC correlation:", round(fc_correlation, 5), "\n")
cat("Significant in both:", sum(comparison$Significant_in_both), "\n")
cat("Strong in both, same direction:", sum(comparison$Strong_in_both), "\n")
cat("Opposite-direction estimates:", sum(!comparison$Same_direction), "\n")
cat("STEP 6: PASS\n")

# 7. Save results
cat("\n=== STEP 7: SAVE RESULTS ===\n")
write.csv(primary, file.path(OUT, "Step20A2_Primary_Paired_Limma.csv"),
          row.names = FALSE)
write.csv(adjusted, file.path(OUT, "Step20A2_Chip_Adjusted_Limma.csv"),
          row.names = FALSE)
write.csv(comparison, file.path(OUT, "Step20A2_Primary_vs_Adjusted.csv"),
          row.names = FALSE)
write.csv(meta, file.path(OUT, "Step20A2_Used_Sample_Metadata.csv"),
          row.names = FALSE)
report <- c(
  "GSE32863 — Step 20A.2",
  paste("R version:", getRversion()),
  paste("limma version:", packageVersion("limma")),
  paste("Genes analyzed:", nrow(E)),
  paste("Matched patients:", nrow(pairs)),
  paste("Primary design rank:", qr(design_primary)$rank),
  paste("Primary FDR-significant:", primary_sig),
  paste("Primary strong up:", primary_up),
  paste("Primary strong down:", primary_down),
  paste("Primary logFC maximum error:", max_error),
  paste("Adjusted design rank:", adjusted_rank),
  paste("Adjusted residual df:", adjusted_df),
  paste("Adjusted FDR-significant:", adjusted_sig),
  paste("Adjusted strong up:", adjusted_up),
  paste("Adjusted strong down:", adjusted_down),
  paste("Spearman model agreement:", fc_correlation),
  paste("Strong in both models:", sum(comparison$Strong_in_both)),
  "Independent cross-cohort validation: NOT YET PERFORMED",
  "Modern HGNC symbol harmonization: NOT YET PERFORMED",
  "Beadchip groups: recorded batch-by-label categories"
)
writeLines(report, file.path(OUT, "Step20A2_Analysis_Report.txt"))
writeLines(capture.output(sessionInfo()),
           file.path(OUT, "Step20A2_R_Session_Info.txt"))
cat("Output files saved: 6\n")

cat("\n", strrep("=", 68), "\n", sep = "")
cat("FINAL STEP 20A.2 REPORT\n")
cat(strrep("=", 68), "\n")
cat("Genes analyzed:", nrow(E), "\n")
cat("Matched patients:", nrow(pairs), "\n")
cat("\nPRIMARY PAIRED LIMMA\n")
cat("FDR-significant:", primary_sig, "\n")
cat("Strong up:", primary_up, "\n")
cat("Strong down:", primary_down, "\n")
cat("\nBEADCHIP-ADJUSTED LIMMA\n")
cat("FDR-significant:", adjusted_sig, "\n")
cat("Strong up:", adjusted_up, "\n")
cat("Strong down:", adjusted_down, "\n")
cat("\nMODEL AGREEMENT\n")
cat("Spearman logFC:", round(fc_correlation, 5), "\n")
cat("Strong in both with same direction:",
    sum(comparison$Strong_in_both), "\n")
cat("\nSTEP 20A.2 COMPLETED SUCCESSFULLY\n")
cat("NEXT: SCIENTIFIC REVIEW AND PHASE 1 COMPARISON\n")
