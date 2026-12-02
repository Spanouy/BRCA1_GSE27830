
# BRCA1 Reanalysis Project
# Dataset: GSE27830 | Platform: GPL570
# Step 2: Quality Control and Outlier Assessment
# Input: 123 CEL files and RMA-normalized ExpressionSet

library(affy)
library(affyPLM)
library(Biobase)

# 1. Project directories

dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", showWarnings = FALSE)

# 2. Load normalized expression data
rma_data <- readRDS("data/processed/GSE27830_RMA.rds")
expr_matrix <- exprs(rma_data)

stopifnot(
  identical(dim(expr_matrix), c(54675L, 123L)),
  all(is.finite(expr_matrix)),
  !anyDuplicated(colnames(expr_matrix))
)

sample_ids <- colnames(expr_matrix)

# Provisional grouping based on CEL filenames
group <- ifelse(
  grepl("\\.BR\\.CEL$", sample_ids, ignore.case = TRUE),
  "BRCA1_mutated",
  "Non_mutated"
)

stopifnot(
  sum(group == "BRCA1_mutated") == 47,
  sum(group == "Non_mutated") == 76
)

# 3. Principal Component Analysis
pca <- prcomp(t(expr_matrix), center = TRUE, scale. = FALSE)

pca_coordinates <- data.frame(
  Sample = rownames(pca$x),
  Group = group,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  row.names = NULL
)

pca_coordinates$Distance_PC1_PC2 <- sqrt(
  pca_coordinates$PC1^2 + pca_coordinates$PC2^2
)

write.csv(
  pca_coordinates,
  "results/qc/PCA_coordinates_123samples.csv",
  row.names = FALSE
)

# 4. Sample correlation analysis
sample_cor <- cor(expr_matrix, method = "pearson")
diag(sample_cor) <- NA_real_

mean_cor <- colMeans(sample_cor, na.rm = TRUE)

within_group_cor <- vapply(seq_along(group), function(i) {
  peers <- which(group == group[i] & seq_along(group) != i)
  mean(sample_cor[i, peers], na.rm = TRUE)
}, numeric(1))

# 5. Read raw CEL files for PLM quality metrics
cel_files <- sort(list.files(
  "data/raw",
  pattern = "\\.CEL$",
  full.names = TRUE,
  ignore.case = TRUE
))

stopifnot(length(cel_files) == 123)

raw_data <- ReadAffy(filenames = cel_files)

stopifnot(
  setequal(sampleNames(raw_data), sample_ids)
)

# 6. Fit Probe-Level Model
plm_fit <- fitPLM(raw_data)

# 7. Extract RLE and NUSE
rle_values <- RLE(plm_fit, type = "values")
nuse_values <- NUSE(plm_fit, type = "values")

stopifnot(
  setequal(colnames(rle_values), sample_ids),
  setequal(colnames(nuse_values), sample_ids)
)

# Align QC matrices to RMA sample order
rle_values <- rle_values[, sample_ids, drop = FALSE]
nuse_values <- nuse_values[, sample_ids, drop = FALSE]

# 8. Build sample-level QC summary
qc_summary <- data.frame(
  Sample = sample_ids,
  Group = group,
  RLE_median = apply(rle_values, 2, median, na.rm = TRUE),
  RLE_IQR = apply(rle_values, 2, IQR, na.rm = TRUE),
  NUSE_median = apply(nuse_values, 2, median, na.rm = TRUE),
  NUSE_IQR = apply(nuse_values, 2, IQR, na.rm = TRUE),
  Mean_correlation = mean_cor[sample_ids],
  Within_group_correlation = within_group_cor,
  row.names = NULL
)

# 9. Exploratory IQR-based QC flags
qc_metrics <- c(
  "RLE_median",
  "RLE_IQR",
  "NUSE_median",
  "NUSE_IQR"
)

qc_flags <- sapply(qc_metrics, function(metric) {
  x <- qc_summary[[metric]]

  if (metric == "RLE_median") {
    x <- abs(x)
  }

  upper <- as.numeric(quantile(x, 0.75) + 1.5 * IQR(x))
  x > upper
})

colnames(qc_flags) <- paste0(qc_metrics, "_flag")

qc_summary <- cbind(qc_summary, qc_flags)
qc_summary$Flag_count <- rowSums(qc_flags)
qc_summary$QC_flagged <- qc_summary$Flag_count >= 2

# 10. Save QC results
write.csv(
  qc_summary,
  "results/qc/QC_metrics_123samples.csv",
  row.names = FALSE
)

write.csv(
  qc_summary[qc_summary$QC_flagged, ],
  "results/qc/QC_flagged_samples.csv",
  row.names = FALSE
)

# 11. Fisher's exact test
qc_table <- table(
  Group = qc_summary$Group,
  QC_flagged = qc_summary$QC_flagged
)

fisher_result <- fisher.test(qc_table)

writeLines(
  capture.output(
    print(qc_table),
    print(fisher_result)
  ),
  "results/qc/QC_Fisher_test.txt"
)

# 12. Save software environment
writeLines(
  capture.output(sessionInfo()),
  "logs/sessionInfo_QC.txt"
)

# 13. Print summary
cat("\nQC assessment completed.\n")
cat("Total samples:", nrow(qc_summary), "\n")
cat("QC-flagged samples:", sum(qc_summary$QC_flagged), "\n")
cat("Fisher p-value:", fisher_result$p.value, "\n")
cat("No samples were excluded.\n")
