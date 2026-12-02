
# GSE27830 - GEO Metadata and Batch Assessment
# Project: BRCA1 Reanalysis
# 47 BRCA1 vs 76 Non samples

library(Biobase)
library(GEOquery)

# 1. Project directories

dir.create("results/metadata", recursive = TRUE, showWarnings = FALSE)
dir.create("figures/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

# 2. Load RMA data
rma_data <- readRDS("data/processed/GSE27830_RMA.rds")
expr_matrix <- exprs(rma_data)
sample_ids <- colnames(expr_matrix)

stopifnot(
  ncol(expr_matrix) == 123L,
  !anyDuplicated(sample_ids),
  all(is.finite(expr_matrix))
)

# 3. Retrieve GEO metadata
gse <- getGEO("GSE27830", GSEMatrix = TRUE)

platform_idx <- which(
  vapply(gse, annotation, character(1)) == "GPL570"
)

stopifnot(length(platform_idx) == 1L)

geo_meta <- pData(gse[[platform_idx]])

# 4. Match samples to GEO
gsm_ids <- sub("\\..*$", "", sample_ids)

stopifnot(
  !anyDuplicated(gsm_ids),
  all(gsm_ids %in% geo_meta$geo_accession)
)

geo_status <- geo_meta[
  match(gsm_ids, geo_meta$geo_accession),
  "mutation status:ch1"
]

project_group <- ifelse(
  grepl("\\.BR\\.CEL$", sample_ids, ignore.case = TRUE),
  "BRCA1",
  "Non"
)

stopifnot(
  identical(as.character(geo_status), project_group),
  sum(project_group == "BRCA1") == 47,
  sum(project_group == "Non") == 76
)

# Save verified sample metadata
sample_metadata <- data.frame(
  Sample = sample_ids,
  GEO_accession = gsm_ids,
  Mutation_status = as.character(geo_status),
  Group = project_group
)

write.csv(
  sample_metadata,
  "results/metadata/Verified_sample_groups.csv",
  row.names = FALSE
)

# 5. Inspect technical metadata
technical_columns <- c(
  "extract_protocol_ch1",
  "label_protocol_ch1",
  "hyb_protocol",
  "scan_protocol",
  "data_processing",
  "submission_date",
  "last_update_date"
)

technical_summary <- data.frame(
  Variable = technical_columns,
  Unique_values = vapply(
    geo_meta[, technical_columns, drop = FALSE],
    function(x) length(unique(x)),
    integer(1)
  )
)

write.csv(
  technical_summary,
  "results/metadata/GEO_technical_metadata_summary.csv",
  row.names = FALSE
)

# 6. PCA
pca <- prcomp(t(expr_matrix), center = TRUE, scale. = FALSE)

variance_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_results <- data.frame(
  Sample = sample_ids,
  Group = project_group,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = pca$x[, 3],
  PC4 = pca$x[, 4],
  row.names = NULL
)

write.csv(
  pca_results,
  "results/metadata/PCA_coordinates_PC1_PC4.csv",
  row.names = FALSE
)

# 7. Association between PCs and mutation status
p_values <- vapply(1:10, function(i) {
  t.test(pca$x[, i] ~ project_group)$p.value
}, numeric(1))

pc_association <- data.frame(
  PC = paste0("PC", 1:10),
  Variance_percent = round(variance_explained[1:10], 4),
  P_value = p_values,
  Adjusted_P_value = p.adjust(p_values, method = "BH")
)

write.csv(
  pc_association,
  "results/metadata/PCA_group_association_BH.csv",
  row.names = FALSE
)

# 8. Save PC3 vs PC4 plot
pdf("figures/qc/PCA_PC3_PC4.pdf", width = 8, height = 6)

plot(
  pca$x[, 3], pca$x[, 4],
  col = ifelse(project_group == "BRCA1", "red", "blue"),
  pch = 19,
  xlab = sprintf("PC3 (%.2f%%)", variance_explained[3]),
  ylab = sprintf("PC4 (%.2f%%)", variance_explained[4]),
  main = "GSE27830: PC3 vs PC4"
)

legend(
  "topright",
  legend = c("BRCA1", "Non"),
  col = c("red", "blue"),
  pch = 19
)

dev.off()

# 9. Save report
report <- c(
  "GSE27830 - Metadata and Batch Assessment",
  "========================================",
  "",
  "Selected samples: 123",
  "BRCA1: 47",
  "Non: 76",
  "All selected sample groups verified against GEO.",
  "",
  "No explicit batch variable was identified in",
  "the inspected GEO sample metadata.",
  "Identical recorded protocols do not exclude",
  "unmeasured batch effects.",
  "",
  "PCA association with mutation status:",
  capture.output(print(pc_association, row.names = FALSE)),
  "",
  "No batch correction was performed."
)

writeLines(
  report,
  "results/metadata/Metadata_Batch_Assessment_Report.txt"
)

writeLines(
  capture.output(sessionInfo()),
  "logs/sessionInfo_Metadata_Batch.txt"
)

cat("\nMetadata assessment completed.\n")
cat("Verified samples:", length(sample_ids), "\n")
cat("BRCA1:", sum(project_group == "BRCA1"), "\n")
cat("Non:", sum(project_group == "Non"), "\n")
cat("Significant PCs after BH:",
    paste(pc_association$PC[
      pc_association$Adjusted_P_value < 0.05
    ], collapse = ", "), "\n")
cat("No batch correction performed.\n")
