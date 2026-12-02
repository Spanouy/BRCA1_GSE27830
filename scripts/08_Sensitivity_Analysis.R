# ============================================================
# GSE27830 - Final Sensitivity Analysis
# 123 samples vs 114 samples (excluding 9 QC-flagged samples)
# Consistent with the final differential expression pipeline
# ============================================================

library(Biobase)
library(limma)
library(AnnotationDbi)
library(hgu133plus2.db)

# 1. Project paths

out <- "results/sensitivity"

dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)


# 2. Load RMA-normalized expression data

rma_data <- readRDS(
  "data/processed/GSE27830_RMA.rds"
)

expr_matrix <- exprs(rma_data)

stopifnot(
  identical(dim(expr_matrix), c(54675L, 123L)),
  all(is.finite(expr_matrix)),
  !anyDuplicated(colnames(expr_matrix))
)


# 3. Load sample manifest

manifest <- read.csv(
  "data/cel_sample_manifest.csv",
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(manifest) == 123L,
  identical(colnames(expr_matrix), manifest$CEL_file),
  !anyDuplicated(manifest$CEL_file),
  !anyNA(manifest$Group)
)

group_full <- factor(
  manifest$Group,
  levels = c("Non_mutated", "BRCA1_mutated")
)

stopifnot(
  !anyNA(group_full),
  sum(group_full == "BRCA1_mutated") == 47L,
  sum(group_full == "Non_mutated") == 76L
)


# 4. Load QC results

qc <- read.csv(
  "results/qc/QC_metrics_123samples.csv",
  stringsAsFactors = FALSE
)

idx <- match(colnames(expr_matrix), qc$Sample)

stopifnot(
  nrow(qc) == 123L,
  !anyNA(idx),
  !anyDuplicated(qc$Sample),
  !anyNA(qc$QC_flagged[idx]),
  sum(qc$QC_flagged[idx]) == 9L,
  all(as.character(group_full) == qc$Group[idx])
)


# 5. Exclude QC-flagged samples

keep_samples <- !qc$QC_flagged[idx]

expr_sensitivity <- expr_matrix[
  , keep_samples, drop = FALSE
]

group_sensitivity <- droplevels(
  group_full[keep_samples]
)

stopifnot(
  ncol(expr_sensitivity) == 114L,
  sum(group_sensitivity == "BRCA1_mutated") == 42L,
  sum(group_sensitivity == "Non_mutated") == 72L
)

cat("\nFull dataset:\n")
print(table(group_full))

cat("\nSensitivity dataset:\n")
print(table(group_sensitivity))


# 6. Differential expression analysis function

run_deg <- function(expression, groups) {

  # Design and contrast matrices

  design <- model.matrix(~ 0 + groups)
  colnames(design) <- levels(groups)

  contrast_matrix <- makeContrasts(
    BRCA1_vs_Non = BRCA1_mutated - Non_mutated,
    levels = design
  )

  stopifnot(qr(design)$rank == ncol(design))


  # limma analysis

  fit <- lmFit(expression, design)

  fit2 <- contrasts.fit(
    fit,
    contrast_matrix
  )

  fit2 <- eBayes(fit2)

  deg <- topTable(
    fit2,
    coef = "BRCA1_vs_Non",
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )

  stopifnot(nrow(deg) == nrow(expression))


  # Probe-to-gene annotation

  probe_ids <- rownames(deg)

  symbol_mappings <- mapIds(
    hgu133plus2.db,
    keys = probe_ids,
    column = "SYMBOL",
    keytype = "PROBEID",
    multiVals = "list"
  )

  gene_symbols <- mapIds(
    hgu133plus2.db,
    keys = probe_ids,
    column = "SYMBOL",
    keytype = "PROBEID",
    multiVals = "first"
  )

  entrez_ids <- mapIds(
    hgu133plus2.db,
    keys = probe_ids,
    column = "ENTREZID",
    keytype = "PROBEID",
    multiVals = "first"
  )

  deg$GeneSymbol <- unname(
    gene_symbols[rownames(deg)]
  )

  deg$EntrezID <- unname(
    entrez_ids[rownames(deg)]
  )


  # Evaluate mapping multiplicity

  unique_mapping_counts <- vapply(
    symbol_mappings,
    function(x) {
      length(unique(x[!is.na(x) & nzchar(x)]))
    },
    integer(1)
  )


  # Retain uniquely mapped probes

  unique_probe_ids <- names(
    unique_mapping_counts
  )[unique_mapping_counts == 1]

  deg_unique <- deg[
    unique_probe_ids,
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(deg_unique) == 43120L,
    !anyNA(deg_unique$GeneSymbol)
  )


  # Select one representative probe per gene

  deg_unique$ProbeID <- rownames(deg_unique)

  deg_ordered <- deg_unique[
    order(
      deg_unique$GeneSymbol,
      deg_unique$adj.P.Val,
      -abs(deg_unique$logFC),
      deg_unique$ProbeID,
      na.last = TRUE
    ),
    ,
    drop = FALSE
  ]

  deg_gene <- deg_ordered[
    !duplicated(deg_ordered$GeneSymbol),
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(deg_gene) == 20823L,
    !anyDuplicated(deg_gene$GeneSymbol),
    !anyNA(deg_gene$adj.P.Val)
  )


  # Classify gene-level differential expression

  deg_gene$Regulation <- "Not_significant"

  deg_gene$Regulation[
    deg_gene$adj.P.Val < 0.05 &
    deg_gene$logFC >= 1
  ] <- "Upregulated"

  deg_gene$Regulation[
    deg_gene$adj.P.Val < 0.05 &
    deg_gene$logFC <= -1
  ] <- "Downregulated"

  deg_final <- deg_gene[
    deg_gene$Regulation != "Not_significant",
    ,
    drop = FALSE
  ]

  list(
    all_genes = deg_gene,
    significant = deg_final
  )
}


# 7. Run full and sensitivity analyses

full <- run_deg(
  expr_matrix,
  group_full
)

sensitivity <- run_deg(
  expr_sensitivity,
  group_sensitivity
)


# 8. Verify full analysis against final manuscript

stopifnot(
  nrow(full$significant) == 443L,
  sum(full$significant$Regulation == "Upregulated") == 205L,
  sum(full$significant$Regulation == "Downregulated") == 238L
)

# Verify gene identities and representative probes

reference <- read.csv(
  "results/DEG/DEG_All_Genes_20823.csv",
  stringsAsFactors = FALSE
)

ref_idx <- match(
  full$all_genes$GeneSymbol,
  reference$GeneSymbol
)

stopifnot(
  nrow(reference) == 20823L,
  !anyDuplicated(reference$GeneSymbol),
  !anyNA(ref_idx),
  identical(
    full$all_genes$ProbeID,
    reference$ProbeID[ref_idx]
  ),
  isTRUE(all.equal(
    full$all_genes$logFC,
    reference$logFC[ref_idx],
    tolerance = 1e-8
  )),
  isTRUE(all.equal(
    full$all_genes$adj.P.Val,
    reference$adj.P.Val[ref_idx],
    tolerance = 1e-8
  ))
)

cat("\nFull analysis verified successfully.\n")


# 9. Compare significant DEGs

genes_full <- full$significant$GeneSymbol
genes_sens <- sensitivity$significant$GeneSymbol

common <- intersect(
  genes_full,
  genes_sens
)

retention <- 100 * length(common) / length(genes_full)


# 10. Compare logFC across all common genes

common_all <- intersect(
  full$all_genes$GeneSymbol,
  sensitivity$all_genes$GeneSymbol
)

fc_full <- full$all_genes$logFC[
  match(common_all, full$all_genes$GeneSymbol)
]

fc_sens <- sensitivity$all_genes$logFC[
  match(common_all, sensitivity$all_genes$GeneSymbol)
]

correlation <- cor(
  fc_full,
  fc_sens,
  method = "pearson"
)


# 11. Summary

summary_sensitivity <- data.frame(
  Metric = c(
    "Samples",
    "BRCA1_mutated",
    "Non_mutated",
    "Significant_DEGs",
    "Upregulated",
    "Downregulated",
    "Shared_DEGs",
    "DEG_Retention_Percent",
    "Pearson_logFC_Correlation"
  ),

  Full_123 = c(
    ncol(expr_matrix),
    sum(group_full == "BRCA1_mutated"),
    sum(group_full == "Non_mutated"),
    length(genes_full),
    sum(full$significant$Regulation == "Upregulated"),
    sum(full$significant$Regulation == "Downregulated"),
    length(common),
    NA,
    NA
  ),

  Sensitivity_114 = c(
    ncol(expr_sensitivity),
    sum(group_sensitivity == "BRCA1_mutated"),
    sum(group_sensitivity == "Non_mutated"),
    length(genes_sens),
    sum(sensitivity$significant$Regulation == "Upregulated"),
    sum(sensitivity$significant$Regulation == "Downregulated"),
    length(common),
    retention,
    correlation
  )
)


# 12. Save results

write.csv(
  full$all_genes,
  file.path(out, "DEG_123_All_Genes.csv"),
  row.names = FALSE
)

write.csv(
  sensitivity$all_genes,
  file.path(out, "DEG_114_All_Genes.csv"),
  row.names = FALSE
)

write.csv(
  full$significant,
  file.path(out, "DEG_123_Significant.csv"),
  row.names = FALSE
)

write.csv(
  sensitivity$significant,
  file.path(out, "DEG_114_Significant.csv"),
  row.names = FALSE
)

write.csv(
  summary_sensitivity,
  file.path(out, "Sensitivity_Summary.csv"),
  row.names = FALSE
)


# 13. Save software environment

writeLines(
  capture.output(sessionInfo()),
  "logs/sessionInfo_Sensitivity.txt"
)


# 14. Display final results

cat("\nSensitivity analysis results:\n")

print(summary_sensitivity, row.names = FALSE)

cat("\nSensitivity analysis completed successfully.\n")