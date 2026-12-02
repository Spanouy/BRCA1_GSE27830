
# ============================================================
# GSE27830 - Differential Expression Analysis
# Platform: Affymetrix Human Genome U133 Plus 2.0 (GPL570)
# Samples: 123 (47 BRCA1-mutated, 76 Non-mutated)
#
# Case: BRCA1_mutated
# Control: Non_mutated
# Contrast: Case - Control
#
# Method: limma + empirical Bayes
# Multiple testing correction: Benjamini-Hochberg (BH)
# Thresholds: adj.P.Val < 0.05 and |logFC| >= 1
#
# Probe annotation: hgu133plus2.db
# Only uniquely mapped probes retained for gene-level table
# Representative probe: minimum adjusted P-value per gene
# ============================================================


# ------------------------------------------------------------
# 1. Load libraries
# ------------------------------------------------------------

library(affy)
library(limma)
library(AnnotationDbi)
library(hgu133plus2.db)


# ------------------------------------------------------------
# 2. Load normalized expression data
# ------------------------------------------------------------

eset <- readRDS(
  "data/processed/GSE27830_RMA.rds"
)

expr_matrix <- exprs(eset)

manifest <- read.csv(
  "data/cel_sample_manifest.csv",
  stringsAsFactors = FALSE
)

stopifnot(
  ncol(expr_matrix) == 123,
  nrow(manifest) == 123,
  identical(colnames(expr_matrix), manifest$CEL_file),
  anyDuplicated(manifest$CEL_file) == 0,
  !anyNA(manifest$Group)
)


# ------------------------------------------------------------
# 3. Define experimental groups
# ------------------------------------------------------------

group <- factor(
  manifest$Group,
  levels = c("Non_mutated", "BRCA1_mutated")
)

stopifnot(
  !anyNA(group),
  sum(group == "Non_mutated") == 76,
  sum(group == "BRCA1_mutated") == 47
)

print(table(group))


# ------------------------------------------------------------
# 4. Design and contrast matrices
# ------------------------------------------------------------

design <- model.matrix(~ 0 + group)

colnames(design) <- levels(group)

contrast_matrix <- makeContrasts(
  BRCA1_vs_Non = BRCA1_mutated - Non_mutated,
  levels = design
)

stopifnot(qr(design)$rank == ncol(design))

print(head(design))
print(contrast_matrix)


# ------------------------------------------------------------
# 5. Differential expression analysis using limma
# ------------------------------------------------------------

fit <- lmFit(expr_matrix, design)

fit2 <- contrasts.fit(
  fit,
  contrast_matrix
)

fit2 <- eBayes(fit2)

deg_results <- topTable(
  fit2,
  coef = "BRCA1_vs_Non",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

stopifnot(nrow(deg_results) == nrow(expr_matrix))


# ------------------------------------------------------------
# 6. Classify probe-level differential expression
# ------------------------------------------------------------

deg_results$Regulation <- "Not_significant"

deg_results$Regulation[
  !is.na(deg_results$adj.P.Val) &
  deg_results$adj.P.Val < 0.05 &
  deg_results$logFC >= 1
] <- "Upregulated"

deg_results$Regulation[
  !is.na(deg_results$adj.P.Val) &
  deg_results$adj.P.Val < 0.05 &
  deg_results$logFC <= -1
] <- "Downregulated"

cat("\nProbe-level results:\n")
print(table(deg_results$Regulation))


# ------------------------------------------------------------
# 7. Probe annotation
# ------------------------------------------------------------

probe_ids <- rownames(deg_results)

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

deg_annotated <- deg_results

deg_annotated$GeneSymbol <- unname(
  gene_symbols[rownames(deg_results)]
)

deg_annotated$EntrezID <- unname(
  entrez_ids[rownames(deg_results)]
)


# ------------------------------------------------------------
# 8. Evaluate mapping multiplicity
# ------------------------------------------------------------

unique_mapping_counts <- vapply(
  symbol_mappings,
  function(x) {
    length(unique(x[!is.na(x) & nzchar(x)]))
  },
  integer(1)
)

cat("\nAnnotation mapping categories:\n")

print(
  table(
    factor(
      pmin(unique_mapping_counts, 2),
      levels = 0:2,
      labels = c(
        "No_mapping",
        "Unique_mapping",
        "Multiple_mappings"
      )
    )
  )
)


# ------------------------------------------------------------
# 9. Retain uniquely mapped probes
# ------------------------------------------------------------

unique_probe_ids <- names(
  unique_mapping_counts
)[unique_mapping_counts == 1]

deg_unique_mapping <- deg_annotated[
  unique_probe_ids,
  ,
  drop = FALSE
]

stopifnot(
  !anyNA(deg_unique_mapping$GeneSymbol)
)

cat("\nUniquely mapped probes:\n")
print(nrow(deg_unique_mapping))


# ------------------------------------------------------------
# 10. Select one representative probe per gene
# ------------------------------------------------------------

deg_unique_mapping$ProbeID <- rownames(
  deg_unique_mapping
)

deg_ordered <- deg_unique_mapping[
  order(
    deg_unique_mapping$GeneSymbol,
    deg_unique_mapping$adj.P.Val,
    -abs(deg_unique_mapping$logFC),
    deg_unique_mapping$ProbeID,
    na.last = TRUE
  ),
  ,
  drop = FALSE
]

deg_gene_level <- deg_ordered[
  !duplicated(deg_ordered$GeneSymbol),
  ,
  drop = FALSE
]

stopifnot(
  anyDuplicated(deg_gene_level$GeneSymbol) == 0,
  !anyNA(deg_gene_level$adj.P.Val)
)

cat("\nUnique genes:\n")
print(nrow(deg_gene_level))


# ------------------------------------------------------------
# 11. Classify gene-level results
# ------------------------------------------------------------

deg_gene_level$Regulation <- "Not_significant"

deg_gene_level$Regulation[
  deg_gene_level$adj.P.Val < 0.05 &
  deg_gene_level$logFC >= 1
] <- "Upregulated"

deg_gene_level$Regulation[
  deg_gene_level$adj.P.Val < 0.05 &
  deg_gene_level$logFC <= -1
] <- "Downregulated"

deg_final <- deg_gene_level[
  deg_gene_level$Regulation != "Not_significant",
  ,
  drop = FALSE
]

cat("\nGene-level results:\n")
print(table(deg_gene_level$Regulation))

cat("\nTotal significant genes:\n")
print(nrow(deg_final))


# ------------------------------------------------------------
# 12. Prepare output directory
# ------------------------------------------------------------
# Verify expected results
stopifnot(
  nrow(deg_results) == 54675L,
  nrow(deg_unique_mapping) == 43120L,
  nrow(deg_gene_level) == 20823L,
  nrow(deg_final) == 443L,
  sum(deg_final$Regulation == "Upregulated") == 205L,
  sum(deg_final$Regulation == "Downregulated") == 238L
)
output_dir <- "results/DEG"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 13. Export final significant genes
# ------------------------------------------------------------

deg_final_export <- as.data.frame(deg_final)

rownames(deg_final_export) <- NULL

write.csv(
  deg_final_export,
  file.path(output_dir, "DEG_Final_443.csv"),
  row.names = FALSE,
  na = ""
)


# ------------------------------------------------------------
# 14. Export all unique genes
# ------------------------------------------------------------

deg_all_export <- as.data.frame(deg_gene_level)

rownames(deg_all_export) <- NULL

write.csv(
  deg_all_export,
  file.path(output_dir, "DEG_All_Genes_20823.csv"),
  row.names = FALSE,
  na = ""
)


# ------------------------------------------------------------
# 15. Export complete annotated limma results
# ------------------------------------------------------------

limma_export <- as.data.frame(deg_annotated)

limma_export$ProbeID <- rownames(deg_annotated)

limma_export <- limma_export[
  ,
  c(
    "ProbeID",
    "GeneSymbol",
    "EntrezID",
    "logFC",
    "AveExpr",
    "t",
    "P.Value",
    "adj.P.Val",
    "B",
    "Regulation"
  )
]

rownames(limma_export) <- NULL

write.csv(
  limma_export,
  file.path(
    output_dir,
    "Limma_All_Probes_Annotated.csv"
  ),
  row.names = FALSE,
  na = ""
)


# ------------------------------------------------------------
# 16. Final verification
# ------------------------------------------------------------

cat("\nFinal output row counts:\n")

print(
  c(
    Final_DEGs = nrow(deg_final_export),
    All_Genes = nrow(deg_all_export),
    All_Probes = nrow(limma_export)
  )
)

cat("\nOutput files:\n")

print(
  list.files(
    output_dir,
    pattern = "\\.csv$",
    full.names = TRUE
  )
)
# Save software environment
dir.create(
  "logs",
  recursive = TRUE,
  showWarnings = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  "logs/sessionInfo_DEG.txt"
)
cat("\nDEG analysis completed.\n")
