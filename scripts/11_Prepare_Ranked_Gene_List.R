# GSE27830: prepare pre-ranked GSEA input
# Input: 20,823 representative-probe genes from final limma contrast
# Contrast: BRCA1_mutated - Non_mutated
# Run from the project root (or set project_dir below).

project_dir <- "."
input_file <- file.path(
  project_dir, "results", "DEG",
  "DEG_All_Genes_20823.csv"
)
output_dir <- file.path(project_dir, "results", "GSEA")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

x <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE,
              colClasses = c(EntrezID = "character"))
required <- c("ProbeID", "GeneSymbol", "EntrezID", "logFC", "t", "P.Value", "adj.P.Val")
stopifnot(all(required %in% names(x)), nrow(x) == 20823L)
stopifnot(!anyNA(x[, required]), all(nzchar(trimws(x$EntrezID))),
          !anyDuplicated(x$EntrezID), !anyDuplicated(x$GeneSymbol),
          all(is.finite(x$t)), all(is.finite(x$logFC)),
          all(sign(x$t) == sign(x$logFC)))
stopifnot(sum(abs(x$logFC) >= 1 & x$adj.P.Val < 0.05) == 443L)

# Stable tie-breaker by Entrez ID; keep all genes, including non-significant genes.
ranked_table <- x[order(-x$t, x$EntrezID),
                  c("EntrezID", "GeneSymbol", "ProbeID", "t", "logFC", "P.Value", "adj.P.Val")]
rownames(ranked_table) <- NULL
geneList <- setNames(ranked_table$t, ranked_table$EntrezID)
stopifnot(length(geneList) == 20823L, !anyDuplicated(names(geneList)),
          !is.unsorted(-geneList))

write.csv(ranked_table, file.path(output_dir, "GSE27830_GSEA_Ranked_Genes_t.csv"), row.names = FALSE)
saveRDS(geneList, file.path(output_dir, "GSE27830_GSEA_geneList_t.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "GSEA_Ranking_sessionInfo.txt"))
cat("Ranked genes:", length(geneList), "\n")
cat("Top 5:\n"); print(head(geneList, 5))
cat("Bottom 5:\n"); print(tail(geneList, 5))
