# GSE27830 - KEGG Legacy pre-ranked GSEA
# Final reproducible analysis
# Run with working directory set to the project root.
# KEGG gene-set definitions and the saved GSEA object are generated locally.
# Do not commit or redistribute these two files without appropriate permission.
# The saved object is required by 16_KEGG_Enrichment_Plots.R.

project_dir <- "."
input_rds <- file.path(project_dir, "results", "GSEA", "GSE27830_GSEA_geneList_t.rds")
output_dir <- file.path(project_dir, "results", "GSEA")

if (!file.exists(input_rds)) {
  stop("Missing ranked gene list: ", input_rds)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("clusterProfiler", "msigdbr", "dplyr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))

geneList <- readRDS(input_rds)
stopifnot(is.numeric(geneList), length(geneList) == 20823L,
          !anyNA(geneList), all(is.finite(geneList)),
          !anyDuplicated(names(geneList)), !is.unsorted(-geneList))

kegg <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2",
                         subcollection = "CP:KEGG_LEGACY")
msigdb_version <- unique(kegg$db_version)
stopifnot(length(msigdb_version) == 1L, identical(msigdb_version, "2025.1.Hs"),
          length(unique(kegg$gs_name)) == 186L)
kegg_t2g <- dplyr::distinct(dplyr::filter(
  dplyr::select(kegg, gs_name, ncbi_gene), !is.na(ncbi_gene) & nzchar(ncbi_gene)))
kegg_t2g$ncbi_gene <- as.character(kegg_t2g$ncbi_gene)
cat("KEGG/ranked gene overlap:", length(intersect(unique(kegg_t2g$ncbi_gene), names(geneList))), "\n")
utils::write.csv(kegg_t2g, file.path(output_dir, "KEGG_Legacy_TERM2GENE.csv"), row.names = FALSE)

set.seed(123)
gsea_kegg <- clusterProfiler::GSEA(
  geneList = geneList, TERM2GENE = kegg_t2g,
  minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
  pAdjustMethod = "BH", eps = 0, seed = TRUE,
  verbose = FALSE, by = "fgsea")
kegg_results <- as.data.frame(gsea_kegg)
kegg_sig <- kegg_results[!is.na(kegg_results$p.adjust) & kegg_results$p.adjust < 0.05, , drop = FALSE]
cat("Tested KEGG pathways:", nrow(kegg_results), "\n")
cat("Significant KEGG pathways (BH FDR < 0.05):", nrow(kegg_sig), "\n")
stopifnot(nrow(kegg_results) == 186L, nrow(kegg_sig) == 34L)

utils::write.csv(kegg_results, file.path(output_dir, "KEGG_GSEA_All_Results.csv"), row.names = FALSE)
utils::write.csv(kegg_sig, file.path(output_dir, "KEGG_GSEA_Significant_FDR005.csv"), row.names = FALSE)
saveRDS(gsea_kegg, file.path(output_dir, "KEGG_GSEA_Object.rds"))
writeLines(paste("MSigDB version:", msigdb_version, "\nCollection: C2 CP:KEGG_LEGACY"),
           file.path(output_dir, "KEGG_MSigDB_Version.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "KEGG_GSEA_sessionInfo.txt"))

plot_data <- dplyr::arrange(dplyr::mutate(
  kegg_sig,
  Pathway = gsub("_", " ", sub("^KEGG_", "", ID)),
  logFDR = -log10(pmax(p.adjust, .Machine$double.xmin))), NES)
plot_data$Pathway <- factor(plot_data$Pathway, levels = plot_data$Pathway)

p_kegg <- ggplot2::ggplot(plot_data, ggplot2::aes(x = NES, y = Pathway)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  ggplot2::geom_point(ggplot2::aes(size = setSize, color = logFDR)) +
  ggplot2::scale_color_gradient(low = "#4575B4", high = "#D73027",
                                name = expression(-log[10](FDR))) +
  ggplot2::scale_size_continuous(range = c(3, 8), name = "Gene set size") +
  ggplot2::labs(title = "KEGG Legacy GSEA",
                subtitle = "BRCA1-mutated vs Non-mutated breast cancer",
                x = "Normalized Enrichment Score (NES)", y = NULL) +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 15),
                 plot.subtitle = ggplot2::element_text(size = 10),
                 axis.text.y = ggplot2::element_text(size = 8.5),
                 panel.grid.major.y = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 legend.position = "right")
print(p_kegg)
ggplot2::ggsave(file.path(output_dir, "KEGG_GSEA_Dotplot.pdf"),
                plot = p_kegg, width = 12, height = 11, device = grDevices::cairo_pdf)
ggplot2::ggsave(file.path(output_dir, "KEGG_GSEA_Dotplot.png"),
                plot = p_kegg, width = 12, height = 11, dpi = 300, bg = "white")
cat("Files saved to:", normalizePath(output_dir), "\n")
