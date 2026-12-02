# GSE27830 — Hallmark pre-ranked GSEA
# Contrast: BRCA1_mutated - Non_mutated
# Ranking: limma moderated t-statistic, one representative probe per Entrez ID
# Run with working directory set to the project root.
project_dir <- "."
input_rds <- file.path(project_dir, "results", "GSEA", "GSE27830_GSEA_geneList_t.rds")
output_dir <- file.path(project_dir, "results", "GSEA")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("clusterProfiler", "msigdbr", "dplyr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
if (!file.exists(input_rds)) stop("Ranked gene list not found: ", input_rds)

geneList <- readRDS(input_rds)
stopifnot(is.numeric(geneList), length(geneList) == 20823L,
          !anyNA(geneList), all(is.finite(geneList)),
          !anyNA(names(geneList)), all(nzchar(names(geneList))),
          !anyDuplicated(names(geneList)), !is.unsorted(-geneList))

hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
msigdb_version <- unique(hallmark$db_version)
stopifnot(length(msigdb_version) == 1L, msigdb_version == "2025.1.Hs",
          length(unique(hallmark$gs_name)) == 50L)

hallmark_t2g <- hallmark |>
  dplyr::select(gs_name, ncbi_gene) |>
  dplyr::filter(!is.na(ncbi_gene), nzchar(ncbi_gene)) |>
  dplyr::distinct()
hallmark_t2g$ncbi_gene <- as.character(hallmark_t2g$ncbi_gene)
overlap_n <- length(intersect(unique(hallmark_t2g$ncbi_gene), names(geneList)))
message("Hallmark / ranked gene overlap: ", overlap_n)
write.csv(hallmark_t2g, file.path(output_dir, "Hallmark_TERM2GENE.csv"), row.names = FALSE)

set.seed(123)
gsea_hallmark <- clusterProfiler::GSEA(
  geneList = geneList, TERM2GENE = hallmark_t2g,
  minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
  pAdjustMethod = "BH", eps = 0, seed = TRUE,
  verbose = FALSE, by = "fgsea"
)
hallmark_results <- as.data.frame(gsea_hallmark)
hallmark_sig <- hallmark_results[!is.na(hallmark_results$p.adjust) & hallmark_results$p.adjust < 0.05, , drop = FALSE]
message("Tested pathways: ", nrow(hallmark_results))
message("Significant pathways (BH FDR < 0.05): ", nrow(hallmark_sig))
# These checks reproduce the validated analysis; remove or update only if inputs or methods change.
stopifnot(nrow(hallmark_results) == 50L, nrow(hallmark_sig) == 24L)

write.csv(hallmark_results, file.path(output_dir, "Hallmark_GSEA_All_Results.csv"), row.names = FALSE)
write.csv(hallmark_sig, file.path(output_dir, "Hallmark_GSEA_Significant_FDR005.csv"), row.names = FALSE)
saveRDS(gsea_hallmark, file.path(output_dir, "Hallmark_GSEA_Object.rds"))
writeLines(paste("MSigDB version:", msigdb_version), file.path(output_dir, "Hallmark_MSigDB_Version.txt"))

plot_data <- hallmark_sig |>
  dplyr::mutate(
    Pathway = gsub("_", " ", sub("^HALLMARK_", "", ID)),
    logFDR = -log10(pmax(p.adjust, .Machine$double.xmin))
  ) |>
  dplyr::arrange(NES)
stopifnot(all(c("NES", "setSize", "logFDR") %in% names(plot_data)))
plot_data$Pathway <- factor(plot_data$Pathway, levels = plot_data$Pathway)

p_hallmark <- ggplot2::ggplot(plot_data, ggplot2::aes(x = NES, y = Pathway)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  ggplot2::geom_point(ggplot2::aes(size = setSize, color = logFDR)) +
  ggplot2::scale_color_gradient(low = "#4575B4", high = "#D73027",
                                name = expression(-log[10](FDR))) +
  ggplot2::scale_size_continuous(range = c(3, 8), name = "Gene set size") +
  ggplot2::labs(title = "Hallmark GSEA",
                subtitle = "BRCA1-mutated vs Non-mutated breast cancer",
                x = "Normalized Enrichment Score (NES)", y = NULL) +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 15),
                 plot.subtitle = ggplot2::element_text(size = 10),
                 axis.text.y = ggplot2::element_text(size = 9),
                 panel.grid.major.y = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 legend.position = "right")
print(p_hallmark)
ggplot2::ggsave(file.path(output_dir, "Hallmark_GSEA_Dotplot.pdf"),
                plot = p_hallmark, width = 11, height = 9, device = grDevices::cairo_pdf)
ggplot2::ggsave(file.path(output_dir, "Hallmark_GSEA_Dotplot.png"),
                plot = p_hallmark, width = 11, height = 9, dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Hallmark_GSEA_sessionInfo.txt"))
message("Hallmark GSEA outputs saved to: ", normalizePath(output_dir))
