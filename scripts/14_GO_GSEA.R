# 14_GO_GSEA.R
# GSE27830: BRCA1-mutated vs Non-mutated breast cancer
# GO BP / CC / MF preranked GSEA and selected three-panel dotplot
# MSigDB 2025.1.Hs; ranking: moderated t-statistic (mutated - non-mutated)
# Required packages: clusterProfiler, msigdbr, dplyr, ggplot2

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(msigdbr)
  library(dplyr)
  library(ggplot2)
})

project_dir <- "."
input_rds <- file.path(project_dir, "results/GSEA/GSE27830_GSEA_geneList_t.rds")
output_dir <- file.path(project_dir, "results/GSEA")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# To rerun without replacing published outputs, change output_dir to a new folder.
geneList <- readRDS(input_rds)
stopifnot(
  is.numeric(geneList),
  length(geneList) == 20823L,
  !is.null(names(geneList)),
  !anyNA(geneList),
  all(is.finite(geneList)),
  !anyNA(names(geneList)),
  all(nzchar(names(geneList))),
  !anyDuplicated(names(geneList)),
  !is.unsorted(-geneList)
)
cat("Ranked Entrez genes:", length(geneList), "\n")

collections <- msigdbr_collections()
stopifnot(all(c("GO:BP", "GO:CC", "GO:MF") %in% collections$gs_subcollection))
go <- msigdbr(species = "Homo sapiens", collection = "C5") %>%
  filter(gs_subcollection %in% c("GO:BP", "GO:CC", "GO:MF"))
msigdb_version <- unique(go$db_version)
stopifnot(
  length(msigdb_version) == 1L,
  msigdb_version == "2025.1.Hs"
)
}
writeLines(c(paste0("MSigDB: ", msigdb_version),
             "Collection: C5, GO:BP / GO:CC / GO:MF",
             "Rank: moderated t (BRCA1_mutated - Non_mutated)",
             "GSEA: fgsea; minGSSize=10; maxGSSize=500; BH; eps=0; seed=123"),
           file.path(output_dir, "GO_MSigDB_Version_and_Parameters.txt"))

make_t2g <- function(ontology) {
  go %>% filter(gs_subcollection == ontology) %>%
    transmute(gs_name, ncbi_gene = as.character(ncbi_gene)) %>%
    filter(!is.na(ncbi_gene), nzchar(ncbi_gene)) %>% distinct()
}

run_go <- function(ontology, prefix) {
  t2g <- make_t2g(ontology)
  write.csv(t2g, file.path(output_dir, paste0(prefix, "_TERM2GENE.csv")), row.names = FALSE)
  set.seed(123)
  obj <- clusterProfiler::GSEA(
    geneList = geneList, TERM2GENE = t2g,
    minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
    pAdjustMethod = "BH", eps = 0, seed = TRUE,
    verbose = FALSE, by = "fgsea"
  )
  results <- as.data.frame(obj)
  sig <- results[!is.na(results$p.adjust) & results$p.adjust < 0.05, , drop = FALSE]
  write.csv(results, file.path(output_dir, paste0(prefix, "_GSEA_All_Results.csv")), row.names = FALSE)
  write.csv(sig, file.path(output_dir, paste0(prefix, "_GSEA_Significant_FDR005.csv")), row.names = FALSE)
  saveRDS(obj, file.path(output_dir, paste0(prefix, "_GSEA_Object.rds")))
  writeLines(capture.output(sessionInfo()),
             file.path(output_dir, paste0(prefix, "_GSEA_sessionInfo.txt")))
  cat(prefix, ": tested ", nrow(results), ", significant ", nrow(sig), "\n", sep = "")
  results
}

bp <- run_go("GO:BP", "GO_BP")
cc <- run_go("GO:CC", "GO_CC")
mf <- run_go("GO:MF", "GO_MF")
# Verify expected significant GO term counts

stopifnot(
  sum(bp$p.adjust < 0.05, na.rm = TRUE) == 594L,
  sum(cc$p.adjust < 0.05, na.rm = TRUE) == 97L,
  sum(mf$p.adjust < 0.05, na.rm = TRUE) == 43L
)

# Preselected terms match the previously approved figure; no changes to design.
selected_bp <- c(
  "GOBP_CHROMOSOME_SEGREGATION", "GOBP_DNA_TEMPLATED_DNA_REPLICATION",
  "GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION", "GOBP_MITOTIC_NUCLEAR_DIVISION",
  "GOBP_REGULATION_OF_CELL_CYCLE_PHASE_TRANSITION",
  "GOBP_NEGATIVE_REGULATION_OF_CELL_CYCLE_PROCESS",
  "GOBP_CHROMOSOME_SEPARATION", "GOBP_LEUKOCYTE_CELL_CELL_ADHESION",
  "GOBP_MEIOTIC_CELL_CYCLE_PROCESS",
  "GOBP_POSITIVE_REGULATION_OF_CELL_CYCLE_PROCESS"
)
selected_cc <- c(
  "GOCC_CHROMOSOMAL_REGION", "GOCC_CHROMOSOME_CENTROMERIC_REGION",
  "GOCC_CILIARY_PLASM", "GOCC_SPINDLE", "GOCC_REPLICATION_FORK",
  "GOCC_CYTOSOLIC_RIBOSOME", "GOCC_OUTER_KINETOCHORE",
  "GOCC_SITE_OF_DOUBLE_STRAND_BREAK", "GOCC_MITOTIC_SPINDLE",
  "GOCC_MOTILE_CILIUM"
)
selected_mf <- c(
  "GOMF_DNA_HELICASE_ACTIVITY", "GOMF_CATALYTIC_ACTIVITY_ACTING_ON_DNA",
  "GOMF_SINGLE_STRANDED_DNA_HELICASE_ACTIVITY",
  "GOMF_ATP_DEPENDENT_ACTIVITY_ACTING_ON_DNA",
  "GOMF_STRUCTURAL_CONSTITUENT_OF_RIBOSOME",
  "GOMF_SINGLE_STRANDED_DNA_BINDING", "GOMF_HISTONE_BINDING",
  "GOMF_MICROTUBULE_BINDING", "GOMF_CHEMOKINE_ACTIVITY",
  "GOMF_IMMUNE_RECEPTOR_ACTIVITY"
)
extract_selected <- function(results, ids, ontology) {
  stopifnot(length(ids) == 10L, !anyDuplicated(ids))
  missing_ids <- setdiff(ids, results$ID)
  if (length(missing_ids)) stop("Missing GO terms: ", paste(missing_ids, collapse = ", "))
  out <- results %>% filter(ID %in% ids) %>% mutate(Ontology = ontology) %>%
    select(Ontology, ID, NES, p.adjust, setSize)
  stopifnot(nrow(out) == 10L, all(!is.na(out$p.adjust)), all(out$p.adjust < 0.05))
  out
}
go_plot_data <- bind_rows(
  extract_selected(bp, selected_bp, "BP"),
  extract_selected(cc, selected_cc, "CC"),
  extract_selected(mf, selected_mf, "MF")
)
write.csv(go_plot_data, file.path(output_dir, "GO_GSEA_Selected_Terms.csv"), row.names = FALSE)

go_plot <- go_plot_data %>%
  mutate(
    Pathway = gsub("_", " ", sub("^(GOBP_|GOCC_|GOMF_)", "", ID)),
    logFDR = -log10(pmax(p.adjust, .Machine$double.xmin)),
    Ontology = factor(Ontology, levels = c("BP", "CC", "MF"),
                      labels = c("A  |  Biological Process",
                                 "B  |  Cellular Component",
                                 "C  |  Molecular Function"))
  ) %>% arrange(Ontology, NES)
go_plot$PlotLabel <- paste(go_plot$Pathway, go_plot$Ontology, sep = "___")
go_plot$PlotLabel <- factor(go_plot$PlotLabel, levels = unique(go_plot$PlotLabel))

p_go <- ggplot(go_plot, aes(x = NES, y = PlotLabel)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(size = setSize, color = logFDR)) +
  facet_grid(Ontology ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  scale_color_gradient(low = "#4575B4", high = "#D73027",
                       name = expression(-log[10](FDR))) +
  scale_size_continuous(range = c(3, 8), name = "Gene set size") +
  labs(title = "Gene Ontology GSEA",
       subtitle = "BRCA1-mutated vs Non-mutated breast cancer | Selected significant GO terms",
       x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(size = 10),
        axis.text.y = element_text(size = 8.5),
        strip.text.y = element_text(face = "bold", size = 11),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right")
print(p_go)
ggsave(file.path(output_dir, "GO_GSEA_Three_Panel_Dotplot.pdf"),
       plot = p_go, width = 14, height = 15, device = cairo_pdf)
ggsave(file.path(output_dir, "GO_GSEA_Three_Panel_Dotplot.png"),
       plot = p_go, width = 14, height = 15, dpi = 300, bg = "white")
cat("GO GSEA complete. Files saved in:", output_dir, "\n")
