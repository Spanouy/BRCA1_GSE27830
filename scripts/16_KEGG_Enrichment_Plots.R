
library(clusterProfiler)
library(enrichplot)
library(ggplot2)

# Project paths
project_dir <- "."
output_dir <- file.path(project_dir, "results", "GSEA")

# Load original KEGG GSEA object
gsea_kegg <- readRDS(
  file.path(output_dir, "KEGG_GSEA_Object.rds")
)

# Selected KEGG pathways
selected_kegg <- c(
  "KEGG_CELL_CYCLE",
  "KEGG_DNA_REPLICATION",
  "KEGG_RIBOSOME",
  "KEGG_GRAFT_VERSUS_HOST_DISEASE",
  "KEGG_PRIMARY_IMMUNODEFICIENCY",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
  "KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY",
  "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY"
)

# Verify pathway IDs
available_ids <- as.data.frame(gsea_kegg)$ID
missing_ids <- setdiff(selected_kegg, available_ids)

if (length(missing_ids) > 0) {
  stop(
    "Missing pathways: ",
    paste(missing_ids, collapse = ", ")
  )
}

# Create output folder
plot_dir <- file.path(
  output_dir,
  "KEGG_Enrichment_Plots"
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Generate enrichment plots
for (pathway in selected_kegg) {

  pathway_title <- gsub(
    "_", " ",
    sub("^KEGG_", "", pathway)
  )

  filename <- sub("^KEGG_", "", pathway)

  p <- enrichplot::gseaplot2(
    gsea_kegg,
    geneSetID = pathway,
    title = pathway_title,
    color = "forestgreen",
    base_size = 12,
    rel_heights = c(1.5, 0.5, 1)
  )

  # Save PDF
  grDevices::cairo_pdf(
    file.path(
      plot_dir,
      paste0(filename, "_GSEA.pdf")
    ),
    width = 9,
    height = 7
  )

  print(p)
  dev.off()

  # Save PNG
  png(
    file.path(
      plot_dir,
      paste0(filename, "_GSEA.png")
    ),
    width = 2700,
    height = 2100,
    res = 300
  )

  print(p)
  dev.off()

  cat("Saved:", filename, "\n")
}

# Verify output files
cat(
  "\nPDF files:",
  length(list.files(plot_dir, pattern = "\\.pdf$")),
  "\n"
)

cat(
  "PNG files:",
  length(list.files(plot_dir, pattern = "\\.png$")),
  "\n"
)
