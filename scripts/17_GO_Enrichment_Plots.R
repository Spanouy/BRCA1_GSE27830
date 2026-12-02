
library(clusterProfiler)
library(enrichplot)
library(ggplot2)

# Project paths
project_dir <- "."
output_dir <- file.path(project_dir, "results", "GSEA")

# Load saved GO GSEA objects
gsea_go <- list(
  BP = readRDS(file.path(output_dir, "GO_BP_GSEA_Object.rds")),
  CC = readRDS(file.path(output_dir, "GO_CC_GSEA_Object.rds")),
  MF = readRDS(file.path(output_dir, "GO_MF_GSEA_Object.rds"))
)

# Eight selected GO terms
selected_go <- data.frame(
  Ontology = c(
    "BP", "BP", "BP", "BP",
    "CC", "CC",
    "MF", "MF"
  ),
  ID = c(
    "GOBP_DNA_TEMPLATED_DNA_REPLICATION",
    "GOBP_CHROMOSOME_SEGREGATION",
    "GOBP_LYMPHOCYTE_MEDIATED_IMMUNITY",
    "GOBP_REGULATION_OF_CELL_CYCLE_PHASE_TRANSITION",
    "GOCC_CONDENSED_CHROMOSOME",
    "GOCC_CYTOSOLIC_RIBOSOME",
    "GOMF_DNA_HELICASE_ACTIVITY",
    "GOMF_CHEMOKINE_ACTIVITY"
  ),
  stringsAsFactors = FALSE
)

# Verify selected GO terms
for (ont in names(gsea_go)) {

  available_ids <- as.data.frame(gsea_go[[ont]])$ID

  required_ids <- selected_go$ID[
    selected_go$Ontology == ont
  ]

  missing_ids <- setdiff(required_ids, available_ids)

  if (length(missing_ids) > 0) {
    stop(
      "Missing ", ont, " terms: ",
      paste(missing_ids, collapse = ", ")
    )
  }
}

# Output directory
plot_dir <- file.path(
  output_dir,
  "GO_Enrichment_Plots"
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Generate plots
for (i in seq_len(nrow(selected_go))) {

  ont <- selected_go$Ontology[i]
  pathway <- selected_go$ID[i]

  # Remove GO ontology prefix for plot title
  pathway_title <- sub(
    paste0("^GO", ont, "_"),
    "",
    pathway
  )

  pathway_title <- gsub("_", " ", pathway_title)

  # Create plot
  p <- enrichplot::gseaplot2(
    gsea_go[[ont]],
    geneSetID = pathway,
    title = pathway_title,
    color = "forestgreen",
    base_size = 12,
    rel_heights = c(1.5, 0.5, 1)
  )

  # Filename includes ontology
  filename <- paste0(pathway, "_GSEA")

  # Save PDF
  grDevices::cairo_pdf(
    file.path(plot_dir, paste0(filename, ".pdf")),
    width = 9,
    height = 7
  )

  print(p)
  dev.off()

  # Save PNG
  png(
    file.path(plot_dir, paste0(filename, ".png")),
    width = 2700,
    height = 2100,
    res = 300
  )

  print(p)
  dev.off()

  cat("Saved:", filename, "\n")
}

# Verify outputs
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
