# ============================================================
# ROC Analysis of 10 MCC-selected Hub Genes
# Dataset: GSE27830
# Platform: GPL570
# Control: Non_mutated (n = 76)
# Case: BRCA1_mutated (n = 47)
# ============================================================

library(Biobase)
library(pROC)

# ============================================================
# 1. Project directories
# ============================================================

project_dir <- "."
roc_dir <- file.path(
  project_dir, "results", "ROC"
)

fig_dir <- file.path(
  project_dir, "figures", "ROC"
)

individual_dir <- file.path(
  fig_dir, "Individual"
)

for (d in c(roc_dir, fig_dir, individual_dir)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ============================================================
# 2. Input files
# ============================================================

rma_file <- file.path(
  project_dir,
  "data/processed/GSE27830_RMA.rds"
)

manifest_file <- file.path(
  project_dir,
  "data/cel_sample_manifest.csv"
)

deg_file <- file.path(
  project_dir,
  "results/DEG/DEG_All_Genes_20823.csv"
)

stopifnot(
  all(file.exists(c(
    rma_file,
    manifest_file,
    deg_file
  )))
)

rma <- readRDS(rma_file)

manifest <- read.csv(
  manifest_file,
  stringsAsFactors = FALSE
)

deg <- read.csv(
  deg_file,
  stringsAsFactors = FALSE
)

expr <- Biobase::exprs(rma)

# ============================================================
# 3. Final MCC hub genes
# ============================================================

hub_genes <- c(
  "DLGAP5", "KIF20A", "KIF2C", "NUF2",
  "NCAPG", "BUB1", "CEP55", "CENPE",
  "CENPA", "CCNA2"
)

# ============================================================
# 4. Input quality control
# ============================================================

stopifnot(
  identical(dim(expr), c(54675L, 123L)),
  nrow(manifest) == 123,
  nrow(deg) == 20823,
  !anyDuplicated(manifest$CEL_file),
  !anyDuplicated(deg$GeneSymbol),
  !anyNA(manifest$Group),
  identical(
    colnames(expr),
    as.character(manifest$CEL_file)
  ),
  all(manifest$Group %in%
      c("Non_mutated", "BRCA1_mutated")),
  sum(manifest$Group == "Non_mutated") == 76,
  sum(manifest$Group == "BRCA1_mutated") == 47
)

cat("Input data QC: PASSED\n")
print(table(manifest$Group))

# ============================================================
# 5. Representative probe selection
# ============================================================

hub_info <- deg[
  match(hub_genes, deg$GeneSymbol),
  c(
    "GeneSymbol",
    "ProbeID",
    "logFC",
    "adj.P.Val",
    "Regulation"
  )
]

stopifnot(
  nrow(hub_info) == 10,
  !anyNA(hub_info),
  identical(hub_info$GeneSymbol, hub_genes),
  !anyDuplicated(hub_info$ProbeID),
  all(hub_info$ProbeID %in% rownames(expr)),
  all(hub_info$logFC > 0)
)

print(hub_info, row.names = FALSE)

# ============================================================
# 6. Extract hub gene expression
# ============================================================

hub_expr <- expr[
  hub_info$ProbeID,
  ,
  drop = FALSE
]

rownames(hub_expr) <- hub_info$GeneSymbol

stopifnot(
  identical(dim(hub_expr), c(10L, 123L)),
  all(is.finite(hub_expr)),
  identical(
    colnames(hub_expr),
    as.character(manifest$CEL_file)
  )
)

cat("\nHub expression dimensions:\n")
print(dim(hub_expr))

cat("\nMissing values:", sum(is.na(hub_expr)))
cat("\nInfinite values:", sum(is.infinite(hub_expr)))

cat("\nExpression range:\n")
print(range(hub_expr))

cat("\nHub expression QC: PASSED\n")

# ============================================================
# 7. Define control and case groups
# ============================================================

group <- factor(
  manifest$Group,
  levels = c(
    "Non_mutated",
    "BRCA1_mutated"
  )
)

# ============================================================
# 8. ROC analysis
# ============================================================

roc_objects <- setNames(
  lapply(hub_genes, function(gene) {

    pROC::roc(
      response = group,
      predictor = as.numeric(hub_expr[gene, ]),
      levels = c(
        "Non_mutated",
        "BRCA1_mutated"
      ),
      direction = "<",
      quiet = TRUE
    )

  }),
  hub_genes
)

# ============================================================
# 9. AUC, DeLong CI and Youden cutoff
# ============================================================

roc_results <- do.call(
  rbind,
  lapply(hub_genes, function(gene) {

    roc_obj <- roc_objects[[gene]]

    auc_ci <- pROC::ci.auc(
      roc_obj,
      conf.level = 0.95,
      method = "delong"
    )

    best <- pROC::coords(
      roc_obj,
      x = "best",
      best.method = "youden",
      ret = c(
        "threshold",
        "sensitivity",
        "specificity"
      ),
      transpose = FALSE
    )

    data.frame(
      GeneSymbol = gene,
      ProbeID = hub_info$ProbeID[
        match(gene, hub_info$GeneSymbol)
      ],
      AUC = as.numeric(pROC::auc(roc_obj)),
      CI_Lower = as.numeric(auc_ci[1]),
      CI_Upper = as.numeric(auc_ci[3]),
      Cutoff = best$threshold,
      Sensitivity = best$sensitivity,
      Specificity = best$specificity
    )

  })
)

roc_results <- roc_results[
  order(-roc_results$AUC),
]

rownames(roc_results) <- NULL

stopifnot(
  length(unique(roc_results$GeneSymbol)) == 10,
  all(is.finite(roc_results$AUC)),
  all(roc_results$AUC >= 0 &
      roc_results$AUC <= 1)
)

print(roc_results, row.names = FALSE)

# ============================================================
# 10. Save numerical results
# ============================================================

write.csv(
  roc_results,
  file.path(
    roc_dir,
    "ROC_All_Hub_Genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  hub_info,
  file.path(
    roc_dir,
    "ROC_Hub_Gene_Probe_Info.csv"
  ),
  row.names = FALSE
)

saveRDS(
  roc_objects,
  file.path(
    roc_dir,
    "ROC_Objects.rds"
  )
)

# ============================================================
# 11. Individual ROC plot function
# ============================================================

draw_roc <- function(gene) {

  roc_obj <- roc_objects[[gene]]

  res <- roc_results[
    roc_results$GeneSymbol == gene,
  ][1, ]

  par(
    mar = c(5, 5, 3, 2),
    family = "sans",
    las = 1,
    bty = "l"
  )

  plot(
    1 - roc_obj$specificities,
    roc_obj$sensitivities,
    type = "l",
    col = "#2166AC",
    lwd = 2.5,
    xlim = c(0, 1),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i",
    xlab = "False Positive Rate (1 - Specificity)",
    ylab = "True Positive Rate (Sensitivity)",
    main = gene,
    cex.main = 1.5,
    cex.lab = 1.1,
    cex.axis = 1,
    asp = 1
  )

  abline(
    a = 0,
    b = 1,
    col = "grey60",
    lty = 2,
    lwd = 1.5
  )

  lines(
    1 - roc_obj$specificities,
    roc_obj$sensitivities,
    col = "#2166AC",
    lwd = 2.5
  )

  legend(
    "bottomright",
    legend = c(
      sprintf("AUC = %.3f", res$AUC),
      sprintf(
        "95%% CI: %.3f - %.3f",
        res$CI_Lower,
        res$CI_Upper
      )
    ),
    bty = "n",
    cex = 1.05,
    text.font = 2,
    inset = 0.04
  )
}

# ============================================================
# 12. Save individual ROC plots
# ============================================================

for (gene in hub_genes) {

  pdf(
    file.path(
      individual_dir,
      paste0("ROC_", gene, ".pdf")
    ),
    width = 5,
    height = 5
  )

  draw_roc(gene)
  dev.off()

  tiff(
    file.path(
      individual_dir,
      paste0("ROC_", gene, ".tiff")
    ),
    width = 5,
    height = 5,
    units = "in",
    res = 600,
    compression = "lzw",
    bg = "white"
  )

  draw_roc(gene)
  dev.off()

  cat("Individual ROC saved:", gene, "\n")
}

# ============================================================
# 13. Combined ROC plot
# ============================================================

plot_results <- roc_results[
  !duplicated(roc_results$GeneSymbol),
]

plot_genes <- plot_results$GeneSymbol

roc_colors <- setNames(
  c(
    "#2166AC",
    "#D73027",
    "#1B7837",
    "#762A83",
    "#E08214",
    "#008B8B",
    "#C51B7D",
    "#8C510A",
    "#636363",
    "#556B2F"
  ),
  plot_genes
)

draw_combined_roc <- function() {

  par(
    mar = c(5, 5, 3, 2),
    family = "sans",
    las = 1,
    bty = "l"
  )

  plot(
    NA_real_,
    NA_real_,
    type = "n",
    xlim = c(0, 1),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i",
    xlab = "False Positive Rate (1 - Specificity)",
    ylab = "True Positive Rate (Sensitivity)",
    main = "ROC Curves of Hub Genes",
    cex.main = 1.5,
    cex.lab = 1.1,
    cex.axis = 1,
    asp = 1
  )

  abline(
    a = 0,
    b = 1,
    col = "grey60",
    lty = 2,
    lwd = 1.5
  )

  for (gene in plot_genes) {

    roc_obj <- roc_objects[[gene]]

    lines(
      1 - roc_obj$specificities,
      roc_obj$sensitivities,
      col = roc_colors[gene],
      lwd = 2
    )
  }

  legend(
    "bottomright",
    legend = sprintf(
      "%s (AUC = %.3f)",
      plot_genes,
      plot_results$AUC
    ),
    col = roc_colors[plot_genes],
    lwd = 2,
    lty = 1,
    bty = "n",
    cex = 0.9,
    inset = 0.03,
    y.intersp = 1.1
  )
}

# Save combined PDF

pdf(
  file.path(
    fig_dir,
    "ROC_Combined_10_Hub_Genes.pdf"
  ),
  width = 7,
  height = 7
)

draw_combined_roc()
dev.off()

# Save combined TIFF

tiff(
  file.path(
    fig_dir,
    "ROC_Combined_10_Hub_Genes.tiff"
  ),
  width = 7,
  height = 7,
  units = "in",
  res = 600,
  compression = "lzw",
  bg = "white"
)

draw_combined_roc()
dev.off()

# ============================================================
# 14. Multi-panel ROC figure
# ============================================================

draw_multipanel_roc <- function() {

  par(
    mfrow = c(2, 5),
    mar = c(4.5, 4.5, 3.5, 1.2),
    oma = c(0.5, 0.5, 0.5, 0.5),
    family = "sans",
    las = 1,
    bty = "l",
    cex = 1
  )

  for (i in seq_along(hub_genes)) {

    gene <- hub_genes[i]

    roc_obj <- roc_objects[[gene]]

    res <- roc_results[
      roc_results$GeneSymbol == gene,
    ][1, ]

    plot(
      1 - roc_obj$specificities,
      roc_obj$sensitivities,
      type = "n",
      xlim = c(0, 1),
      ylim = c(0, 1),
      xaxs = "i",
      yaxs = "i",
      xlab = "1 - Specificity",
      ylab = "Sensitivity",
      main = gene,
      cex.main = 1.3,
      cex.lab = 1.05,
      cex.axis = 0.95,
      asp = 1
    )

    abline(
      a = 0,
      b = 1,
      col = "grey60",
      lty = 2,
      lwd = 1.3
    )

    lines(
      1 - roc_obj$specificities,
      roc_obj$sensitivities,
      col = "#2166AC",
      lwd = 2.2
    )

    mtext(
      LETTERS[i],
      side = 3,
      line = 1.4,
      adj = 0,
      font = 2,
      cex = 1.4
    )

    legend(
      "bottomright",
      legend = c(
        sprintf("AUC = %.3f", res$AUC),
        sprintf(
          "95%% CI: %.3f - %.3f",
          res$CI_Lower,
          res$CI_Upper
        )
      ),
      bty = "n",
      cex = 0.85,
      text.font = 2,
      inset = 0.03
    )
  }
}

# Save multi-panel PDF

pdf(
  file.path(
    fig_dir,
    "ROC_Multipanel_10_Hub_Genes.pdf"
  ),
  width = 18,
  height = 8
)

draw_multipanel_roc()
dev.off()

# Save multi-panel TIFF

tiff(
  file.path(
    fig_dir,
    "ROC_Multipanel_10_Hub_Genes.tiff"
  ),
  width = 18,
  height = 8,
  units = "in",
  res = 600,
  compression = "lzw",
  bg = "white"
)

draw_multipanel_roc()
dev.off()

# ============================================================
# 15. Save session information
# ============================================================

capture.output(
  sessionInfo(),
  file = file.path(
    roc_dir,
    "ROC_sessionInfo.txt"
  )
)

# ============================================================
# 16. Verify output files
# ============================================================

expected_files <- c(

  file.path(
    roc_dir,
    c(
      "ROC_All_Hub_Genes.csv",
      "ROC_Hub_Gene_Probe_Info.csv",
      "ROC_Objects.rds",
      "ROC_sessionInfo.txt"
    )
  ),

  file.path(
    individual_dir,
    paste0("ROC_", hub_genes, ".pdf")
  ),

  file.path(
    individual_dir,
    paste0("ROC_", hub_genes, ".tiff")
  ),

  file.path(
    fig_dir,
    c(
      "ROC_Combined_10_Hub_Genes.pdf",
      "ROC_Combined_10_Hub_Genes.tiff",
      "ROC_Multipanel_10_Hub_Genes.pdf",
      "ROC_Multipanel_10_Hub_Genes.tiff"
    )
  )
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

cat("\n====================================\n")
cat("ROC ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("====================================\n")

cat("\nTotal hub genes:",
    length(hub_genes))

cat("\nControl samples:",
    sum(group == "Non_mutated"))

cat("\nCase samples:",
    sum(group == "BRCA1_mutated"))

cat("\nAUC range:",
    range(roc_results$AUC))

cat("\nVerified output files:",
    length(expected_files))

cat("\nAll expected output files: VERIFIED\n")

print(roc_results, row.names = FALSE)

# ============================================================
# END OF SCRIPT
# ============================================================