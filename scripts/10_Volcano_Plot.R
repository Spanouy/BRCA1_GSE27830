
# ============================================================
# GSE27830 - Final Volcano Plot
# Case: BRCA1_mutated (47 samples)
# Control: Non_mutated (76 samples)
# Comparison: BRCA1_mutated - Non_mutated
# ============================================================

library(ggplot2)

# ------------------------------------------------------------
# 1. Load gene-level results
# ------------------------------------------------------------

volcano_data <- read.csv(
  "results/DEG/DEG_All_Genes_20823.csv",
  stringsAsFactors = FALSE
)

stopifnot(nrow(volcano_data) == 20823)

# ------------------------------------------------------------
# 2. Define thresholds
# ------------------------------------------------------------

p_cutoff <- 0.05
logfc_cutoff <- 1

# ------------------------------------------------------------
# 3. Classify genes
# ------------------------------------------------------------

volcano_data$Regulation <- "Not significant"

volcano_data$Regulation[
  !is.na(volcano_data$adj.P.Val) &
  volcano_data$adj.P.Val < p_cutoff &
  volcano_data$logFC >= logfc_cutoff
] <- "Upregulated"

volcano_data$Regulation[
  !is.na(volcano_data$adj.P.Val) &
  volcano_data$adj.P.Val < p_cutoff &
  volcano_data$logFC <= -logfc_cutoff
] <- "Downregulated"

volcano_data$Regulation <- factor(
  volcano_data$Regulation,
  levels = c(
    "Downregulated",
    "Not significant",
    "Upregulated"
  )
)

# ------------------------------------------------------------
# 4. Verify DEG counts
# ------------------------------------------------------------

print(table(volcano_data$Regulation))

stopifnot(
  sum(volcano_data$Regulation == "Downregulated") == 238,
  sum(volcano_data$Regulation == "Upregulated") == 205,
  sum(volcano_data$Regulation == "Not significant") == 20380
)

# ------------------------------------------------------------
# 5. Calculate -log10 adjusted P-value
# ------------------------------------------------------------

volcano_data$negLog10AdjP <- -log10(
  pmax(
    volcano_data$adj.P.Val,
    .Machine$double.xmin
  )
)

# ------------------------------------------------------------
# 6. Define legend labels
# ------------------------------------------------------------

legend_labels <- c(
  "Downregulated" = "Downregulated (n = 238)",
  "Not significant" = "Not significant (n = 20,380)",
  "Upregulated" = "Upregulated (n = 205)"
)

# ------------------------------------------------------------
# 7. Create volcano plot
# ------------------------------------------------------------

volcano_plot_final <- ggplot(
  volcano_data,
  aes(
    x = logFC,
    y = negLog10AdjP
  )
) +

  # Plot all genes
  geom_point(
    aes(color = Regulation),
    size = 1.3,
    alpha = 0.75
  ) +

  # Vertical threshold lines
  geom_vline(
    xintercept = c(-logfc_cutoff, logfc_cutoff),
    linetype = "dashed",
    color = "black",
    linewidth = 0.45
  ) +

  # Horizontal threshold line
  geom_hline(
    yintercept = -log10(p_cutoff),
    linetype = "dashed",
    color = "black",
    linewidth = 0.45
  ) +

  # Colors and legend
  scale_color_manual(
    name = NULL,
    values = c(
      "Downregulated" = "#3366FF",
      "Not significant" = "grey78",
      "Upregulated" = "#FF3333"
    ),
    breaks = names(legend_labels),
    labels = legend_labels,
    drop = FALSE
  ) +

  # Axis labels
  labs(
    title = "Volcano Plot",
    x = "log2 Fold Change",
    y = "-log10 Adjusted P-value"
  ) +

  # Theme
  theme_bw(base_size = 13) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),

    axis.title = element_text(
      face = "bold",
      size = 13
    ),

    axis.text = element_text(
      size = 11,
      color = "black"
    ),

    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.3
    ),

    panel.grid.minor = element_blank(),

    panel.border = element_blank(),

    axis.line = element_line(
      color = "grey50"
    ),

    # Legend on the RIGHT
    legend.position = "right",
    legend.direction = "vertical",

    legend.text = element_text(
      size = 10
    ),

    legend.key = element_rect(
      fill = "white",
      color = NA
    ),

    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  ) +

  # Show all three colored dots in legend
  guides(
    color = guide_legend(
      ncol = 1,
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

# ------------------------------------------------------------
# 8. Display plot
# ------------------------------------------------------------

print(volcano_plot_final)

# ------------------------------------------------------------
# 9. Save publication-quality figures
# ------------------------------------------------------------

dir.create(
  "figures/DEG",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save PDF (vector)
ggsave(
  filename = "figures/DEG/Volcano_GSE27830_Final.pdf",
  plot = volcano_plot_final,
  width = 8.5,
  height = 6,
  units = "in",
  bg = "white"
)

# Save PNG (300 dpi)
ggsave(
  filename = "figures/DEG/Volcano_GSE27830_Final.png",
  plot = volcano_plot_final,
  width = 8.5,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\nFinal Volcano Plot successfully saved.\n")
