# GSE27830 - Final Publication MDS Plot
# Supplementary Figure
# 47 BRCA1-mutated vs 76 Non-mutated samples

library(Biobase)
library(limma)
library(ggplot2)
library(ggrepel)

# 1. Project paths
project_dir <- "."

output_dir <- file.path(project_dir, "figures/qc")
processed_dir <- file.path(project_dir, "data/processed")
logs_dir <- file.path(project_dir, "logs")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Load RMA-normalized data
rma_data <- readRDS(
  file.path(processed_dir, "GSE27830_RMA.rds")
)

expr_matrix <- exprs(rma_data)

# 3. Define groups
group <- ifelse(
  grepl("\\.BR\\.CEL$", colnames(expr_matrix),
        ignore.case = TRUE),
  "BRCA1",
  "Non"
)

stopifnot(
  nrow(expr_matrix) == 54675,
  ncol(expr_matrix) == 123,
  sum(group == "BRCA1") == 47,
  sum(group == "Non") == 76,
  all(is.finite(expr_matrix))
)

# 4. Calculate MDS coordinates
mds <- plotMDS(expr_matrix, plot = FALSE)

mds_coordinates <- data.frame(
  Sample = colnames(expr_matrix),
  Group = group,
  MDS1 = mds$x,
  MDS2 = mds$y
)

stopifnot(
  all(is.finite(mds_coordinates$MDS1)),
  all(is.finite(mds_coordinates$MDS2))
)

write.csv(
  mds_coordinates,
  file.path(
    processed_dir,
    "GSE27830_MDS_coordinates.csv"
  ),
  row.names = FALSE
)

# 5. Prepare publication labels
plot_data <- mds_coordinates

plot_data$GSM <- sub(
  ".*?(GSM[0-9]+).*",
  "\\1",
  plot_data$Sample,
  perl = TRUE
)

stopifnot(
  all(grepl("^GSM[0-9]+$", plot_data$GSM)),
  !anyDuplicated(plot_data$GSM)
)

plot_data$Group <- factor(
  plot_data$Group,
  levels = c("BRCA1", "Non"),
  labels = c(
    "Mutated (BR.CEL)",
    "Non-mutated (CEL)"
  )
)

# 6. Publication-quality MDS plot
set.seed(123)

p <- ggplot(
  plot_data,
  aes(x = MDS1, y = MDS2)
) +

  geom_point(
    aes(color = Group, shape = Group),
    size = 2.8
  ) +

  geom_text_repel(
    aes(label = GSM),
    size = 2.5,
    color = "black",
    box.padding = 0.15,
    point.padding = 0.1,
    segment.color = "black",
    segment.size = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    max.iter = 20000,
    max.time = 10,
    seed = 123,
    show.legend = FALSE
  ) +

  scale_color_manual(
    values = c(
      "Mutated (BR.CEL)" = "#FF0000",
      "Non-mutated (CEL)" = "#377EB8"
    )
  ) +

  scale_shape_manual(
    values = c(
      "Mutated (BR.CEL)" = 16,
      "Non-mutated (CEL)" = 17
    )
  ) +

  labs(
    title = "MDS after RMA normalization",
    x = "Leading logFC dim 1",
    y = "Leading logFC dim 2",
    color = NULL,
    shape = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    axis.line = element_blank(),
    axis.title = element_text(
      size = 12,
      color = "black"
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.background = element_blank(),
    legend.key = element_blank(),
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )

print(p)

# 7. Save publication PDF
ggsave(
  filename = file.path(
    output_dir,
    "MDS_Publication_Wide.pdf"
  ),
  plot = p,
  width = 15,
  height = 9,
  units = "in",
  bg = "white"
)

# 8. Save publication TIFF (600 dpi)
ggsave(
  filename = file.path(
    output_dir,
    "MDS_Publication_Wide.tiff"
  ),
  plot = p,
  width = 15,
  height = 9,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# 9. Save session information
capture.output(
  sessionInfo(),
  file = file.path(
    logs_dir,
    "MDS_sessionInfo.txt"
  )
)

cat("\nFinal MDS analysis completed successfully.\n")