# BRCA1 Reanalysis Project
# Dataset: GSE27830
# Step 2: Quality control - RMA boxplot

# Load required package
library(Biobase)

# Load normalized ExpressionSet
eset_rma <- readRDS(
  "data/processed/GSE27830_RMA.rds"
)

# Create output directory
dir.create(
  "figures/qc",
  recursive = TRUE,
  showWarnings = FALSE
)

# Create QC figure
pdf(
  "figures/qc/QC_Boxplot_RMA.pdf",
  width = 12,
  height = 6
)

boxplot(
  exprs(eset_rma),
  outline = FALSE,
  las = 2,
  cex.axis = 0.5,
  main = "RMA-normalized expression distribution",
  ylab = "Log2 expression intensity",
  xlab = "Samples"
)

dev.off()