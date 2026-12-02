
# ==========================================
# 04 - QC Intensity Distribution
# GSE27830 - 123 samples
# ==========================================


library(affy)
dir.create(
  "figures/qc",
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Check raw CEL files
cel_files <- list.files(
  "data/raw",
  pattern = "\\.CEL$",
  full.names = TRUE,
  ignore.case = TRUE
)

cat("Number of raw CEL files:", length(cel_files), "\n")

stopifnot(length(cel_files) == 123)

# 2. Read raw CEL data
raw_data <- ReadAffy(
  filenames = cel_files
)

stopifnot(length(sampleNames(raw_data)) == 123)

# 3. Extract raw intensities and convert to log2
raw_intensity <- log2(intensity(raw_data))

stopifnot(all(is.finite(raw_intensity)))

# 4. Load RMA-normalized data
eset_rma <- readRDS(
  "data/processed/GSE27830_RMA.rds"
)

rma_expression <- exprs(eset_rma)

stopifnot(ncol(rma_expression) == 123)

# 5. Save density plots
pdf(
  "figures/qc/QC_Intensity_Distribution_123samples.pdf",
  width = 12,
  height = 5.5,
  pointsize = 11,
  useDingbats = FALSE
)

par(
  mfrow = c(1, 2),
  mar = c(4.5, 4.5, 3, 1),
  las = 1
)

# Panel A: Raw intensity distribution
plot(
  density(raw_intensity[, 1], na.rm = TRUE),
  type = "n",
  xlab = "Log2 intensity",
  ylab = "Density",
  main = "Raw intensity distribution"
)

for (i in seq_len(ncol(raw_intensity))) {
  lines(
    density(raw_intensity[, i], na.rm = TRUE),
    col = rgb(0, 0, 0, 0.12)
  )
}

# Panel B: Density after RMA normalization
plot(
  density(rma_expression[, 1], na.rm = TRUE),
  type = "n",
  xlab = "Log2 expression",
  ylab = "Density",
  main = "Density plot after RMA normalization"
)

for (i in seq_len(ncol(rma_expression))) {
  lines(
    density(rma_expression[, i], na.rm = TRUE),
    col = rgb(0, 0, 0, 0.12)
  )
}

dev.off()

cat("Intensity distribution plots saved successfully.\n")