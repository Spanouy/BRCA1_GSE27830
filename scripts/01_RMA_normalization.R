
# BRCA1 Reanalysis Project
# Dataset: GSE27830
# Platform: Affymetrix HG-U133 Plus 2.0 (GPL570)
# Step 1: RMA normalization

# Load packages
library(affy)
library(Biobase)

# Define directories
raw_dir <- "data/raw"
processed_dir <- "data/processed"
logs_dir <- "logs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

# Identify CEL files in a reproducible order
cel_files <- sort(list.files(
  raw_dir,
  pattern = "\\.CEL$",
  full.names = TRUE,
  ignore.case = TRUE
))

# Verify input files
stopifnot(length(cel_files) == 123)
stopifnot(!anyDuplicated(basename(cel_files)))

# Read raw CEL files
raw_data <- ReadAffy(filenames = cel_files)

# Perform RMA normalization
eset_rma <- rma(raw_data)

# Extract expression matrix
expr_matrix <- exprs(eset_rma)

# Quality checks
stopifnot(
  identical(dim(expr_matrix), c(54675L, 123L)),
  !anyNA(expr_matrix),
  all(is.finite(expr_matrix)),
  !anyDuplicated(colnames(expr_matrix)),
  !anyDuplicated(rownames(expr_matrix))
)

# Save normalized ExpressionSet
saveRDS(
  eset_rma,
  file.path(processed_dir, "GSE27830_RMA.rds")
)

# Save normalized expression matrix
write.csv(
  expr_matrix,
  file.path(processed_dir, "GSE27830_RMA_expression_complete.csv"),
  row.names = TRUE
)

# Save sample IDs in processing order
write.csv(
  data.frame(sample_id = colnames(expr_matrix)),
  file.path(processed_dir, "RMA_sample_order.csv"),
  row.names = FALSE
)

# Record software environment
writeLines(
  capture.output(sessionInfo()),
  file.path(logs_dir, "sessionInfo_RMA.txt")
)

# Print summary
cat("RMA normalization completed.\n")
cat("Probes:", nrow(expr_matrix), "\n")
cat("Samples:", ncol(expr_matrix), "\n")
cat("Expression range:", range(expr_matrix), "\n")
