

library(affy)
dir.create(
  "figures/qc",
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Load normalized expression data
eset_rma <- readRDS("data/processed/GSE27830_RMA.rds")
expression_matrix <- exprs(eset_rma)
sample_names <- sampleNames(eset_rma)

# 2. Define groups
group <- factor(
  ifelse(
    grepl("\\.BR\\.CEL$", sample_names, ignore.case = TRUE),
    "BRCA1-mutated",
    "Non-mutated"
  ),
  levels = c("Non-mutated", "BRCA1-mutated")
)

stopifnot(
  ncol(expression_matrix) == 123,
  sum(group == "Non-mutated") == 76,
  sum(group == "BRCA1-mutated") == 47
)

# 3. PCA
pca <- prcomp(t(expression_matrix), center = TRUE, scale. = FALSE)
pc <- pca$x[, 1:2]
variance <- 100 * summary(pca)$importance[2, 1:2]

# 4. Ellipse coordinates
make_ellipse <- function(x, y, level = 0.70, n = 200) {
  center <- c(mean(x), mean(y))
  eig <- eigen(cov(cbind(x, y)))
  angles <- seq(0, 2 * pi, length.out = n)
  circle <- rbind(cos(angles), sin(angles))

  transform <- eig$vectors %*%
    diag(sqrt(pmax(eig$values, 0)) * sqrt(qchisq(level, df = 2)))

  t(center + transform %*% circle)
}

# 5. Save PDF
pdf(
  "figures/qc/QC_PCA_RMA_groups.pdf",
  width = 9,
  height = 6.5,
  pointsize = 11,
  useDingbats = FALSE
)

# Reserve a dedicated right margin for the legend
par(
  mfrow = c(1, 1),
  mar = c(4.5, 4.5, 1, 10),
  xpd = FALSE
)

# Zoom out while preserving the data coordinates
xlim <- range(pc[, 1], finite = TRUE)
ylim <- range(pc[, 2], finite = TRUE)

xmid <- mean(xlim)
ymid <- mean(ylim)

xrange <- diff(xlim) * 1.35
yrange <- diff(ylim) * 1.35

xlim <- xmid + c(-xrange / 2, xrange / 2)
ylim <- ymid + c(-yrange / 2, yrange / 2)

# 6. Draw plotting region
plot(
  pc[, 1], pc[, 2],
  type = "n",
  xlim = xlim,
  ylim = ylim,
  xlab = sprintf("PC1 (%.1f%%)", variance[1]),
  ylab = sprintf("PC2 (%.1f%%)", variance[2]),
  main = "",
  bty = "l",
  las = 1
)

# 7. Draw tighter ellipses behind the points
for (g in levels(group)) {
  idx <- group == g
  ep <- make_ellipse(
    pc[idx, 1],
    pc[idx, 2],
    level = 0.70
  )
  lines(ep, col = "grey75", lwd = 1)
}

# 8. Draw points
points(
  pc[, 1], pc[, 2],
  col = c("#17658A", "#A52A2A")[as.numeric(group)],
  pch = 16,
  cex = 1.1
)

# 9. Legend in the reserved right margin
par(xpd = FALSE)

legend(
  "top",
  inset = c(0, -0.02),
  legend = levels(group),
  col = c("#17658A", "#A52A2A"),
  pch = 16,
  pt.cex = 1.1,
  bty = "n",
  cex = 0.85,
  xjust = 0,
  yjust = 0.5
)

dev.off()

cat("PCA plot saved successfully.\n")