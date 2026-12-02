
# BRCA1 Reanalysis Project
# Record R environment and package versions

dir.create("logs", showWarnings = FALSE)

library(affy)
library(Biobase)

sessionInfo()

writeLines(
  capture.output(sessionInfo()),
  "logs/sessionInfo_current.txt"
)
