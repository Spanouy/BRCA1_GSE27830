# ROC Analysis – GSE27830

## Objective
Evaluate the ability of individual MCC-selected hub gene expression measurements to discriminate BRCA1-mutated from non-mutated breast cancer samples in GSE27830.

## Dataset and groups
- Dataset: GSE27830; platform: GPL570 (Affymetrix HG-U133 Plus 2.0).
- Expression data: RMA-normalized microarray data (log2 scale).
- Control/reference: Non_mutated (n = 76).
- Case: BRCA1_mutated (n = 47).
- Total: 123 samples.
- Differential expression contrast: BRCA1_mutated minus Non_mutated.

## Input files
Paths relative to the project root:
- `data/processed/GSE27830_RMA.rds`
- `data/cel_sample_manifest.csv`
- `results/DEG/DEG_All_Genes_20823.csv`

## Hub genes and representative probes
The ten hub genes were selected previously using the MCC algorithm in the PPI analysis. The representative probe for each gene was taken from the final gene-level DEG table, rather than selected to maximize AUC.

| MCC rank | Gene | ProbeID |
|---:|---|---|
| 1 | DLGAP5 | 203764_at |
| 2 | KIF20A | 218755_at |
| 3 | KIF2C | 209408_at |
| 4 | NUF2 | 223381_at |
| 5 | NCAPG | 218662_s_at |
| 6 | BUB1 | 209642_at |
| 7 | CEP55 | 218542_at |
| 8 | CENPE | 205046_at |
| 9 | CENPA | 204962_s_at |
| 10 | CCNA2 | 213226_at |

## Quality control
- RMA matrix: 54,675 probes × 123 samples.
- Sample manifest: 123 samples; sample identifiers and order checked against expression matrix columns.
- Gene-level DEG table: 20,823 genes.
- Representative gene and probe identifiers checked for uniqueness and availability.
- Extracted hub expression matrix: 10 genes × 123 samples.
- Missing values: 0; infinite values: 0.
- Expression range: 2.854281–10.005451.
- All ten hub genes were upregulated in BRCA1-mutated samples.

## Software versions
- R: 4.5.2
- pROC: 1.19.0.1
- Biobase: 2.70.0
- Operating system: Windows 10 x64

Versions are recorded in `ROC_sessionInfo.txt`.

## Statistical methods
ROC analysis was performed in R using the `pROC` package, with `Biobase` used to extract expression data. Each gene was evaluated individually. The response levels were explicitly set to `c("Non_mutated", "BRCA1_mutated")`. The ROC direction was fixed to `direction = "<"` for all genes based on their positive logFC values, rather than automatically selected to maximize AUC.

AUC and nominal 95% confidence intervals were calculated using the DeLong method. Optimal expression thresholds were selected using the Youden index (sensitivity + specificity − 1), with equal weighting of sensitivity and specificity. Sensitivity and specificity were reported at the selected thresholds. The code retains all equally optimal thresholds if ties occur. Higher expression indicates a positive classification at the selected threshold.

No separate ROC hypothesis tests or multiple-testing-adjusted ROC P-values were calculated. P-values are not displayed in the ROC figures. The confidence intervals are individual, not simultaneous, intervals.

## Results
Values rounded for presentation; full precision is retained in the CSV output.

| Gene | AUC | 95% CI | Cutoff | Sensitivity (%) | Specificity (%) |
|---|---:|---|---:|---:|---:|
| NCAPG | 0.807 | 0.724–0.889 | 6.734887 | 87.23 | 69.74 |
| KIF2C | 0.792 | 0.708–0.876 | 7.402280 | 89.36 | 67.11 |
| CENPE | 0.792 | 0.709–0.874 | 6.317852 | 76.60 | 75.00 |
| CCNA2 | 0.791 | 0.709–0.872 | 6.899273 | 82.98 | 69.74 |
| NUF2 | 0.778 | 0.690–0.866 | 6.518040 | 82.98 | 71.05 |
| DLGAP5 | 0.772 | 0.686–0.859 | 6.528483 | 89.36 | 63.16 |
| BUB1 | 0.772 | 0.687–0.858 | 5.822861 | 91.49 | 60.53 |
| KIF20A | 0.770 | 0.680–0.859 | 6.831892 | 87.23 | 61.84 |
| CENPA | 0.761 | 0.672–0.849 | 6.715470 | 85.11 | 71.05 |
| CEP55 | 0.732 | 0.639–0.825 | 7.038787 | 78.72 | 68.42 |

AUC ranged from 0.7320829 to 0.8065510. NCAPG had the highest observed AUC, BUB1 the highest sensitivity, and CENPE the highest specificity at their respective Youden thresholds. No formal pairwise AUC comparisons were performed. NUF2 was retained because hub selection was based on network analysis, not survival significance.

## Figures
All figures use false positive rate (1 − specificity) on the x-axis and sensitivity on the y-axis, a white background, and a dashed gray reference diagonal. PDF and LZW-compressed TIFF (600 dpi) are generated.

- Individual ROC curves: ten genes, blue curves (#2166AC), AUC and 95% CI; 5 × 5 inches.
- Combined ROC: ten colored curves in one plot, legend ordered by decreasing AUC; 7 × 7 inches.
- Multi-panel ROC: two rows and five columns, panels A–J in MCC rank order, blue curves, AUC and 95% CI; 18 × 8 inches.

## Output files
- `results/ROC/ROC_All_Hub_Genes.csv`
- `results/ROC/ROC_Hub_Gene_Probe_Info.csv`
- `results/ROC/ROC_Objects.rds`
- `results/ROC/ROC_sessionInfo.txt`
- `figures/ROC/Individual/ROC_<GeneSymbol>.pdf` and `.tiff` (20 files)
- `figures/ROC/ROC_Combined_10_Hub_Genes.pdf` and `.tiff`
- `figures/ROC/ROC_Multipanel_10_Hub_Genes.pdf` and `.tiff`

## Reproducibility
Script: `scripts/18_ROC_Analysis.R`.

Run in R from the project root (with `project_dir <- "."` in the script):

```r
source("scripts/18_ROC_Analysis.R")
```

The script checks input paths, sample alignment, group sizes, probe mapping and expression values, and verifies the existence and nonzero size of 28 expected output files. It writes session information, including R and package versions. Existing outputs with identical filenames will be overwritten.

The analysis was performed step by step and the numerical results were obtained successfully. The consolidated script has been prepared but has not yet been rerun end to end. Consequently, its complete execution, the session information file and the full set of 28 outputs have not yet been verified together. The archived numerical results and representative probe identifiers were checked against the tables in this README, and software versions were verified against the saved session information. This check does not establish end-to-end reproducibility of the consolidated script.

## Interpretation and limitations
The ROC estimates represent apparent, in-sample discrimination of mutation-status groups, not independently validated diagnostic performance. Hub selection, representative probe selection, ROC direction and threshold estimation were informed by the same dataset. Consequently, AUC, sensitivity and specificity may be optimistic, and the nominal DeLong intervals do not account for the preceding selection process. No external validation or nested resampling was performed. The thresholds are specific to the analyzed expression scale and cohort. These findings support exploratory candidate prioritization, not clinical diagnostic claims or BRCA1-specific prognostic claims.
