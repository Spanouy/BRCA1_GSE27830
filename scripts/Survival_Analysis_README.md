# Survival Analysis -- GSE27830

## Objective

Evaluate the association between the expression of the ten MCC-selected hub genes identified in the GSE27830 reanalysis and overall survival in patients with breast cancer.

## Hub genes

DLGAP5, KIF20A, KIF2C, NUF2, NCAPG, BUB1, CEP55, CENPE, CENPA, and CCNA2.

## Tools

-   Kaplan--Meier Plotter (https://kmplot.com/analysis/), breast cancer microarray module.
-   R 4.5.2, using the survival package (version 3.8-3). Software and package versions are recorded in `Survival_sessionInfo.txt`.

## Kaplan--Meier Plotter settings

-   Endpoint: Overall survival (OS).
-   Expression cutoff: Median.
-   Probe selection: JetSet best probe.
-   Analysis: Individual analysis of each of the ten hub genes.
-   Statistical test: Log-rank test.
-   Effect estimate: Hazard ratio (HR) with 95% confidence interval (CI).
-   Remove redundant samples: Enabled.
-   Show number at risk table: Enabled.
-   Invert HR values below 1: Disabled.
-   Generate all plots in high-resolution: Enabled.
-   Export plot data as text: Enabled.

## Local R analysis and quality control

The original sample-level text exports were imported into R using read.delim(). Each file contained five columns: sample identifier, expression group, expression value, survival time (months), and event status. Group 0 represents low expression and group 1 high expression; event 0 represents censoring and event 1 death.

All ten files passed the scripted checks for five columns, missing values, duplicate sample identifiers within each file, valid binary group and event coding, finite non-negative survival times, and presence of both expression groups. Original group assignments were retained.

Log-rank P-values were recalculated using survival::survdiff() and the chi-squared distribution with one degree of freedom. Univariate Cox proportional hazards models were fitted using survival::coxph(), with low expression as the reference group and Efron handling of tied event times. HRs and 95% CIs were calculated by exponentiating model coefficients and confidence limits. The proportional hazards assumption was not formally tested in this script.

## Multiple-testing correction

The Benjamini--Hochberg procedure was applied jointly to the ten recalculated log-rank P-values using p.adjust(method = "BH"). Statistical significance was defined as FDR \< 0.05. The original Kaplan--Meier plots were retained without modification; adjusted P-values are reported separately in the results tables.

## Results

Nine of ten hub genes remained statistically significant after BH correction. All ten HR estimates exceeded 1. NUF2 was the only non-significant gene and had fewer available samples (943 versus 1,879 for each of the other genes). The reason for this difference has not been verified.

| Gene | N | HR | 95% CI | Log-rank P | FDR |
|---|---:|---:|---|---:|---:|
| KIF2C | 1879 | 1.687 | 1.393–2.042 | 5.736e-08 | 5.736e-07 |
| NCAPG | 1879 | 1.620 | 1.339–1.958 | 5.059e-07 | 2.530e-06 |
| KIF20A | 1879 | 1.569 | 1.297–1.897 | 2.845e-06 | 7.113e-06 |
| CENPA | 1879 | 1.567 | 1.296–1.894 | 2.816e-06 | 7.113e-06 |
| DLGAP5 | 1879 | 1.507 | 1.247–1.820 | 1.875e-05 | 3.751e-05 |
| BUB1 | 1879 | 1.479 | 1.224–1.787 | 4.452e-05 | 7.420e-05 |
| CENPE | 1879 | 1.438 | 1.191–1.737 | 1.497e-04 | 2.139e-04 |
| CEP55 | 1879 | 1.392 | 1.153–1.680 | 5.527e-04 | 6.909e-04 |
| CCNA2 | 1879 | 1.333 | 1.104–1.609 | 2.750e-03 | 3.055e-03 |
| NUF2 | 943 | 1.253 | 0.958–1.640 | 9.915e-02 | 9.915e-02 |

## Outputs and reproducibility

Input and output directory (relative to the repository root): `results/Survival/`.

The ten original sample-level TXT exports from Kaplan--Meier Plotter are retained locally but are not included in the public repository because redistribution permission has not been confirmed. The aggregate statistical results and local analysis script are provided.

To reproduce the local calculations, obtain the sample-level text exports for each of the ten hub genes directly from Kaplan--Meier Plotter using the settings listed above, subject to the source's terms of use. Save each export under its gene symbol (e.g., `DLGAP5.txt`) in `results/Survival/`. Changes to the online database or unverified original settings may affect exact reproducibility.

Run the local analysis from the repository root after obtaining all ten input files:

```r
source("scripts/19_Survival_OS_FDR_Analysis.R")
```

The script uses the original exported expression groups and regenerates the results tables and session information. It does not repeat the online analysis or regenerate the original plots. Existing output tables are overwritten when the script is run.

-   Original Kaplan--Meier plots for all ten genes were retained locally; the final combined figure is intended for `figures/Survival/`.
-   Original sample-level TXT exports for all ten genes: required external inputs, not distributed in this repository.
-   `scripts/19_Survival_OS_FDR_Analysis.R`: local analysis script.
-   `Survival_OS_Results_FDR.csv`: complete results for ten genes, including group sizes, event counts, HR, CI, P-value, FDR and significance status.
-   `Survival_OS_Significant_FDR005.csv`: significant results for nine genes.
-   `Survival_sessionInfo.txt`: R session information generated by the local analysis script.

The local reproducibility test reproduced all previously reported sample counts, HRs, confidence limits, log-rank P-values and BH-adjusted FDR values at the precision stored in the CSV files. The original online analysis date, database version, specific JetSet probe identifiers, follow-up threshold, cohort filters, and array quality-control settings have not been verified from the original interface or outputs. Full agreement between all ten original plots and recalculated results remains to be checked.

## Interpretation and limitations

The median cutoff was selected rather than an outcome-optimized cutoff. Higher expression of nine hub genes was significantly associated with poorer overall survival in the analyzed breast cancer population. These univariate results do not establish independent prognostic value or BRCA1 mutation-specific prognostic associations. Cohort overlap with GSE27830 should be checked before describing this analysis as independent validation. NUF2 remains in the original MCC-selected hub gene panel regardless of its survival significance.
