# BRCA1_GSE27830
[![DOI](https://zenodo.org/badge/github/1404784536.svg)](https://doi.org/10.5281/zenodo.24763734)

## Overview

This repository contains analysis scripts, processed data, statistical results, and figures supporting a transcriptomic analysis of BRCA1-mutated versus non-mutated breast cancer using the publicly available GEO dataset GSE27830.

The analytical workflow includes data preprocessing, quality control, differential gene expression analysis, gene set enrichment analysis, protein–protein interaction network analysis, hub gene identification, survival analysis, receiver operating characteristic (ROC) analysis, and sensitivity analysis.

## Dataset

- GEO accession: GSE27830
- Organism: Homo sapiens
- Platform: GPL570 — Affymetrix Human Genome U133 Plus 2.0 Array
- Total samples: 123
- BRCA1-mutated samples: 47
- Non-mutated samples: 76
- Normalization method: Robust Multi-array Average (RMA)
- Normalized expression matrix: 54,675 probe sets × 123 samples

The non-mutated group was used as the reference group. Positive log2 fold changes indicate higher expression in BRCA1-mutated samples.

## Repository Structure

| Directory | Contents |
|---|---|
| `data/` | Sample manifest and processed expression data |
| `scripts/` | R analysis scripts and analysis-specific documentation |
| `results/` | Statistical and bioinformatics analysis results |
| `figures/` | Selected figures generated during the analyses |
| `logs/` | Available R session information and computational environment records |

### Analysis Results

The `results/` directory contains the following analysis components:

- `qc/`: Quality control and sample flagging results.
- `metadata/`: GEO metadata verification and batch assessment.
- `DEG/`: Probe-level and gene-level differential expression results.
- `GSEA/`: Hallmark, KEGG, and GO enrichment results, ranked gene lists, selected gene set definitions, and selected saved GSEA objects.
- `PPI/`: STRING network data, Cytoscape session, and hub gene rankings.
- `ROC/`: ROC analysis results and representative probe information.
- `Survival/`: Statistical results of survival analysis.
- `sensitivity/`: Differential expression sensitivity analysis results.

## Analytical Workflow

### 1. Data Preprocessing and Quality Control

Raw CEL files were processed using the RMA algorithm implemented in the Bioconductor `affy` package.

Quality control included expression distribution assessment, principal component analysis (PCA), multidimensional scaling (MDS), Pearson correlation analysis, relative log expression (RLE), and normalized unscaled standard error (NUSE).

Sample group assignments were verified against GEO metadata using `GEOquery`. Technical metadata and principal component associations were examined for potential batch effects.

All 123 samples were retained for the primary analysis.

### 2. Differential Gene Expression Analysis

Differential expression analysis was performed using the `limma` package.

Probe annotation was performed using `hgu133plus2.db`. Unambiguously mapped probes were retained, and one representative probe per gene was selected based on the lowest adjusted P-value, with deterministic tie-breaking.

The final gene-level dataset contained 20,823 unique genes.

Differentially expressed genes (DEGs) were defined using:

- Absolute log2 fold change ≥ 1
- Benjamini–Hochberg adjusted P-value < 0.05

A total of 443 DEGs were identified, including 205 upregulated and 238 downregulated genes.

### 3. Gene Set Enrichment Analysis

Gene set enrichment analysis (GSEA) was performed using `clusterProfiler` with the `fgsea` backend. Genes were ranked according to their moderated t-statistics.

Gene sets were obtained using `msigdbr` from MSigDB version 2025.1.Hs.

The following collections were analyzed:

- Hallmark
- KEGG Legacy
- Gene Ontology — Biological Process (BP)
- Gene Ontology — Cellular Component (CC)
- Gene Ontology — Molecular Function (MF)

Statistical significance was defined as FDR < 0.05.

Ranked gene lists, enrichment results, and selected gene set definitions and GSEA objects are provided. The KEGG Legacy TERM2GENE file and saved KEGG GSEA object are excluded from the current repository snapshot because redistribution permissions have not been confirmed. Both can be regenerated using `scripts/13_KEGG_GSEA.R` with MSigDB 2025.1.Hs and msigdbr 25.1.1, subject to the applicable source terms. Run this script before `16_KEGG_Enrichment_Plots.R`.

### 4. Protein–Protein Interaction Network and Hub Gene Identification

The 443 DEGs were submitted to STRING using a high-confidence interaction threshold of 0.700.

Network visualization and topological analysis were performed using Cytoscape and the cytoHubba plugin.

Three ranking algorithms were applied:

- Maximal Clique Centrality (MCC)
- Maximum Neighborhood Component (MNC)
- Degree

The ten highest-ranked MCC genes were selected for subsequent analyses:

DLGAP5, KIF20A, KIF2C, NUF2, NCAPG, BUB1, CEP55, CENPE, CENPA, and CCNA2.

Detailed procedures are provided in `scripts/PPI_Analysis_README.md`.

### 5. Survival Analysis

The association between individual hub gene expression and overall survival was evaluated using the Kaplan–Meier Plotter breast cancer microarray module, with the median expression cutoff and JetSet best probe selection.

Sample-level survival data were analyzed locally using the R `survival` package to calculate log-rank P-values, hazard ratios, and 95% confidence intervals.

Benjamini–Hochberg correction was applied across the ten log-rank tests.

Detailed procedures are provided in `scripts/Survival_Analysis_README.md`.

### 6. Receiver Operating Characteristic Analysis

ROC analysis was performed using the `pROC` package to evaluate the ability of individual hub gene expression measurements to discriminate BRCA1-mutated from non-mutated samples.

AUC values and 95% confidence intervals were calculated using the DeLong method. Optimal expression thresholds were determined using the Youden index.

These results represent apparent discrimination within the analyzed dataset rather than independently validated diagnostic performance.

Detailed procedures are provided in `scripts/ROC_Analysis_README.md`.

### 7. Sensitivity Analysis

Differential expression analysis was repeated after excluding nine QC-flagged samples from the normalized expression matrix, leaving 114 samples.

The same differential expression and representative probe selection procedures were applied to both analyses.

Robustness was assessed using DEG overlap and Pearson correlation of log2 fold changes across all 20,823 common genes.

## Software and Dependencies

The analyses were performed using R version 4.5.2.

Key R packages include:

| Package | Version |
|---|---|
| affy | 1.88.0 |
| Biobase | 2.70.0 |
| limma | 3.66.0 |
| GEOquery | 2.78.0 |
| hgu133plus2.db | 3.13.0 |
| clusterProfiler | 4.18.4 |
| fgsea | 1.36.2 |
| msigdbr | 25.1.1 |
| enrichplot | 1.30.4 |
| ggplot2 | 4.0.2 |
| ggrepel | 0.9.8 |
| pROC | 1.19.0.1 |
| survival | 3.8-3 |

Additional packages, including `affyPLM`, `AnnotationDbi`, and `dplyr`, are required for specific analytical steps.

External software and resources include:

- Cytoscape 3.6.1
- cytoHubba 0.1
- STRING
- Kaplan–Meier Plotter

Available session information files provide additional details about the computational environment.

## Reproducing the Analysis

### Data Preparation

Download the original CEL files from the GEO dataset GSE27830.

The sample manifest provided in `data/cel_sample_manifest.csv` identifies the 123 samples included in this study.

Place the corresponding uncompressed CEL files in `data/raw/`.

Raw CEL files are not duplicated in this repository because they are publicly available through GEO.

The processed RMA expression object is provided in `data/processed/`, allowing downstream analyses to be performed without repeating raw data normalization.

### Script Execution

Install the required R packages and set the working directory to the repository root before executing the scripts.

The recommended execution order is:

| Step | Script |
|---|---|
| 1 | `00_session_info.R` |
| 2 | `01_RMA_normalization.R` |
| 3 | `02_QC_Boxplot_RMA.R` |
| 4 | `03_QC_PCA.R` |
| 5 | `04_QC_Intensity_Distribution.R` |
| 6 | `05_QC_Outlier_Assessment.R` |
| 7 | `06_GEO_Metadata_Batch_Assessment.R` |
| 8 | `07_MDS_Final.R` |
| 9 | `09_DEG_limma_123samples.R` |
| 10 | `08_Sensitivity_Analysis.R` |
| 11 | `10_Volcano_Plot.R` |
| 12 | `11_Prepare_Ranked_Gene_List.R` |
| 13 | `12_Hallmark_GSEA.R` |
| 14 | `13_KEGG_GSEA.R` |
| 15 | `14_GO_GSEA.R` |
| 16 | `15_Hallmark_Enrichment_Plots.R` |
| 17 | `16_KEGG_Enrichment_Plots.R` |
| 18 | `17_GO_Enrichment_Plots.R` |
| 19 | `18_ROC_Analysis.R` |
| 20 | `19_Survival_OS_FDR_Analysis.R` |

**Important:** Script 09 must be executed before script 08 because the sensitivity analysis requires the primary differential expression results.

PPI network construction and hub gene identification involve external software and graphical interfaces. These procedures are documented separately and should be completed before downstream hub gene analyses when reproducing the entire workflow from scratch.

The local survival analysis requires ten sample-level TXT exports from Kaplan–Meier Plotter. These files are excluded from the current repository snapshot because redistribution permissions have not been confirmed. Obtain the exports directly from Kaplan–Meier Plotter using the settings documented in `scripts/Survival_Analysis_README.md` and place them in the input directory required by `scripts/19_Survival_OS_FDR_Analysis.R` before running that script. The statistical results are retained. Exact reproduction may depend on the availability of the original source data and database version.

Existing output files with identical filenames may be overwritten when scripts are executed. A separate working copy is recommended when reproducing the analyses.

## Reproducibility Status

The repository contains the analysis scripts and selected outputs supporting the reported findings.

Individual reproducibility checks have been performed for selected analytical steps, including differential expression sensitivity analysis, KEGG enrichment analysis, and local survival calculations.

The complete workflow has not yet been executed end to end in a clean computational environment using the final repository structure.

Minor differences in graphical rendering may occur across operating systems and software versions.

## Data and Code Availability

The original microarray data are publicly available through the NCBI Gene Expression Omnibus under accession number GSE27830.

The analysis scripts, processed data, selected statistical results, and figures supporting the findings of this study are provided in this repository.

Additional analysis-specific documentation is available in the `scripts/` directory.


Third-party resources remain subject to their respective terms of use. See the [MSigDB license terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) and [Kaplan–Meier Plotter](https://kmplot.com/analysis/). Exclusion of selected files from the current snapshot does not imply removal from earlier repository history or archived releases.
