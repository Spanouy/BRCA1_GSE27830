# PPI Network Analysis and Hub Gene Identification

## Project
Differential Gene Expression and Network Analysis of BRCA1-Mutated versus Non-Mutated Breast Cancer (GSE27830)

## 1. Overview

This document describes the protein–protein interaction (PPI) network analysis and hub gene identification performed using STRING, Cytoscape, and the cytoHubba plugin.

The analysis was based on 443 differentially expressed genes (DEGs) identified from the GSE27830 microarray dataset.

The purpose was to investigate functional associations among DEG-encoded proteins and identify highly connected or centrally positioned genes within the resulting PPI network.

## 2. Input Data

Input file:
`results/DEG/DEG_Final_443.csv`

Number of DEGs: 443

Differential expression criteria:
- Adjusted P-value < 0.05
- Absolute log2 fold change >= 1
- Multiple-testing adjustment: Benjamini–Hochberg

Comparison:
BRCA1-mutated versus non-mutated breast cancer.

Gene symbols were extracted from the final DEG table and used as input for STRING.

STRING input file:
`results/PPI/STRING_Input_443_Genes.txt`

## 3. STRING PPI Network Construction

Database: STRING (version 12.5)

Website: https://string-db.org/

Organism: Homo sapiens

Parameters:
- Input: 443 DEG gene symbols
- Minimum required interaction score: 0.700 (high confidence)
- Network type: Full STRING network
- Additional interactors: 0

STRING network statistics:
- Number of nodes: 428
- Number of edges: 551
- Average node degree: 2.57
- Average local clustering coefficient: 0.148
- Expected number of edges: 181
- PPI enrichment p-value: < 1.0e-64

The significant PPI enrichment indicates that the input proteins exhibit more interactions than expected for a comparable random protein set.

STRING interactions represent known and predicted functional associations and should not all be interpreted as experimentally confirmed direct physical interactions.

The interaction network was exported from STRING for further analysis in Cytoscape.

## 4. Cytoscape Network Analysis

Software: Cytoscape (version 3.6.1)

The STRING interaction file was imported using:

File > Import > Network from File

Imported network statistics:
- Number of nodes: 200
- Number of edges: 551

The imported edge-list network contained fewer nodes than the STRING network summary.

This difference is consistent with the omission of nodes without reported interactions from the exported edge list. The exact status of the remaining 228 nodes was not independently verified against a complete STRING node list.

Hub gene identification was performed on the imported Cytoscape network containing 200 nodes and 551 edges.

## 5. Hub Gene Identification

Plugin: cytoHubba (version 0.1)

Three topological ranking algorithms were applied:

1. Maximal Clique Centrality (MCC)
2. Maximum Neighborhood Component (MNC)
3. Degree

For each algorithm, the top 10 ranked genes were selected.

MCC was designated as the primary ranking method. MNC and Degree were used to compare the resulting hub gene selections.

### 5.1 Top 10 Hub Genes Identified by MCC

The MCC-ranked hub genes were:

1. DLGAP5
2. KIF20A
3. KIF2C
4. NUF2
5. NCAPG
6. BUB1
7. CEP55
8. CENPE
9. CENPA
10. CCNA2

The original cytoHubba score and ranking files are retained to preserve the software-generated results.

### 5.2 Comparison of MCC, MNC, and Degree

The top 10 gene sets identified by MNC and Degree were identical, although their reported rankings differed.

Eight genes were shared among all three methods:

- DLGAP5
- KIF20A
- KIF2C
- NUF2
- NCAPG
- BUB1
- CEP55
- CCNA2

Two genes were present only in the MCC top-10 set:

- CENPE
- CENPA

Two genes were shared by the MNC and Degree top-10 sets but absent from the MCC top-10 set:

- FOXM1
- CDC20

The MCC top-10 genes were retained as the primary hub gene candidates.

The agreement among ranking methods represents topological consistency within the same PPI network, rather than independent biological validation.

## 6. Venn Diagram Decision

A three-set Venn diagram was considered for visualizing overlap among MCC, MNC, and Degree.

However, the MNC and Degree top-10 gene sets were identical.

Consequently, a conventional three-circle Venn diagram was not included in the final analysis presentation.

The overlap among the three methods is instead documented using their ranked gene lists and a comparison table.

## 7. Output Files

### Input

- `results/DEG/DEG_Final_443.csv`
- `results/PPI/STRING_Input_443_Genes.txt`

### Network and Hub Gene Results

- `results/PPI/string_interactions_short_428_nodes.tsv`
- `results/PPI/Hub_Genes_MCC_Top10.csv`
- `results/PPI/MNC.csv`
- `results/PPI/degree.csv`
- `results/PPI/Hub_Genes_Three_Method_Comparison.csv`

### Figures (`figures/PPI/`)

- STRING PPI network
- Cytoscape hub gene network
- Final MCC top-10 hub gene network

### Cytoscape Session

The Cytoscape session is retained in `.cys` format to preserve the network and visualization state:

`results/PPI/GSE27830_PPI_HubGenes.cys`

## 8. Reproducibility

The STRING and Cytoscape analyses were performed through their graphical user interfaces.

This README documents the analysis parameters, network statistics, ranking algorithms, and output files.

The original STRING export, cytoHubba ranking files, and Cytoscape session are retained to facilitate reproduction and inspection.

Software versions:

- STRING: 12.5 (version reported on the website when checked; the historical analysis version was not independently verified)
- Cytoscape: 3.6.1
- cytoHubba: 0.1
- Java: 1.8.0_381

The archived STRING interaction export provides the network input for reproducing the Cytoscape analysis.

No automated R script was used to calculate the cytoHubba rankings in this workflow.

## 9. Interpretation

The identified hub genes are primarily associated with cell-cycle progression, mitotic regulation, chromosome segregation, and related cellular processes.

Their centrality within the STRING-derived PPI network suggests potential functional relevance to differences between BRCA1-mutated and non-mutated breast cancer samples.

However, network centrality alone does not establish causality, diagnostic performance, prognostic significance, or experimental validation.

Further analyses are required to evaluate these potential biological and clinical roles.
