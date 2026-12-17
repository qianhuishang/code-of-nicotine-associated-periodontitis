# code-of-nicotine-associated-periodontitis
# Code for: CXCL8 and KDR as candidate targets of neutrophil-endothelial crosstalk in nicotine-associated periodontitis

This repository contains the R code for the bulk-tissue, immune deconvolution, machine-learning, single-cell and virtual knockout analyses reported in the manuscript.

The repository covers the computational analyses performed on public data:

- integration of two bulk transcriptomic datasets (GSE243173 and GSE223924), TPM normalization and batch correction;
- differential expression analysis (limma);
- intersection with nicotine-associated genes from the Comparative Toxicogenomics Database (CTD) and GO/KEGG enrichment;
- CIBERSORT immune cell deconvolution and group comparison;
- correlation between immune cell fractions and candidate gene expression;
- cytoHubba/MCODE-based hub gene identification and hub-gene enrichment;
- XGBoost classification with SHAP-based feature importance and five-fold cross-validation;
- single-cell RNA-seq processing (GSE164241): quality control, SCTransform, Harmony integration, clustering and annotation of major cell types, and subclustering of myeloid, neutrophil and endothelial cells;
- intercellular communication analysis with CellChat in healthy and periodontitis tissues;
- virtual gene knockout of CXCL8 in neutrophils and KDR in endothelial cells with scTenifoldKnk, followed by GO enrichment of the dysregulated genes.

Molecular docking was performed with external software and is not part of this repository. Plotting code is not included; all scripts export result tables (CSV/TSV) that were used to generate the figures. Exploratory analyses that are not reported in the manuscript (for example, GSVA of MSigDB C2/C5 gene sets) are also not included.

## Repository layout

```
.
├── scripts/
│   ├── 00_setup_packages.R
│   ├── helpers.R
│   ├── 01_merge_normalize_batch_correction.R
│   ├── 02_differential_expression.R
│   ├── 03_target_intersection_and_enrichment.R
│   ├── 04_cibersort_infiltration.R
│   ├── 05_immune_gene_correlation.R
│   ├── 06_ppi_hub_genes.R
│   ├── 07_xgboost_shap_cross_validation.R
│   ├── 08_scrnaseq_integration_annotation.R
│   ├── 09_sctenifoldknk_virtual_knockout.R
│   ├── 10_sctenifoldknk_go_enrichment.R
│   └── 11_cellchat_cell_cell_communication.R
├── data/
│   ├── README.md
│   ├── CTD_D009538_nicotine_targets.csv
│   ├── cytohubba/
│   ├── mcode_1.csv
│   └── GSE164241_samples.csv
├── external/
│   └── README.md
└── results/
```

## Requirements

- R 4.5.x (tested with R 4.5.2 on Windows).
- Bulk analyses: tidyverse, Hmisc, e1071, preprocessCore, limma, org.Hs.eg.db, AnnotationDbi, clusterProfiler, IOBR, xgboost, shapviz, pROC, caret.
- Single-cell analyses: Seurat, glmGamPoi, sctransform, harmony, scTenifoldKnk, CellChat.
- Run `scripts/00_setup_packages.R` once to install missing packages.
- CIBERSORT source code and the LM22 signature matrix must be downloaded separately (see `external/README.md`).
- Internet access is required for `IOBR::count2tpm(source = "web")` (Ensembl annotation through biomaRt) and for `clusterProfiler::enrichKEGG()` (KEGG REST API).

