# 00_setup_packages.R
# Install the R packages required by the analysis scripts (run once).
# IOBR and CellChat are installed from GitHub; all other packages are
# available from CRAN or Bioconductor.

cran_packages <- c(
  "tidyverse",
  "Hmisc",
  "e1071",
  "xgboost",
  "shapviz",
  "pROC",
  "caret",
  "Seurat",
  "harmony",
  "sctransform",
  "scTenifoldKnk"
)

bioc_packages <- c(
  "limma",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "clusterProfiler",
  "preprocessCore",
  "glmGamPoi"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran) > 0) {
  install.packages(missing_cran)
}

missing_bioc <- setdiff(bioc_packages, rownames(installed.packages()))
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE)
}

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

if (!requireNamespace("IOBR", quietly = TRUE)) {
  remotes::install_github("IOBR/IOBR")
}

if (!requireNamespace("CellChat", quietly = TRUE)) {
  remotes::install_github("jinworks/CellChat")
}
