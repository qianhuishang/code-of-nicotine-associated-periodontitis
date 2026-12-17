# 05_immune_gene_correlation.R
# Correlation between immune cell fractions (CIBERSORT) and expression of
# CXCL8, KDR, CXCR4, ICAM1 and SPP1 across the 32 bulk samples.
#
# Required input files:
#   results/CIBERSORT_relative_TPM.tsv                  (from script 04)
#   results/PT_2dataset_log2TPM_limma_remove_batch.csv  (from script 01)
#   results/clin_2dataset.csv                           (from script 01)
#
# Output file:
#   results/immune_cell_gene_correlations.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmisc)
})

cib <- read.delim(
  "results/CIBERSORT_relative_TPM.tsv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
clin <- read.csv(
  "results/clin_2dataset.csv",
  header = TRUE,
  check.names = FALSE
)
stopifnot(identical(rownames(cib), clin$sample))

expr <- read.csv(
  "results/PT_2dataset_log2TPM_limma_remove_batch.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

genes <- c("CXCL8", "KDR", "CXCR4", "ICAM1", "SPP1")
stopifnot(all(genes %in% rownames(expr)))

gene_expr <- as.data.frame(t(expr[genes, , drop = FALSE]))
stopifnot(identical(rownames(gene_expr), rownames(cib)))

# Cell-type columns; drop the cell type with all-zero estimates
cell_types <- setdiff(colnames(cib), c("P-value", "Correlation", "RMSE"))
is_constant <- vapply(
  cell_types,
  function(ct) length(unique(cib[[ct]])) == 1,
  logical(1)
)
cell_types <- cell_types[!is_constant]

# Pearson correlation (Hmisc::rcorr) between cell fractions and gene expression
cor_input <- cbind(
  as.matrix(cib[, cell_types, drop = FALSE]),
  as.matrix(gene_expr[, genes, drop = FALSE])
)
cor_res <- rcorr(cor_input, type = "pearson")

r_mat <- cor_res$r[cell_types, genes, drop = FALSE]
p_mat <- cor_res$P[cell_types, genes, drop = FALSE]

cor_df <- data.frame(
  Cell_Type = rep(rownames(r_mat), times = length(genes)),
  Gene = rep(genes, each = nrow(r_mat)),
  Correlation = as.vector(r_mat),
  p_value = as.vector(p_mat),
  stringsAsFactors = FALSE
)

cor_df$p.adjust <- p.adjust(cor_df$p_value, method = "fdr")
cor_df$Significance <- dplyr::case_when(
  cor_df$p.adjust < 0.001 ~ "***",
  cor_df$p.adjust < 0.01 ~ "**",
  cor_df$p.adjust < 0.05 ~ "*",
  TRUE ~ ""
)

write.csv(
  cor_df,
  "results/immune_cell_gene_correlations.csv",
  row.names = FALSE,
  quote = FALSE
)

message(
  "Correlation tests: ", nrow(cor_df),
  "; significant after FDR < 0.05: ", sum(cor_df$p.adjust < 0.05)
)
