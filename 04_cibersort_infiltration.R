# 04_cibersort_infiltration.R
# Estimate relative and absolute abundances of 22 immune cell types with
# CIBERSORT, then compare cell-type fractions between Healthy and
# Periodontitis samples.
#
# Required input files:
#   results/PT_2dataset_TPM.csv                         (from script 01)
#   results/clin_2dataset.csv                           (from script 01)
#   external/cibersort.R  and  external/LM22.txt        (see external/README.md)
#
# Output files:
#   results/CIBERSORT_input_TPM_limma_batch_corrected.tsv
#   results/CIBERSORT_relative_TPM.tsv
#   results/CIBERSORT_absolute_TPM.tsv
#   results/CIBERSORT_cell_type_group_comparison.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(e1071)
  library(parallel)
  library(preprocessCore)
})

dir.create("results", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Prepare the expression matrix for CIBERSORT
#    CIBERSORT expects non-log TPM values, so batch correction is repeated on
#    the linear TPM matrix (removeBatchEffect with the same batch and group).
# ---------------------------------------------------------------------------
tpm <- read.csv(
  "results/PT_2dataset_TPM.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
clin <- read.csv(
  "results/clin_2dataset.csv",
  header = TRUE,
  check.names = FALSE
)
stopifnot(identical(colnames(tpm), clin$sample))

corrected_tpm <- removeBatchEffect(
  as.matrix(tpm),
  batch = clin$batch,
  group = clin$group
)

expr <- as.matrix(corrected_tpm)
# Batch-corrected values can be slightly negative; CIBERSORT does not accept
# negative values or missing values, so genes with any negative value are
# removed.
expr[expr < 0] <- NA
expr <- na.omit(expr)

cib_input <- data.frame(
  GeneSymbol = rownames(expr),
  expr,
  check.names = FALSE
)
write.table(
  cib_input,
  "results/CIBERSORT_input_TPM_limma_batch_corrected.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ---------------------------------------------------------------------------
# 2. Run CIBERSORT (LM22 signature, 100 permutations, no quantile normalization)
# ---------------------------------------------------------------------------
source("external/cibersort.R")

set.seed(2025)
cib_relative <- CIBERSORT(
  "external/LM22.txt",
  "results/CIBERSORT_input_TPM_limma_batch_corrected.tsv",
  absolute = FALSE,
  perm = 100,
  QN = FALSE
)
write.table(
  cib_relative,
  "results/CIBERSORT_relative_TPM.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE
)

cib_absolute <- CIBERSORT(
  "external/LM22.txt",
  "results/CIBERSORT_input_TPM_limma_batch_corrected.tsv",
  absolute = TRUE,
  perm = 100,
  QN = FALSE
)
write.table(
  cib_absolute,
  "results/CIBERSORT_absolute_TPM.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE
)

# ---------------------------------------------------------------------------
# 3. Compare cell-type fractions between groups
# ---------------------------------------------------------------------------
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

cell_types <- setdiff(colnames(cib), c("P-value", "Correlation", "RMSE"))

# Remove cell types with zero variance (all-zero fractions in these data)
is_constant <- vapply(
  cell_types,
  function(ct) length(unique(cib[[ct]])) == 1,
  logical(1)
)
if (any(is_constant)) {
  message(
    "Excluded constant cell types: ",
    paste(cell_types[is_constant], collapse = ", ")
  )
}
cell_types <- cell_types[!is_constant]

long <- cib[, cell_types, drop = FALSE] %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::left_join(clin[, c("sample", "group")], by = "sample") %>%
  tidyr::pivot_longer(
    cols = all_of(cell_types),
    names_to = "Cell_Type",
    values_to = "Proportion"
  )

stopifnot(!anyNA(long$group))

group_means <- long %>%
  dplyr::group_by(Cell_Type, group) %>%
  dplyr::summarise(
    Mean = mean(Proportion),
    SD = sd(Proportion),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = c(Mean, SD),
    names_glue = "{group}_{.value}"
  )

# Two-sided t-test with equal variances between Healthy and Periodontitis
t_test_results <- long %>%
  dplyr::group_by(Cell_Type) %>%
  dplyr::group_modify(function(data, key) {
    tt <- t.test(
      data$Proportion[data$group == "Healthy"],
      data$Proportion[data$group == "Periodontitis"],
      var.equal = TRUE
    )
    data.frame(
      t_statistic = unname(tt$statistic),
      p_value = tt$p.value
    )
  }) %>%
  dplyr::ungroup()

comparison <- t_test_results %>%
  dplyr::left_join(group_means, by = "Cell_Type") %>%
  dplyr::select(
    Cell_Type,
    Healthy_Mean, Healthy_SD,
    Periodontitis_Mean, Periodontitis_SD,
    t_statistic, p_value
  ) %>%
  dplyr::mutate(
    dplyr::across(dplyr::where(is.numeric), ~ round(.x, 3)),
    Difference = Periodontitis_Mean - Healthy_Mean,
    Significance = dplyr::case_when(
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "NS"
    )
  ) %>%
  dplyr::arrange(p_value)

write.csv(
  comparison,
  "results/CIBERSORT_cell_type_group_comparison.csv",
  row.names = FALSE,
  quote = FALSE
)
