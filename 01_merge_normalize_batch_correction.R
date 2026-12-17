# 01_merge_normalize_batch_correction.R
# Merge GSE243173 and GSE223924, convert counts to log2(TPM + 1), and remove
# batch effects with limma::removeBatchEffect.
#
# Required input files (see data/README.md):
#   data/GSE243173_RawCountFile.txt
#   data/clin_GSE243173.csv
#   data/GSE223924_raw_count.csv
#
# Output files:
#   results/PT_2dataset_log2TPM_limma_remove_batch.csv
#   results/PT_2dataset_TPM.csv
#   results/clin_2dataset.csv

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(tidyverse)
  library(limma)
  library(IOBR)
})

dir.create("results", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Helper: map Ensembl IDs to gene symbols and collapse duplicated symbols
# ---------------------------------------------------------------------------
process_rna_seq <- function(expr_matrix) {
  # Strip Ensembl version suffix (e.g. ENSG00000000003.15 -> ENSG00000000003)
  clean_ids <- sub("\\..*", "", rownames(expr_matrix))
  rownames(expr_matrix) <- clean_ids

  # Ensembl ID to gene symbol
  id_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = clean_ids,
    keytype = "ENSEMBL",
    columns = "SYMBOL"
  ) %>%
    dplyr::distinct(ENSEMBL, .keep_all = TRUE) %>%
    dplyr::filter(!is.na(SYMBOL))

  # When several Ensembl IDs map to one symbol, keep the maximum count
  expr_with_symbol <- expr_matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column("ENSEMBL") %>%
    dplyr::inner_join(id_map, by = "ENSEMBL") %>%
    dplyr::group_by(SYMBOL) %>%
    dplyr::summarise(
      across(where(is.numeric), ~ round(max(.x))),
      .groups = "drop"
    ) %>%
    tibble::column_to_rownames("SYMBOL")

  return(expr_with_symbol)
}

# ---------------------------------------------------------------------------
# Dataset 1: GSE243173 (raw counts, Ensembl IDs)
# ---------------------------------------------------------------------------
sep <- read.table(
  "data/GSE243173_RawCountFile.txt",
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
clin1 <- read.csv(
  "data/clin_GSE243173.csv",
  header = TRUE,
  check.names = FALSE
)

# The clinical table rows follow the same sample order as the count matrix
# columns. Harmonize sample identifiers using the matrix column names.
stopifnot(nrow(clin1) == ncol(sep))
clin1$sample <- colnames(sep)
clin1 <- subset(clin1, group %in% c("Healthy", "Periodontitis"))
sep <- sep[, clin1$sample, drop = FALSE]
clin1 <- clin1[, c("sample", "group")]

sep1 <- process_rna_seq(sep)

# ---------------------------------------------------------------------------
# Dataset 2: GSE223924 (raw counts, gene symbols)
# ---------------------------------------------------------------------------
sep2 <- read.table(
  "data/GSE223924_raw_count.csv",
  sep = ",",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# GEO sample order: 10 Healthy, 10 gingivitis (PI), 10 Periodontitis.
# Gingivitis samples are excluded from the periodontal comparison.
clin2 <- data.frame(
  sample = colnames(sep2),
  group = rep(c("Healthy", "PI", "Periodontitis"), each = 10),
  stringsAsFactors = FALSE
)
clin2 <- subset(clin2, group %in% c("Healthy", "Periodontitis"))
sep2 <- sep2[, clin2$sample, drop = FALSE]

# ---------------------------------------------------------------------------
# Merge the two datasets on gene symbol
# ---------------------------------------------------------------------------
sep1 <- as.data.frame(sep1)
sep1$Gene <- gsub(" ", "", rownames(sep1))

sep2 <- as.data.frame(sep2)
sep2$Gene <- gsub(" ", "", rownames(sep2))

sep <- merge(sep1, sep2, by = "Gene", all = FALSE)
rownames(sep) <- sep$Gene
sep$Gene <- NULL

# ---------------------------------------------------------------------------
# TPM normalization and log2 transformation
# ---------------------------------------------------------------------------
set.seed(2021)
tpm1 <- IOBR::count2tpm(
  sep,
  idType = "SYMBOL",
  org = "hsa",
  source = "web"
)
tpm_mat <- as.matrix(tpm1)

# Linear TPM (kept for CIBERSORT, which is run on non-log TPM in script 04)
write.csv(
  as.data.frame(tpm_mat),
  "results/PT_2dataset_TPM.csv",
  row.names = TRUE
)

log2tpm <- log2(tpm_mat + 1)

# ---------------------------------------------------------------------------
# Batch correction with limma
# ---------------------------------------------------------------------------
clin1$batch <- "GSE243173"
clin2$batch <- "GSE223924"
clin <- rbind(clin1, clin2)

stopifnot(identical(colnames(log2tpm), clin$sample))

corrected <- removeBatchEffect(
  log2tpm,
  batch = clin$batch,
  group = clin$group
)

write.csv(
  as.data.frame(corrected),
  "results/PT_2dataset_log2TPM_limma_remove_batch.csv",
  row.names = TRUE
)
write.csv(
  clin,
  "results/clin_2dataset.csv",
  row.names = FALSE,
  quote = FALSE
)

message(
  "Merged matrix: ", nrow(corrected), " genes x ", ncol(corrected), " samples"
)
