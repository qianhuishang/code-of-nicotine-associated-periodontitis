# 06_ppi_hub_genes.R
# Integrate cytoHubba rankings from eight topological algorithms to identify
# the 12 core hub genes, check their overlap with the MCODE module, and run
# GO and KEGG enrichment for the core hub genes.
#
# Required input files:
#   data/cytohubba/*.csv   (one CSV per cytoHubba algorithm; first column =
#                           gene symbol, top 20 genes per algorithm)
#   data/mcode_1.csv       (genes of the highest-scoring MCODE cluster)
#
# Output files:
#   results/cytohubba_hub_gene_ranking.csv
#   results/core_hub_genes.csv
#   results/mcode_core_hub_overlap.csv
#   results/GO_core_hub_genes.csv
#   results/KEGG_core_hub_genes.csv

suppressPackageStartupMessages({
  library(tidyverse)
})

source("scripts/helpers.R")

# ---------------------------------------------------------------------------
# 1. Combine cytoHubba rankings
# ---------------------------------------------------------------------------
cytohubba_files <- list.files(
  "data/cytohubba",
  pattern = "\\.csv$",
  full.names = TRUE
)
stopifnot(length(cytohubba_files) > 0)

read_rank <- function(file) {
  # row.names = NULL prevents R from treating the gene-symbol column as row names
  df <- read.csv(
    file,
    header = TRUE,
    row.names = NULL,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  out <- df[, 1, drop = FALSE]
  out[[1]] <- trimws(out[[1]])
  colnames(out) <- tools::file_path_sans_ext(basename(file))
  out
}

rank_list <- lapply(cytohubba_files, read_rank)
combined <- do.call(cbind, rank_list)

# File names end with _top20 or _tpo20 (original export naming)
colnames(combined) <- sub("_(top20|tpo20)$", "", colnames(combined))

# Keep the eight topological algorithms used in the analysis
excluded_metrics <- c(
  "ClusteringCoefficient", "BottleNeck", "EcCentricity", "DMNC"
)
combined <- combined[, !(colnames(combined) %in% excluded_metrics), drop = FALSE]

# ---------------------------------------------------------------------------
# 2. Rank genes by the number of algorithms in which they appear
# ---------------------------------------------------------------------------
rank_long <- combined %>%
  tidyr::pivot_longer(everything()) %>%
  dplyr::filter(!is.na(value))

# Binary gene x algorithm matrix (1 = gene in the top 20 of that algorithm)
genes_all <- unique(rank_long$value)
algorithms <- unique(rank_long$name)
binary_data <- matrix(
  0L,
  nrow = length(genes_all),
  ncol = length(algorithms),
  dimnames = list(genes_all, algorithms)
)
binary_data[cbind(
  match(rank_long$value, genes_all),
  match(rank_long$name, algorithms)
)] <- 1L

hub_scores <- rowSums(binary_data)
hub_ranking <- data.frame(
  Gene = names(hub_scores),
  Score = as.integer(hub_scores)
) %>%
  dplyr::arrange(dplyr::desc(Score))

core_hub_genes <- hub_ranking$Gene[1:12]

write.csv(
  hub_ranking,
  "results/cytohubba_hub_gene_ranking.csv",
  row.names = FALSE,
  quote = FALSE
)
write.csv(
  data.frame(Rank = 1:12, Gene = core_hub_genes),
  "results/core_hub_genes.csv",
  row.names = FALSE,
  quote = FALSE
)

message(
  "Core hub genes (top 12): ",
  paste(core_hub_genes, collapse = ", ")
)

# ---------------------------------------------------------------------------
# 3. Check overlap with the MCODE module
# ---------------------------------------------------------------------------
mcode <- read.csv("data/mcode_1.csv", header = TRUE, check.names = FALSE)
mcode$MCODE <- gsub(" ", "", mcode$MCODE)

mcode_overlap <- intersect(mcode$MCODE, core_hub_genes)
write.csv(
  data.frame(Gene = mcode_overlap),
  "results/mcode_core_hub_overlap.csv",
  row.names = FALSE,
  quote = FALSE
)
message(
  "Core hub genes contained in the MCODE module: ",
  length(mcode_overlap), "/", length(core_hub_genes)
)

# ---------------------------------------------------------------------------
# 4. GO and KEGG enrichment of the 12 core hub genes
# ---------------------------------------------------------------------------
enrich_hub <- run_go_kegg_enrichment(
  genes = core_hub_genes,
  out_prefix = "core_hub_genes"
)
