# 03_target_intersection_and_enrichment.R
# Intersect periodontitis DEGs with nicotine-associated genes from the
# Comparative Toxicogenomics Database (CTD), then run GO and KEGG enrichment
# on the overlapping genes.
#
# Required input files:
#   results/DEG_PT_vs_Healthy_limma.csv           (from script 02)
#   data/CTD_D009538_nicotine_targets.csv         (CTD export; MeSH D009538)
#
# Output files:
#   results/overlapping_genes_deg_ctd.csv
#   results/GO_all_overlapping_genes.csv
#   results/KEGG_all_overlapping_genes.csv

suppressPackageStartupMessages({
  library(tidyverse)
})

source("scripts/helpers.R")

deg <- read.csv(
  "results/DEG_PT_vs_Healthy_limma.csv",
  header = TRUE,
  check.names = FALSE
)

# Up-regulated periodontitis DEGs
deg_sig <- subset(deg, adj.P.Val < 0.05 & logFC > 0.5)

# Nicotine-associated genes exported from CTD (column "Gene Symbol")
ctd <- read.csv(
  "data/CTD_D009538_nicotine_targets.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)
ctd_genes <- unique(na.omit(ctd$Gene.Symbol))

overlap <- intersect(deg_sig$gene, ctd_genes)
overlap_df <- deg_sig[deg_sig$gene %in% overlap, ]

write.csv(
  overlap_df,
  "results/overlapping_genes_deg_ctd.csv",
  row.names = FALSE,
  quote = FALSE
)

message(
  "DEGs (adj.P.Val < 0.05, logFC > 0.5): ", nrow(deg_sig),
  "; CTD nicotine-associated genes: ", length(ctd_genes),
  "; overlapping genes: ", length(overlap)
)

# GO (BP, CC, MF) and KEGG enrichment of the overlapping genes
enrich_all <- run_go_kegg_enrichment(
  genes = overlap,
  out_prefix = "all_overlapping_genes"
)
