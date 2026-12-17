# 10_sctenifoldknk_go_enrichment.R
# Rank dysregulated genes after virtual knockout and compare GO biological
# process enrichment between the CXCL8 (neutrophil) and KDR (endothelial)
# knockout models.
#
# Required input files:
#   results/scTenifoldKnk_Neu_CXCL8_diffRegulation.csv   (from script 09)
#   results/scTenifoldKnk_Endo_KDR_diffRegulation.csv    (from script 09)
#
# Output files:
#   results/sctenifoldknk_top15_genes.csv
#   results/sctenifoldknk_top100_genes.csv
#   results/GO_BP_knockout_comparison.csv

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

dir.create("results", showWarnings = FALSE)

prepare_table <- function(file, target_gene) {
  d <- read.csv(file, stringsAsFactors = FALSE)
  d <- d[d$gene != target_gene & !grepl("^RP[LS]|^MT-", d$gene), ]
  d[order(-d$distance), ]
}

neu <- prepare_table(
  "results/scTenifoldKnk_Neu_CXCL8_diffRegulation.csv",
  "CXCL8"
)
endo <- prepare_table(
  "results/scTenifoldKnk_Endo_KDR_diffRegulation.csv",
  "KDR"
)

# Genes with nominal p < 0.05 are considered dysregulated
neu_sig <- neu[neu$p.value < 0.05, ]
endo_sig <- endo[endo$p.value < 0.05, ]

# Top 15 genes by distance (Fig. 5A and 5B)
top15 <- rbind(
  data.frame(
    model = "CXCL8_knockout_neutrophils",
    rank = seq_len(15),
    neu_sig[seq_len(15), c("gene", "distance", "Z", "FC", "p.value", "p.adj")],
    row.names = NULL
  ),
  data.frame(
    model = "KDR_knockout_endothelial",
    rank = seq_len(15),
    endo_sig[seq_len(15), c("gene", "distance", "Z", "FC", "p.value", "p.adj")],
    row.names = NULL
  )
)
write.csv(top15, "results/sctenifoldknk_top15_genes.csv", row.names = FALSE)

# Top 100 dysregulated genes by distance used for GO enrichment
neu_top100 <- head(neu_sig$gene, 100)
endo_top100 <- head(endo_sig$gene, 100)
write.csv(
  data.frame(neu_top100 = neu_top100, endo_top100 = endo_top100),
  "results/sctenifoldknk_top100_genes.csv",
  row.names = FALSE
)

# GO biological process enrichment (compareCluster)
endo_convert <- bitr(
  endo_top100,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
neu_convert <- bitr(
  neu_top100,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_list <- list(
  "Endo: KDR virtual KO" = endo_convert$ENTREZID,
  "Neu: CXCL8 virtual KO" = neu_convert$ENTREZID
)

comp_GO <- compareCluster(
  geneCluster = gene_list,
  fun = "enrichGO",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

write.csv(
  as.data.frame(comp_GO),
  "results/GO_BP_knockout_comparison.csv",
  row.names = FALSE
)
