# 02_differential_expression.R
# Differential expression between Periodontitis and Healthy samples using limma.
#
# Required input files:
#   results/PT_2dataset_log2TPM_limma_remove_batch.csv  (from script 01)
#   results/clin_2dataset.csv                           (from script 01)
#
# Output file:
#   results/DEG_PT_vs_Healthy_limma.csv

suppressPackageStartupMessages({
  library(limma)
})

sep <- read.csv(
  "results/PT_2dataset_log2TPM_limma_remove_batch.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
clin <- read.csv(
  "results/clin_2dataset.csv",
  header = TRUE,
  check.names = FALSE
)

stopifnot(identical(colnames(sep), clin$sample))

Group <- factor(clin$group, levels = c("Periodontitis", "Healthy"))
design <- model.matrix(~ 0 + Group)
colnames(design) <- c("Periodontitis", "Healthy")

fit <- lmFit(sep, design)
contrast.matrix <- makeContrasts(Periodontitis - Healthy, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# lfc = log(1, 2) = 0: all tested genes are returned; effect-size filtering
# (adj.P.Val < 0.05 and logFC > 0.5) is applied in script 03.
diff1 <- topTable(
  fit2,
  adjust.method = "fdr",
  coef = 1,
  p.value = 1,
  lfc = log(1, 2),
  number = 50000,
  sort.by = "logFC"
)

diff1$gene <- rownames(diff1)
diff1 <- diff1[, c("gene", setdiff(colnames(diff1), "gene"))]

write.csv(
  diff1,
  "results/DEG_PT_vs_Healthy_limma.csv",
  row.names = FALSE,
  quote = FALSE
)

message("Genes tested: ", nrow(diff1))
message(
  "Up-regulated DEGs (adj.P.Val < 0.05, logFC > 0.5): ",
  sum(diff1$adj.P.Val < 0.05 & diff1$logFC > 0.5)
)
