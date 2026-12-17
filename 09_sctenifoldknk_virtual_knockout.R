# 09_sctenifoldknk_virtual_knockout.R
# Virtual gene knockout of CXCL8 in neutrophils and KDR in endothelial cells
# with scTenifoldKnk.
#
# Required input file:
#   results/scrnaseq_integrated.rds   (from script 08)
#
# Output files:
#   results/scTenifoldKnk_Neu_CXCL8.rds
#   results/scTenifoldKnk_Neu_CXCL8_diffRegulation.csv
#   results/scTenifoldKnk_Endo_KDR.rds
#   results/scTenifoldKnk_Endo_KDR_diffRegulation.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(scTenifoldKnk)
})

dir.create("results", showWarnings = FALSE)

pd.integrated <- readRDS("results/scrnaseq_integrated.rds")

n_cores <- max(1L, parallel::detectCores() - 1L)

run_virtual_knockout <- function(object,
                                 cell_pattern,
                                 target_gene,
                                 output_prefix,
                                 min_cells_fraction = 0.05,
                                 min_expressing_cells = 10) {
  cells <- colnames(object)[grepl(cell_pattern, object$sub_type)]
  sub_object <- subset(object, cells = cells)

  # Merge Seurat v5 layers before extracting the count matrix
  sub_object[["RNA"]] <- JoinLayers(sub_object[["RNA"]])
  counts_matrix <- LayerData(sub_object, assay = "RNA", layer = "counts")

  n_expressing <- sum(counts_matrix[target_gene, ] > 0)
  total_cells <- ncol(counts_matrix)
  if (n_expressing < min_expressing_cells) {
    stop(
      target_gene, " is detected in only ", n_expressing,
      " cells; at least ", min_expressing_cells, " are required."
    )
  }

  # Keep genes detected in more than 5% of cells; retain the target gene
  keep_genes <- rowSums(counts_matrix > 0) > total_cells * min_cells_fraction
  if (!(target_gene %in% rownames(counts_matrix)[keep_genes])) {
    message(
      "Note: ", target_gene,
      " was below the expression filter and is retained for the knockout."
    )
    keep_genes <- keep_genes | rownames(counts_matrix) == target_gene
  }
  counts_matrix_filtered <- counts_matrix[keep_genes, , drop = FALSE]

  message(
    "Running scTenifoldKnk for ", target_gene, ": ",
    nrow(counts_matrix_filtered), " genes x ",
    ncol(counts_matrix_filtered), " cells"
  )

  output_ko <- scTenifoldKnk(
    countMatrix = counts_matrix_filtered,
    gKO = target_gene,
    nCores = n_cores,
    qc = TRUE
  )

  saveRDS(output_ko, paste0(output_prefix, ".rds"))
  write.csv(
    output_ko$diffRegulation,
    paste0(output_prefix, "_diffRegulation.csv"),
    row.names = FALSE
  )

  invisible(output_ko)
}

# CXCL8 knockout in neutrophils (Neu_CXCL8_P and Neu_CXCL8_N cells)
run_virtual_knockout(
  object = pd.integrated,
  cell_pattern = "^Neu_",
  target_gene = "CXCL8",
  output_prefix = "results/scTenifoldKnk_Neu_CXCL8"
)

# KDR knockout in endothelial cells (Endo_KDR_P and Endo_KDR_N cells)
run_virtual_knockout(
  object = pd.integrated,
  cell_pattern = "^Endo_",
  target_gene = "KDR",
  output_prefix = "results/scTenifoldKnk_Endo_KDR"
)
