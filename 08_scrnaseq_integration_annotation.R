# 08_scrnaseq_integration_annotation.R
# GSE164241 gingival scRNA-seq: quality control, SCTransform, Harmony
# integration, clustering, major cell-type annotation and subclustering of
# myeloid, neutrophil and endothelial populations.
#
# Required input files (see data/README.md):
#   data/GSE164241/GSMxxxxxxx/    10x Genomics matrices, one folder per sample
#   data/GSE164241_samples.csv    sample metadata (21 samples)
#
# Output files:
#   results/scrnaseq_integrated.rds
#   results/scrnaseq_cell_metadata.csv
#   results/scrnaseq_subtype_counts.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(glmGamPoi)
  library(sctransform)
  library(harmony)
  library(dplyr)
})

dir.create("results", showWarnings = FALSE)

samples <- read.csv("data/GSE164241_samples.csv", stringsAsFactors = FALSE)

# ---------------------------------------------------------------------------
# 1. Load each sample and build Seurat objects
# ---------------------------------------------------------------------------
objects <- lapply(seq_len(nrow(samples)), function(i) {
  counts <- Read10X(file.path("data/GSE164241", samples$gsm[i]))
  rownames(counts) <- gsub("_", ".", rownames(counts))
  CreateSeuratObject(
    counts = counts,
    project = samples$sample_id[i],
    min.cells = 3,
    min.features = 200
  )
})
names(objects) <- samples$sample_id

pd.integrated <- merge(
  x = objects[[1]],
  y = objects[-1],
  add.cell.ids = samples$sample_id,
  project = "PD"
)

# Healthy / PD label (sample identifiers are Healthy_1 ... Healthy_13, PD_1 ... PD_8)
pd.integrated$pheno <- sub("_.*", "", pd.integrated$orig.ident)

# ---------------------------------------------------------------------------
# 2. Quality control
# ---------------------------------------------------------------------------
pd.integrated[["percent.mt"]] <- PercentageFeatureSet(pd.integrated, pattern = "^MT-")
pd.integrated <- subset(
  pd.integrated,
  subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
    nCount_RNA > 500 & percent.mt < 15
)

# ---------------------------------------------------------------------------
# 3. Normalization, dimension reduction and clustering
# ---------------------------------------------------------------------------
pd.integrated <- SCTransform(
  pd.integrated,
  method = "glmGamPoi",
  vars.to.regress = c("percent.mt", "nCount_RNA"),
  conserve.memory = TRUE,
  verbose = FALSE
)

pd.integrated <- RunPCA(
  pd.integrated,
  npcs = 50,
  features = VariableFeatures(pd.integrated)
)

pd.integrated <- RunHarmony(
  pd.integrated,
  group.by.vars = "orig.ident",
  reduction = "pca",
  assay.use = "SCT",
  reduction.save = "harmony",
  dims.use = 1:50
)

pd.integrated <- RunUMAP(
  pd.integrated,
  reduction = "harmony",
  dims = 1:50
)

pd.integrated <- FindNeighbors(
  pd.integrated,
  reduction = "harmony",
  dims = 1:30
)
pd.integrated <- FindClusters(pd.integrated, resolution = 0.5)
pd.integrated <- FindClusters(pd.integrated, resolution = 0.1)

# ---------------------------------------------------------------------------
# 4. Major cell-type annotation
#    Cluster labels were assigned from the expression of established marker
#    genes (endothelial: VWF, PECAM1, RAMP2; fibroblast: COL1A1, DCN, LUM;
#    epithelial: KRT14, KRT15, SPRR1B; T/NK: CD3D, CD2, GNLY, NKG7;
#    myeloid: CD14, CD68, ITGAM, HLA-DPB1; B cell: CD19, CD79A, MS4A1;
#    plasma: XBP1, IRF4, CD38; mast: TPSB2, TPSAB1; pDC: IRF7, IL3RA).
# ---------------------------------------------------------------------------
major_map <- c(
  "0" = "Endothelial",
  "1" = "NK/T",
  "2" = "Fibroblast",
  "3" = "Plasma",
  "4" = "Epithelial",
  "5" = "Fibroblast",
  "6" = "Myeloid",
  "7" = "B_cell",
  "8" = "Others",
  "9" = "Mast",
  "10" = "Endothelial",
  "11" = "Epithelial",
  "12" = "pDC"
)

Idents(pd.integrated) <- pd.integrated$SCT_snn_res.0.1
pd.integrated <- RenameIdents(pd.integrated, major_map)
pd.integrated$cell_type <- Idents(pd.integrated)
Idents(pd.integrated) <- pd.integrated$cell_type

# ---------------------------------------------------------------------------
# 5. Myeloid subclustering (mDC, Neutrophil, Macrophage)
# ---------------------------------------------------------------------------
mye <- subset(pd.integrated, idents = "Myeloid")
mye <- RunPCA(mye, verbose = FALSE)
mye <- RunHarmony(
  mye,
  reduction = "pca",
  group.by.vars = "orig.ident",
  assay.use = "SCT",
  dims.use = 1:30,
  reduction.save = "harmony"
)
mye <- RunUMAP(mye, reduction = "harmony", dims = 1:30, reduction.name = "umap")
mye <- FindNeighbors(mye, reduction = "harmony", dims = 1:30)
mye <- FindClusters(mye, resolution = 0.1)

Idents(mye) <- mye$SCT_snn_res.0.1
mye <- RenameIdents(mye, c(
  "0" = "mDC",
  "1" = "Neu",
  "2" = "Macro"
))
mye$mye_type <- Idents(mye)

# ---------------------------------------------------------------------------
# 6. Neutrophil subclustering (CXCL8-positive and CXCL8-negative)
# ---------------------------------------------------------------------------
neu <- subset(mye, idents = "Neu")
neu <- RunPCA(neu, verbose = FALSE)
neu <- RunHarmony(
  neu,
  reduction = "pca",
  group.by.vars = "orig.ident",
  assay.use = "SCT",
  dims.use = 1:20,
  reduction.save = "harmony"
)
neu <- RunUMAP(neu, reduction = "harmony", dims = 1:20, reduction.name = "umap")
neu <- FindNeighbors(neu, reduction = "harmony", dims = 1:20)
neu <- FindClusters(neu, resolution = 0.8)

Idents(neu) <- neu$SCT_snn_res.0.8
neu <- RenameIdents(neu, c(
  "0" = "CXCL8_P",
  "1" = "CXCL8_P",
  "2" = "CXCL8_P",
  "3" = "CXCL8_P",
  "4" = "CXCL8_P",
  "5" = "CXCL8_N",
  "6" = "CXCL8_P",
  "7" = "CXCL8_N"
))
neu$neu_type <- Idents(neu)

# ---------------------------------------------------------------------------
# 7. Endothelial subclustering (KDR-positive and KDR-negative)
# ---------------------------------------------------------------------------
endo <- subset(pd.integrated, idents = "Endothelial")
endo <- RunPCA(endo, verbose = FALSE)
endo <- RunHarmony(
  endo,
  reduction = "pca",
  group.by.vars = "orig.ident",
  assay.use = "SCT",
  dims.use = 1:20,
  reduction.save = "harmony"
)
endo <- RunUMAP(endo, reduction = "harmony", dims = 1:20, reduction.name = "umap")
endo <- FindNeighbors(endo, reduction = "harmony", dims = 1:20)
endo <- FindClusters(endo, resolution = 0.8)

Idents(endo) <- endo$SCT_snn_res.0.8
endo <- RenameIdents(endo, c(
  "0" = "KDR_N",
  "1" = "KDR_N",
  "2" = "KDR_P",
  "3" = "KDR_P",
  "4" = "KDR_N",
  "5" = "KDR_P",
  "6" = "KDR_N",
  "7" = "KDR_P",
  "8" = "KDR_N",
  "9" = "KDR_N",
  "10" = "KDR_N",
  "11" = "KDR_P",
  "12" = "KDR_P",
  "13" = "KDR_N",
  "14" = "KDR_P"
))
endo$endo_type <- Idents(endo)

# ---------------------------------------------------------------------------
# 8. Assemble the fine-grained sub_type labels on the integrated object
# ---------------------------------------------------------------------------
pd.integrated$sub_type <- as.character(pd.integrated$cell_type)

mye_labels <- setNames(as.character(mye$mye_type), colnames(mye))
pd.integrated$sub_type[names(mye_labels)] <- mye_labels

neu_labels <- setNames(as.character(neu$neu_type), colnames(neu))
pd.integrated$sub_type[names(neu_labels)] <- ifelse(
  neu_labels == "CXCL8_P", "Neu_CXCL8_P", "Neu_CXCL8_N"
)

endo_labels <- setNames(as.character(endo$endo_type), colnames(endo))
pd.integrated$sub_type[names(endo_labels)] <- ifelse(
  endo_labels == "KDR_P", "Endo_KDR_P", "Endo_KDR_N"
)

# ---------------------------------------------------------------------------
# 9. Save results
# ---------------------------------------------------------------------------
saveRDS(pd.integrated, "results/scrnaseq_integrated.rds")

metadata <- data.frame(
  cell = colnames(pd.integrated),
  sample = pd.integrated$orig.ident,
  group = pd.integrated$pheno,
  cell_type = pd.integrated$cell_type,
  sub_type = pd.integrated$sub_type,
  stringsAsFactors = FALSE
)
write.csv(metadata, "results/scrnaseq_cell_metadata.csv", row.names = FALSE)

subtype_counts <- as.data.frame(table(metadata$sub_type, metadata$group))
colnames(subtype_counts) <- c("sub_type", "group", "n_cells")
write.csv(subtype_counts, "results/scrnaseq_subtype_counts.csv", row.names = FALSE)

cat("Cells retained:", ncol(pd.integrated), "\n")
print(table(pd.integrated$sub_type, pd.integrated$pheno))
