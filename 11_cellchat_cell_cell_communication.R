# 11_cellchat_cell_cell_communication.R
# CellChat analysis of intercellular communication in healthy and
# periodontitis gingival tissues, with comparison of the two conditions.
#
# Required input file:
#   results/scrnaseq_integrated.rds   (from script 08)
#
# Output files:
#   results/cellchat_Healthy_LR.csv
#   results/cellchat_PD_LR.csv
#   results/cellchat_Healthy.rds
#   results/cellchat_PD.rds
#   results/cellchat_merged.rds
#   results/cellchat_PD_upregulated_LR.csv
#   results/cellchat_differential_interaction_weight.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
})

dir.create("results", showWarnings = FALSE)

pd.integrated <- readRDS("results/scrnaseq_integrated.rds")
pd.integrated$sub_type <- as.character(pd.integrated$sub_type)

# Cells labelled "Others" are excluded from communication analysis
pd.integrated.clean <- subset(
  pd.integrated,
  cells = colnames(pd.integrated)[pd.integrated$sub_type != "Others"]
)

groups <- c("Healthy", "PD")

object.list <- lapply(setNames(groups, groups), function(g) {
  seu <- subset(pd.integrated.clean, cells = colnames(pd.integrated.clean)[pd.integrated.clean$pheno == g])

  cc <- createCellChat(
    object = GetAssayData(seu, assay = "SCT", layer = "data"),
    meta = seu@meta.data,
    group.by = "sub_type"
  )

  # Secreted signalling interactions
  cc@DB <- subsetDB(CellChatDB.human, search = "Secreted Signaling")

  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- projectData(cc, PPI.human)

  # Infer communication probability and filter interactions
  cc <- computeCommunProb(cc, raw.use = FALSE, population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")

  df.net <- subsetCommunication(cc)
  write.csv(df.net, paste0("results/cellchat_", g, "_LR.csv"), row.names = FALSE)
  saveRDS(cc, paste0("results/cellchat_", g, ".rds"))

  cc
})

cellchat <- mergeCellChat(object.list, add.names = names(object.list))
saveRDS(cellchat, "results/cellchat_merged.rds")

# Differential analysis: ligand-receptor interactions enriched in PD
cellchat <- identifyOverExpressedGenes(
  cellchat,
  group.dataset = "datasets",
  pos.dataset = "PD",
  features.name = "PD",
  only.pos = FALSE,
  thresh.pc = 0.1,
  thresh.fc = 0.1,
  thresh.p = 1
)
net <- netMappingDEG(cellchat, features.name = "PD")
net.up <- subsetCommunication(
  cellchat,
  net = net,
  datasets = "PD",
  ligand.logFC = 0.2,
  receptor.logFC = 0.2
)
write.csv(
  net.up,
  "results/cellchat_PD_upregulated_LR.csv",
  row.names = FALSE
)

# Differential interaction strength (PD minus Healthy)
net.healthy <- as.matrix(cellchat@net[[1]][["weight"]])
net.pd <- as.matrix(cellchat@net[[2]][["weight"]])
net.diff <- net.pd - net.healthy
write.csv(
  as.data.frame(net.diff),
  "results/cellchat_differential_interaction_weight.csv",
  row.names = TRUE
)
