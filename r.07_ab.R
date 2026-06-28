rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output_dir <- file.path(ORIGINAL_DIR, "07_ab")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

fig6_dir <- file.path(output_dir, "Fig6_downstream")
if (!dir.exists(fig6_dir)) dir.create(fig6_dir, recursive = TRUE)

setwd(ORIGINAL_DIR)

library(future)
plan(multisession, workers = 20)
options(future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(dplyr)

cat("CellChat版本:", as.character(packageVersion("CellChat")), "\n")
cat("Seurat版本:", as.character(packageVersion("Seurat")), "\n")

seurat_obj <- readRDS(file.path("/GSE175817_Seurat_annotated.rds"))
cell_names <- colnames(seurat_obj)
seurat_obj $condition <- ifelse(grepl("_L_", cell_names), "Lesional", 
                                ifelse(grepl("_NL_", cell_names), "Non-lesional", "Unknown"))

run_cellchat_analysis <- function(seurat_subset, sample_name, output_dir) {
  
  if (packageVersion("Seurat") >= "5.0.0") {
    data.input <- GetAssayData(seurat_subset, assay = "RNA", layer = "data")
  } else {
    data.input <- GetAssayData(seurat_subset, assay = "RNA", slot = "data")
  }
  
  labels <- seurat_subset$celltype
  meta <- data.frame(
    labels = labels,
    samples = sample_name, 
    row.names = colnames(seurat_subset)
  )
  meta$labels  <- factor(meta$labels)
  meta$samples <- factor(meta$samples)
  
  cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
  
  cellchat@meta$labels  <- factor(cellchat@meta$labels)
  cellchat@meta$samples <- factor(cellchat@meta$samples)
  cellchat <- setIdent(cellchat, ident.use = "labels")
  
  data(CellChatDB.human)
  cellchat@DB <- CellChatDB.human
  
  cellchat <- subsetData(cellchat)
  
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  cat("LRsig is NULL?:", is.null(cellchat@LR$LRsig), "\n")
  cat("LRsig rows:", nrow(cellchat@LR$LRsig), "\n")
  if (!is.null(cellchat@LR$LRsig) && nrow(cellchat@LR$LRsig) > 0) {
    print(head(cellchat@LR$LRsig[, c("ligand", "receptor")]))
    lig <- unique(cellchat@LR$LRsig$ligand)
    rec <- unique(cellchat@LR$LRsig$receptor)
    cat("ligand matched:", sum(lig %in% rownames(cellchat@data.signaling)), "/", length(lig), "\n")
    cat("receptor matched:", sum(rec %in% rownames(cellchat@data.signaling)), "/", length(rec), "\n")
  }
  
  cellchat <- computeCommunProb(cellchat,
                                type = "truncatedMean",
                                trim = 0.1,
                                raw.use = TRUE,       
                                population.size = TRUE)
  
  
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  
  df.net <- subsetCommunication(cellchat)
  
  if (nrow(df.net) > 0) {
    df.net.filtered <- df.net[df.net$pval < 0.05, ]
    if ("prob" %in% colnames(df.net.filtered) && nrow(df.net.filtered) > 0) {
      df.net.filtered$log2mean <- log2(df.net.filtered$prob + 1)
      df.net.filtered <- df.net.filtered[df.net.filtered$log2mean >= 0.1, ]
    }
    cat(paste0("筛选后的配体-受体对数量: ", nrow(df.net.filtered), "\n"))
    
    
    write.csv(df.net.filtered, 
              file.path(output_dir, paste0("LR_pairs_filtered_", sample_name, ".csv")),
              row.names = FALSE)
  }
  
  
  cellchat <- computeCommunProbPathway(cellchat)
  
  cellchat <- aggregateNet(cellchat)
  
  
  p1 <- netVisual_bubble(cellchat, 
                         sources.use = levels(cellchat@idents), 
                         targets.use = levels(cellchat@idents),
                         remove.isolate = TRUE,
                         thresh = 0.05,
                         font.size = 8) +
    ggtitle(paste0(sample_name, " - Ligand-Receptor Interactions"))
  
  png(file.path(output_dir, paste0("Fig7A_LR_bubble_", sample_name, ".png")), 
      width = 14, height = 10, units = "in", res = 300)
  print(p1)
  dev.off()
  
  pdf(file.path(output_dir, paste0("Fig7A_LR_bubble_", sample_name, ".pdf")), 
      width = 14, height = 10)
  print(p1)
  dev.off()
  
  pathways.show <- cellchat@netP$pathways
  
  if (length(pathways.show) > 0) {
    n_show <- min(10, length(pathways.show))
    p2 <- netVisual_bubble(cellchat, 
                           sources.use = levels(cellchat@idents), 
                           targets.use = levels(cellchat@idents),
                           signaling = pathways.show[1:n_show],
                           remove.isolate = TRUE,
                           thresh = 0.05) +
      ggtitle(paste0(sample_name, " - Top Signaling Pathways"))
    
    png(file.path(output_dir, paste0("Fig7A_LR_bubble_by_pathway_", sample_name, ".png")), 
        width = 16, height = 12, units = "in", res = 300)
    print(p2)
    dev.off()
    
    pdf(file.path(output_dir, paste0("Fig7A_LR_bubble_by_pathway_", sample_name, ".pdf")), 
        width = 16, height = 12)
    print(p2)
    dev.off()
  }
  
  p3 <- netVisual_heatmap(cellchat, 
                          measure = "count",
                          color.heatmap = "Reds")
  
  png(file.path(output_dir, paste0("Fig7A_interaction_heatmap_", sample_name, ".png")), 
      width = 10, height = 8, units = "in", res = 300)
  print(p3)
  dev.off()
  
  pdf(file.path(output_dir, paste0("Fig7A_interaction_heatmap_", sample_name, ".pdf")), 
      width = 10, height = 8)
  print(p3)
  dev.off()
  
  png(file.path(output_dir, paste0("Fig7B_network_circle_", sample_name, ".png")), 
      width = 14, height = 7, units = "in", res = 300)
  par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
  netVisual_circle(cellchat@net$count, 
                   vertex.weight = as.numeric(table(cellchat@idents)), 
                   weight.scale = TRUE, 
                   label.edge = FALSE,
                   title.name = paste0(sample_name, " - Number of Interactions"))
  netVisual_circle(cellchat@net$weight, 
                   vertex.weight = as.numeric(table(cellchat@idents)), 
                   weight.scale = TRUE, 
                   label.edge = FALSE,
                   title.name = paste0(sample_name, " - Interaction Weights"))
  dev.off()
  
  pdf(file.path(output_dir, paste0("Fig7B_network_circle_", sample_name, ".pdf")), 
      width = 14, height = 7)
  par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
  netVisual_circle(cellchat@net$count, 
                   vertex.weight = as.numeric(table(cellchat@idents)), 
                   weight.scale = TRUE, 
                   label.edge = FALSE,
                   title.name = paste0(sample_name, " - Number of Interactions"))
  netVisual_circle(cellchat@net$weight, 
                   vertex.weight = as.numeric(table(cellchat@idents)), 
                   weight.scale = TRUE, 
                   label.edge = FALSE,
                   title.name = paste0(sample_name, " - Interaction Weights"))
  dev.off()
  
  n_celltypes <- length(levels(cellchat@idents))
  n_col <- 3
  n_row <- ceiling(n_celltypes / n_col)
  
  png(file.path(output_dir, paste0("Fig7B_network_by_celltype_", sample_name, ".png")), 
      width = 16, height = 12, units = "in", res = 300)
  par(mfrow = c(n_row, n_col), mar = c(1, 1, 2, 1))
  for (i in 1:n_celltypes) {
    mat <- cellchat@net$weight
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    netVisual_circle(mat2, 
                     vertex.weight = as.numeric(table(cellchat@idents)), 
                     weight.scale = TRUE, 
                     edge.weight.max = max(mat), 
                     title.name = levels(cellchat@idents)[i])
  }
  dev.off()
  
  pdf(file.path(output_dir, paste0("Fig7B_network_by_celltype_", sample_name, ".pdf")), 
      width = 16, height = 12)
  par(mfrow = c(n_row, n_col), mar = c(1, 1, 2, 1))
  for (i in 1:n_celltypes) {
    mat <- cellchat@net$weight
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    netVisual_circle(mat2, 
                     vertex.weight = as.numeric(table(cellchat@idents)), 
                     weight.scale = TRUE, 
                     edge.weight.max = max(mat), 
                     title.name = levels(cellchat@idents)[i])
  }
  dev.off()
  
  p4 <- netVisual_heatmap(cellchat, 
                          measure = "weight",
                          color.heatmap = "Blues")
  
  png(file.path(output_dir, paste0("Fig7B_weight_heatmap_", sample_name, ".png")), 
      width = 10, height = 8, units = "in", res = 300)
  print(p4)
  dev.off()
  
  pdf(file.path(output_dir, paste0("Fig7B_weight_heatmap_", sample_name, ".pdf")), 
      width = 10, height = 8)
  print(p4)
  dev.off()
  
  if (length(pathways.show) > 0) {
    png(file.path(output_dir, paste0("Fig7B_pathway_networks_", sample_name, ".png")), 
        width = 12, height = 10, units = "in", res = 300)
    par(mfrow = c(2, 2), mar = c(1, 1, 2, 1))
    for (i in 1:min(4, length(pathways.show))) {
      tryCatch({
        netVisual_aggregate(cellchat, 
                            signaling = pathways.show[i], 
                            layout = "circle",
                            vertex.label.cex = 0.7)
      }, error = function(e) {
        cat(paste0("无法绘制通路: ", pathways.show[i], "\n"))
      })
    }
    dev.off()
    
    pdf(file.path(output_dir, paste0("Fig7B_pathway_networks_", sample_name, ".pdf")), 
        width = 12, height = 10)
    par(mfrow = c(2, 2), mar = c(1, 1, 2, 1))
    for (i in 1:min(4, length(pathways.show))) {
      tryCatch({
        netVisual_aggregate(cellchat, 
                            signaling = pathways.show[i], 
                            layout = "circle",
                            vertex.label.cex = 0.7)
      }, error = function(e) {
        cat(paste0("无法绘制通路: ", pathways.show[i], "\n"))
      })
    }
    dev.off()
  }
  
  key_genes <- c("ITK", "SELE")
  
  df.net.all <- subsetCommunication(cellchat)
  
  if (nrow(df.net.all) > 0) {
    key_interactions <- df.net.all[grepl(paste(key_genes, collapse = "|"), 
                                         df.net.all$ligand, ignore.case = TRUE) | 
                                     grepl(paste(key_genes, collapse = "|"), 
                                           df.net.all$receptor, ignore.case = TRUE), ]
    
    if (nrow(key_interactions) > 0) {
      cat(paste0("\n涉及关键基因的相互作用数量: ", nrow(key_interactions), "\n"))
      print(key_interactions[, c("source", "target", "ligand", "receptor", "prob", "pval")])
      
      write.csv(key_interactions, 
                file.path(output_dir, paste0("Key_gene_interactions_", sample_name, ".csv")),
                row.names = FALSE)
    } else {
      cat("未发现涉及关键基因(ITK, SELE)的显著配体-受体相互作用\n")
    }
  }
  
  saveRDS(cellchat, file.path(output_dir, paste0("cellchat_", sample_name, ".rds")))
  
  write.csv(df.net.all, 
            file.path(output_dir, paste0("LR_pairs_all_", sample_name, ".csv")),
            row.names = FALSE)
  
  if (length(pathways.show) > 0) {
    write.csv(data.frame(pathway = pathways.show), 
              file.path(output_dir, paste0("signaling_pathways_", sample_name, ".csv")),
              row.names = FALSE)
  }
  
  cat(paste0("\n========== ", sample_name, " 分析完成 ==========\n"))
  
  return(cellchat)
}

seurat_L <- subset(seurat_obj, condition == "Lesional")
cat(paste0("\nLesional组(疾病)细胞数量: ", ncol(seurat_L), "\n"))

seurat_NL <- subset(seurat_obj, condition == "Non-lesional")
cat(paste0("Non-lesional组(对照)细胞数量: ", ncol(seurat_NL), "\n"))

cellchat_L <- run_cellchat_analysis(seurat_L, "Lesional", output_dir)
cellchat_NL <- run_cellchat_analysis(seurat_NL, "Non_Lesional", output_dir)

cellchat_list <- list(Disease = cellchat_disease, Control = cellchat_control)
cellchat_merged <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))

pdf(file.path(output_dir, "Comparison_interaction_count_strength.pdf"), 
    width = 10, height = 5)

p1 <- compareInteractions(cellchat_merged, show.legend = TRUE, group = c(1, 2))
p2 <- compareInteractions(cellchat_merged, show.legend = TRUE, group = c(1, 2), measure = "weight")

print(p1 + p2)
dev.off()

pdf(file.path(output_dir, "Comparison_differential_network.pdf"), 
    width = 14, height = 7)

par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, 
                          title.name = "Differential Number of Interactions")
netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, measure = "weight",
                          title.name = "Differential Interaction Strength")

dev.off()

pdf(file.path(output_dir, "Comparison_differential_heatmap.pdf"), 
    width = 12, height = 5)

p3 <- netVisual_heatmap(cellchat_merged)
p4 <- netVisual_heatmap(cellchat_merged, measure = "weight")

print(p3 + p4)
dev.off()

pdf(file.path(output_dir, "Comparison_signaling_pathways.pdf"), 
    width = 12, height = 8)

gg1 <- rankNet(cellchat_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE)
gg2 <- rankNet(cellchat_merged, mode = "comparison", stacked = FALSE, do.stat = TRUE)

print(gg1 + gg2)
dev.off()

pdf(file.path(output_dir, "Comparison_pathway_detail.pdf"), 
    width = 14, height = 10)

pathways_disease <- cellchat_disease@netP$pathways
pathways_control <- cellchat_control@netP$pathways
pathways_common <- intersect(pathways_disease, pathways_control)

if (length(pathways_common) > 0) {
  cat(paste0("共有信号通路数量: ", length(pathways_common), "\n"))
  
  par(mfrow = c(2, 2), mar = c(1, 1, 2, 1))
  for (i in 1:min(4, length(pathways_common))) {
    tryCatch({
      netVisual_aggregate(cellchat_L, signaling = pathways_common[i], 
                          layout = "circle", vertex.label.cex = 0.6)
      title(paste0(pathways_common[i], " - Lesional"), cex.main = 0.8)
    }, error = function(e) NULL)
  }
}
dev.off()


saveRDS(cellchat_merged, file.path(output_dir, "cellchat_merged_comparison.rds"))