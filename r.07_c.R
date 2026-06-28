rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output <- file.path(ORIGINAL_DIR, "07_c")

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(ORIGINAL_DIR)


library(Seurat)
library(monocle3)
library(ggplot2)
library(dplyr)
library(patchwork)
library(viridis)

seurat_obj <- readRDS(file.path(ORIGINAL_DIR, "GSE175817_Seurat_annotated.rds"))
seurat_obj <- JoinLayers(seurat_obj)


seurat_obj$condition <- ifelse(seurat_obj$orig.ident == "L", "Acne", "Control")

key_celltype <- "T_cell"
target_genes <- c("COTL1","RGS1","CYTIP","SRGN","GPR183 ")

cat("\n关键细胞类型:", key_celltype, "\n")
cat("目标基因:", paste(target_genes, collapse = ", "), "\n")


key_cells <- subset(seurat_obj, subset = celltype == key_celltype)
cat("关键细胞数量:", ncol(key_cells), "\n")


key_cells <- NormalizeData(key_cells)
key_cells <- FindVariableFeatures(key_cells, selection.method = "vst", nfeatures = 2000)
key_cells <- ScaleData(key_cells)
key_cells <- RunPCA(key_cells, npcs = 30)
key_cells <- FindNeighbors(key_cells, dims = 1:20)
key_cells <- FindClusters(key_cells, resolution = 0.5)
key_cells <- RunUMAP(key_cells, dims = 1:20)


expression_matrix <- GetAssayData(key_cells, layer = "counts", assay = "RNA")

cell_metadata <- key_cells@meta.data
cell_metadata$celltype_subcluster <- paste0(key_celltype, "_", key_cells$seurat_clusters)

gene_metadata <- data.frame(
  gene_short_name = rownames(expression_matrix),
  row.names = rownames(expression_matrix)
)


cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_metadata)

cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds, reduction_method = "UMAP")

cds <- cluster_cells(cds)
cds <- learn_graph(cds)

get_earliest_principal_node <- function(cds, condition_col = "condition", 
                                        root_condition = "Control") {
  
  pr_graph <- principal_graph(cds)[["UMAP"]]
  root_pr_nodes <- igraph::V(pr_graph)$name
  
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  
  cell_ids <- which(colData(cds)[[condition_col]] == root_condition)
  
  
  root_cells_vertex_idx <- closest_vertex[cell_ids, ]
  root_cells_in_node <- table(root_cells_vertex_idx)
  
  
  node_degrees <- igraph::degree(pr_graph)
  
  
  leaf_node_indices <- which(node_degrees == 1)
  
  
  if (length(leaf_node_indices) > 0) {
    leaf_counts <- root_cells_in_node[names(root_cells_in_node) %in% as.character(leaf_node_indices)]
    if (length(leaf_counts) > 0) {
      best_leaf_idx <- as.integer(names(which.max(leaf_counts)))
      return(root_pr_nodes[best_leaf_idx])
    }
  }
  
  best_idx <- as.integer(names(which.max(root_cells_in_node)))
  return(root_pr_nodes[best_idx])
}

root_node <- get_earliest_principal_node(cds, "condition", "Control")
cat("自动选择的根节点:", root_node, "\n")

pr_graph_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name
cat("Principal graph节点数量:", length(pr_graph_nodes), "\n")
cat("根节点是否有效:", root_node %in% pr_graph_nodes, "\n")

cds <- order_cells(cds, root_pr_nodes = root_node)

p1 <- plot_cells(cds,
                 color_cells_by = "celltype_subcluster",
                 label_groups_by_cluster = TRUE,
                 label_leaves = TRUE,
                 label_branch_points = TRUE,
                 graph_label_size = 3) +
  ggtitle(paste0(key_celltype, " Subtype Trajectory")) +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p2 <- plot_cells(cds,
                 color_cells_by = "pseudotime",
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE) +
  scale_color_viridis_c() +
  ggtitle("Pseudotime") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p3 <- plot_cells(cds,
                 color_cells_by = "condition",
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE) +
  ggtitle("Condition") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

combined_basic <- (p1 | p2) / (p3 | plot_spacer())

png(file.path(output, "Fig7C_trajectory_basic.png"), width = 14, height = 12, units = "in", res = 300)
print(combined_basic)
dev.off()
pdf(file.path(output, "Fig7C_trajectory_basic.pdf"), width = 14, height = 12)
print(combined_basic)
dev.off()

gene_plots <- list()

for (gene in target_genes) {
  
  if (gene %in% rownames(cds)) {
    p_gene <- plot_cells(cds,
                         genes = gene,
                         label_cell_groups = FALSE,
                         show_trajectory_graph = TRUE) +
      ggtitle(paste0(gene, " Expression")) +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
    
    gene_plots[[gene]] <- p_gene
    
    png(file.path(output, paste0("Fig7C_trajectory_", gene, ".png")), 
        width = 8, height = 6, units = "in", res = 300)
    print(p_gene)
    dev.off()
    
    cat("已生成:", gene, "表达图\n")
  } else {
    cat("警告: 基因", gene, "不在数据集中\n")
  }
}

if (length(gene_plots) == 4) {
  combined_genes <- (gene_plots[[1]] | gene_plots[[2]]) / 
    (gene_plots[[3]] | gene_plots[[4]])
  
  png(file.path(output, "Fig7C_trajectory_all_genes.png"), 
      width = 14, height = 12, units = "in", res = 300)
  print(combined_genes)
  dev.off()
  pdf(file.path(output, "Fig7C_trajectory_all_genes.pdf"), width = 14, height = 12)
  print(combined_genes)
  dev.off()
}

combined_all <- (p1 | p2 | p3) / 
  (gene_plots[[1]] | gene_plots[[2]] | plot_spacer()) /
  (gene_plots[[3]] | gene_plots[[4]] | plot_spacer())

png(file.path(output, "Fig7C_complete_trajectory.png"), 
    width = 18, height = 16, units = "in", res = 300)
print(combined_all)
dev.off()
pdf(file.path(output, "Fig7C_complete_trajectory.pdf"), width = 18, height = 16)
print(combined_all)
dev.off()


existing_genes <- target_genes[target_genes %in% rownames(cds)]

if (length(existing_genes) > 0) {
  
  cds_subset <- cds[rowData(cds)$gene_short_name %in% existing_genes, ]
  
  p_dynamics <- plot_genes_in_pseudotime(cds_subset,
                                         color_cells_by = "condition",
                                         min_expr = 0.5) +
    ggtitle("Gene Expression Along Pseudotime") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
  
  png(file.path(output, "Fig7C_gene_dynamics_pseudotime.png"), 
      width = 12, height = 8, units = "in", res = 300)
  print(p_dynamics)
  dev.off()
  pdf(file.path(output, "Fig7C_gene_dynamics_pseudotime.pdf"), width = 12, height = 8)
  print(p_dynamics)
  dev.off()
  
  cat("已生成基因动态表达图\n")
}

png(file.path(output, "Fig7C_trajectory_subtype.png"), width = 8, height = 6, units = "in", res = 300)
print(p1)
dev.off()

png(file.path(output, "Fig7C_trajectory_pseudotime.png"), width = 8, height = 6, units = "in", res = 300)
print(p2)
dev.off()

png(file.path(output, "Fig7C_trajectory_condition.png"), width = 8, height = 6, units = "in", res = 300)
print(p3)
dev.off()

saveRDS(cds, file.path(output, "monocle3_cds.rds"))

pseudotime_data <- data.frame(
  cell = colnames(cds),
  pseudotime = pseudotime(cds),
  condition = colData(cds)$condition,
  subcluster = colData(cds)$celltype_subcluster
)

print(pseudotime_data %>% 
        group_by(condition) %>% 
        summarise(
          mean_pseudotime = mean(pseudotime, na.rm = TRUE),
          median_pseudotime = median(pseudotime, na.rm = TRUE),
          sd_pseudotime = sd(pseudotime, na.rm = TRUE),
          n_cells = n()
        ))

print(pseudotime_data %>% 
        group_by(subcluster) %>% 
        summarise(
          mean_pseudotime = mean(pseudotime, na.rm = TRUE),
          median_pseudotime = median(pseudotime, na.rm = TRUE),
          n_cells = n()
        ) %>%
        arrange(mean_pseudotime))

write.csv(pseudotime_data, file.path(output, "pseudotime_data.csv"), row.names = FALSE)

if (file.exists(file.path(ORIGINAL_DIR, "07_c/monocle3_cds.rds"))) {
  cds <- readRDS(file.path(ORIGINAL_DIR, "07_c/monocle3_cds.rds"))
  cat("已加载保存的Monocle3对象\n")
} else {
  stop("请先运行原始拟时序分析代码生成monocle3_cds.rds")
}

key_celltype <- "T_cell"
target_genes <- c("COTL1","RGS1","CYTIP","SRGN","GPR183")

n_subclusters <- length(unique(colData(cds)$celltype_subcluster))
subcluster_colors <- colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(n_subclusters)
condition_colors <- c("Acne" = "#E41A1C", "Control" = "#377EB8")


p_I1 <- plot_cells(cds,
                   color_cells_by = "celltype_subcluster",
                   label_groups_by_cluster = FALSE,
                   label_leaves = FALSE,
                   label_branch_points = FALSE,
                   cell_size = 0.8,
                   trajectory_graph_color = "grey40",
                   trajectory_graph_segment_size = 0.8) +
  theme_classic() +
  theme(legend.position = "right",
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 8),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 10)) +
  labs(color = "Subcluster")

p_I2 <- plot_cells(cds,
                   color_cells_by = "pseudotime",
                   label_cell_groups = FALSE,
                   label_leaves = FALSE,
                   label_branch_points = FALSE,
                   cell_size = 0.8,
                   trajectory_graph_color = "grey40",
                   trajectory_graph_segment_size = 0.8) +
  scale_color_viridis_c(option = "C", name = "Pseudotime") +  
  theme_classic() +
  theme(legend.position = "right",
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 10))

p_I3 <- plot_cells(cds,
                   color_cells_by = "condition",
                   label_cell_groups = FALSE,
                   label_leaves = FALSE,
                   label_branch_points = FALSE,
                   cell_size = 0.8,
                   trajectory_graph_color = "grey40",
                   trajectory_graph_segment_size = 0.8) +
  scale_color_manual(values = condition_colors) +
  theme_classic() +
  theme(legend.position = "right",
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 10)) +
  labs(color = "Condition")

p_I4 <- plot_cells(cds,
                   color_cells_by = "seurat_clusters",
                   label_cell_groups = FALSE,
                   label_leaves = FALSE,
                   label_branch_points = FALSE,
                   cell_size = 0.8,
                   trajectory_graph_color = "grey40",
                   trajectory_graph_segment_size = 0.8) +
  theme_classic() +
  theme(legend.position = "right",
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 10)) +
  labs(color = "Cluster")

fig_panels <- list(p_I1, p_I2, p_I3, p_I4)
fig_labels <- c("I-1", "I-2", "I-3", "I-4")
fig_subtitles <- c("Subcluster", "Pseudotime", "Condition", "Seurat Clusters")

for (i in seq_along(fig_panels)) {
  p_single <- fig_panels[[i]] +
    plot_annotation(tag_levels = list(c(fig_labels[i])),
                    title = fig_subtitles[i]) &
    theme(plot.tag  = element_text(size = 16, face = "bold"),
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  
  ggsave(file.path(output, paste0("Fig_", fig_labels[i], "_trajectory.png")),
         p_single, width = 7, height = 6, dpi = 300)
  ggsave(file.path(output, paste0("Fig_", fig_labels[i], "_trajectory.pdf")),
         p_single, width = 7, height = 6)
  
  cat("已保存: Fig_", fig_labels[i], "\n", sep = "")
}
cat("图I已保存\n")