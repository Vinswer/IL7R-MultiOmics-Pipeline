rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output <- file.path(ORIGINAL_DIR, "03_single_annotated")

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(ORIGINAL_DIR)

library(future)
plan(multisession, workers = 20)
options(future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(SingleR)
library(celldex)
library(pheatmap)
library(RColorBrewer)
library(scTenifoldKnk)
library(SingleCellExperiment)

scRNA <- readRDS(file.path(ORIGINAL_DIR, "02_single_cell/GSE175817_Seurat_clustered.rds"))
print(table(scRNA$condition))
print(table(scRNA$condition, scRNA$sample))
scRNA <- JoinLayers(scRNA)
all_markers <- FindAllMarkers(scRNA, 
                              only.pos = TRUE,
                              min.pct = 0.25, 
                              logfc.threshold = 0.25,
                              test.use = "roc")  

write.csv(all_markers, file = file.path(output, "all_cluster_markers.csv"), row.names = FALSE)

top10_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)

write.csv(top10_markers, file = file.path(output, "top10_markers_per_cluster.csv"), row.names = FALSE)

ref <- celldex::HumanPrimaryCellAtlasData()

scRNA <- JoinLayers(scRNA)
sce <- as.SingleCellExperiment(scRNA)

singler_results <- SingleR(test = sce, 
                           ref = ref, 
                           labels = ref$label.main,
                           clusters = Idents(scRNA))

write.csv(singler_results, file.path(output, "SingleR_results.csv"), row.names = FALSE)

skin_markers <- list(
  "Keratinocyte" = c("KRT1", "KRT10", "KRT14", "KRT5", "KRTDAP", "FLG"),
  "Keratinocyte_KRT16" = c("KRT16", "KRT6", "KRT17"),
  "Fibroblast" = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  "Endothelial" = c("PECAM1", "VWF", "CDH5", "CLDN5", "SELE", "CD34"),
  "Macrophage" = c("CD68", "CD163", "MRC1", "MSR1"),
  "TREM2_Macrophage" = c("TREM2", "APOE", "GRN", "SORT1"),
  "Monocyte" = c("CD14", "LYZ", "S100A8", "S100A9", "FCGR3A"),
  "T_cell" = c("CD3D", "CD3E", "CD3G", "IL7R"),
  "CD4_T" = c("CD4", "IL7R", "CCR7", "LEF1"),
  "CD8_T" = c("CD8A", "CD8B", "GZMK", "GZMA"),
  "Tissue_stem" = c("SOX2", "LGR5", "CD34", "KRT15"),
  "DC" = c("CD1C", "FCER1A", "CLEC10A", "CD1A"),
  "Mast_cell" = c("TPSAB1", "TPSB2", "CPA3", "KIT"),
  "NK" = c("GNLY", "NKG7", "KLRD1"),
  "B_cell" = c("CD19", "MS4A1", "CD79A"),
  "Melanocyte" = c("PMEL", "MLANA", "DCT"),
  "Sebocyte" = c("MGST1", "AWAT2", "FASN"),
  "Smooth_muscle" = c("ACTA2", "TAGLN", "MYH11"),
  "Epithelial" = c("EPCAM", "KRT8", "KRT18")
)


key_markers_check <- c(
  "TREM2", "APOE", "GRN", "KRT16", "KRT17", "KRT6",
  "KRT5", "KRT14", "KRT1", "KRT10", "IL7R", "CD3D", 
  "CD4", "CD8A", "CD68", "CD163", "CD14", "PECAM1", 
  "VWF", "COL1A1", "DCN", "LGR5", "KRT15", "SOX9",
  "TPSAB1", "KIT", "EPCAM"
)
key_markers_check <- key_markers_check[key_markers_check %in% rownames(scRNA)]

avg_expr <- AverageExpression(scRNA, features = key_markers_check, group.by = "seurat_clusters")
avg_expr_df <- as.data.frame(avg_expr$RNA)
write.csv(avg_expr_df, file.path(output, "avg_expression_key_markers.csv"))

singler_labels <- singler_results$labels
seurat_cluster_ids <- as.character(0:(length(singler_labels)-1))
names(singler_labels) <- seurat_cluster_ids

singler_mapping <- c(
  "DC" = "DC",
  "Endothelial_cells" = "Endothelial",
  "Epithelial_cells" = "Epithelial",
  "Fibroblasts" = "Fibroblast",
  "Keratinocytes" = "Keratinocyte",
  "Macrophage" = "Macrophage",
  "Monocyte" = "Monocyte",
  "T_cells" = "T_cell",
  "Tissue_stem_cells" = "Tissue_stem"
)

annotation_map <- sapply(seurat_cluster_ids, function(cid) {
  singler_label <- singler_labels[cid]
  
  if (cid %in% colnames(avg_expr_df)) {
    cluster_expr <- avg_expr_df[, cid]
    names(cluster_expr) <- rownames(avg_expr_df)
  } else {
    cluster_expr <- setNames(rep(0, nrow(avg_expr_df)), rownames(avg_expr_df))
  }
  if ("TREM2" %in% names(cluster_expr) && !is.na(cluster_expr["TREM2"]) &&
      cluster_expr["TREM2"] > 0.3 && singler_label == "Macrophage") {
    return("TREM2_Macrophage")
  }
  
  if ("KRT16" %in% names(cluster_expr) && !is.na(cluster_expr["KRT16"]) &&
      cluster_expr["KRT16"] > 1.0 && singler_label == "Keratinocytes") {
    return("Keratinocyte_KRT16")
  }
  
  if ("IL7R" %in% names(cluster_expr) && "CD3D" %in% names(cluster_expr)) {
    il7r_val <- ifelse(is.na(cluster_expr["IL7R"]), 0, cluster_expr["IL7R"])
    cd3d_val <- ifelse(is.na(cluster_expr["CD3D"]), 0, cluster_expr["CD3D"])
    if (il7r_val > 0.3 && cd3d_val > 0.3 && singler_label == "T_cells") {
      return("T_cell_IL7R+")
    }
  }
  
  if ("TPSAB1" %in% names(cluster_expr) && !is.na(cluster_expr["TPSAB1"]) &&
      cluster_expr["TPSAB1"] > 1.0) {
    return("Mast_cell")
  }
  
  if (singler_label %in% names(singler_mapping)) {
    return(singler_mapping[singler_label])
  }
  return(singler_label)
})

names(annotation_map) <- seurat_cluster_ids

annotation_df <- data.frame(
  Cluster = seurat_cluster_ids,
  SingleR = singler_labels,
  Final_Annotation = as.character(annotation_map)
)
print(annotation_df)
write.csv(annotation_df, file.path(output, "cluster_celltype_annotation.csv"), row.names = FALSE)

cell_clusters <- as.character(Idents(scRNA))
cell_types <- annotation_map[cell_clusters]

cat("NA数量：", sum(is.na(cell_types)), "\n")

scRNA$celltype <- as.character(cell_types)
cat("\n细胞类型分布：\n")
print(table(scRNA$celltype))

n_celltypes <- length(unique(scRNA$celltype))
celltype_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_celltypes)

Fig3A <- DimPlot(scRNA, reduction = "umap", group.by = "celltype",
                 label = TRUE, label.size = 3, repel = TRUE, pt.size = 0.3) +
  scale_color_manual(values = celltype_colors) +
  ggtitle("Cell Type Annotation")
ggsave(file.path(output, "01_celltype_UMAP.png"), Fig3A, width = 10, height = 8, dpi = 300)
ggsave(file.path(output, "01_celltype_UMAP.pdf"), Fig3A, width = 10, height = 8, dpi = 300)

celltype_by_condition <- table(scRNA$celltype, scRNA$condition)
celltype_prop <- prop.table(celltype_by_condition, margin = 2) * 100
write.csv(as.data.frame.matrix(celltype_prop), file.path(output, "celltype_proportion_by_condition.csv"))

celltype_df <- as.data.frame(table(scRNA$celltype, scRNA$condition))
colnames(celltype_df) <- c("Celltype", "Condition", "Count")

Fig_celltype_bar <- ggplot(celltype_df, aes(x = Condition, y = Count, fill = Celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  ggtitle("Cell Type Proportion by Condition")
ggsave(file.path(output, "01_celltype_proportion_bar.png"), Fig_celltype_bar, width = 8, height = 6, dpi = 300)
ggsave(file.path(output, "01_celltype_proportion_bar.pdf"), Fig_celltype_bar, width = 8, height = 6)

marker_genes_for_plot <- c("KRT1", "KRT14", "KRT16", "COL1A1", "DCN", "PECAM1", 
                           "VWF", "CD3D", "IL7R", "CD4", "CD8A", "CD68", "CD163", 
                           "TREM2", "CD14", "LYZ", "TPSAB1", "LGR5", "KRT15")
marker_genes_for_plot <- marker_genes_for_plot[marker_genes_for_plot %in% rownames(scRNA)]

Fig3B <- DotPlot(scRNA, features = marker_genes_for_plot, group.by = "celltype", dot.scale = 6) +
  RotatedAxis() +
  scale_color_gradientn(colours = c("lightgrey", "blue", "red")) +
  ggtitle("Marker Gene Expression")
ggsave(file.path(output, "02_marker_dotplot.png"), Fig3B, width = 12, height = 6, dpi = 300)
ggsave(file.path(output, "02_marker_dotplot.pdf"), Fig3B, width = 12, height = 6, dpi = 300)

Fig3B_split <- DotPlot(scRNA, features = marker_genes_for_plot, group.by = "celltype", 
                       split.by = "condition", dot.scale = 5) +
  RotatedAxis() +
  scale_color_gradientn(colours = c("lightgrey", "blue", "red")) +
  ggtitle("Marker Expression: Lesional vs Non-lesional")
ggsave(file.path(output, "02_marker_dotplot_by_condition.png"), Fig3B_split, width = 16, height = 8, dpi = 300)
ggsave(file.path(output, "02_marker_dotplot_by_condition.pdf"), Fig3B_split, width = 16, height = 8)

if ("IL7R" %in% rownames(scRNA)) {
  
  il7r_expr <- FetchData(scRNA, vars = c("IL7R", "celltype", "condition")) %>%
    mutate(celltype = as.factor(celltype))
  
  il7r_stats <- il7r_expr %>%
    group_by(celltype) %>%
    summarise(
      mean_expr = mean(IL7R, na.rm = TRUE),
      median_expr = median(IL7R, na.rm = TRUE),
      pct_expressing = sum(IL7R > 0, na.rm = TRUE) / n() * 100,
      n_cells = n(),
      .groups = "drop"
    ) %>%
    arrange(desc(mean_expr))
  
  write.csv(il7r_stats, file.path(output, "IL7R_expression_by_celltype.csv"), row.names = FALSE)
  print(il7r_stats)
  
  key_celltype <- as.character(il7r_stats$celltype[1])
  cat("\nIL7R高表达细胞类型：", key_celltype, "\n")

  il7r_stats_by_condition <- il7r_expr %>%
    group_by(celltype, condition) %>%
    summarise(
      mean_expr = mean(IL7R, na.rm = TRUE),
      median_expr = median(IL7R, na.rm = TRUE),
      pct_expressing = sum(IL7R > 0, na.rm = TRUE) / n() * 100,
      n_cells = n(),
      .groups = "drop"
    ) %>%
    arrange(celltype, condition)
  
  write.csv(il7r_stats_by_condition, file.path(output, "IL7R_expression_by_celltype_condition.csv"), row.names = FALSE)
  
  il7r_diff_test <- il7r_expr %>%
    group_by(celltype) %>%
    summarise(
      p_value = wilcox.test(IL7R[condition == "Lesional"], 
                            IL7R[condition == "Non-lesional"])$p.value,
      mean_lesional = mean(IL7R[condition == "Lesional"]),
      mean_nonlesional = mean(IL7R[condition == "Non-lesional"]),
      log2FC = log2((mean_lesional + 0.01) / (mean_nonlesional + 0.01)),
      .groups = "drop"
    ) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    arrange(p_adj)
  
  write.csv(il7r_diff_test, file.path(output, "IL7R_Lesional_vs_Nonlesional_test.csv"), row.names = FALSE)

  kw <- kruskal.test(IL7R ~ celltype, data = il7r_expr)
  cat("\nKruskal-Wallis overall test p-value:", kw$p.value, "\n")

  pw <- pairwise.wilcox.test(
    x = il7r_expr$IL7R,
    g = il7r_expr$celltype,
    p.adjust.method = "BH",
    exact = FALSE
  )
  
  pw_df <- as.data.frame(as.table(pw$p.value)) %>%
    filter(!is.na(Freq)) %>%
    rename(group1 = Var1, group2 = Var2, p_adj = Freq) %>%
    arrange(p_adj)
  
  write.csv(
    data.frame(test = "Kruskal-Wallis", p_value = kw$p.value),
    file.path(output, "IL7R_KruskalWallis_pvalue.csv"),
    row.names = FALSE
  )
  write.csv(pw_df, file.path(output, "IL7R_pairwise_wilcoxon_BH.csv"), row.names = FALSE)
  
  sig_pairs <- pw_df %>% filter(p_adj < 0.05)
  cat("\nPairwise Wilcoxon (BH)显著差异对数（p_adj < 0.05）：", nrow(sig_pairs), "\n")
  if (nrow(sig_pairs) > 0) print(sig_pairs)
  
} else {
  cat("IL7R not found in scRNA.\n")
}


scRNA <- readRDS(file.path(ORIGINAL_DIR, "03_single_annotated/GSE175817_Seurat_annotated.rds"))
cell_names <- colnames(scRNA)
scRNA$condition <- ifelse(grepl("_L_", cell_names), "Lesional", 
                          ifelse(grepl("_NL_", cell_names), "Non-lesional", "Unknown"))

cat("condition分布：\n")
print(table(scRNA$condition))

cat("\ncelltype x condition：\n")
print(table(scRNA$celltype, scRNA$condition))

saveRDS(scRNA, file.path(output, "GSE175817_Seurat_annotated.rds"))

key_celltypes <- c("T_cell")
conditions <- c("Lesional", "Non-lesional")

all_knk_results <- list()

for (ct in key_celltypes) {
  for (cond in conditions) {
    
    cells_subset <- colnames(scRNA)[scRNA$celltype == ct & scRNA$condition == cond]
    expr_matrix_sub <- as.matrix(GetAssayData(scRNA, slot = "counts")[, cells_subset])
    storage.mode(expr_matrix_sub) <- "double"

    gene_expr <- rowMeans(expr_matrix_sub != 0)
    expr_matrix_sub <- expr_matrix_sub[gene_expr >= 0.05, ]
    
    if (!"IL7R" %in% rownames(expr_matrix_sub)) {
      cat("IL7R被过滤掉了，跳过\n")
      next
    }
    
    cat("矩阵维度:", dim(expr_matrix_sub), "\n")
    
    result_name <- paste0(ct, "_", cond)
    
    tryCatch({
      knk_result <- scTenifoldKnk(
        countMatrix = expr_matrix_sub,
        gKO = "IL7R",
        qc = FALSE,
        nc_nComp = 5,
        nCores = 1
      )
      
      saveRDS(knk_result, file.path(output, paste0("scTenifoldKnk_", result_name, "_result.rds")))
      
      deg_genes <- knk_result$diffRegulation
      deg_genes <- deg_genes[order(deg_genes$p.adj), ]
      deg_genes$celltype <- ct
      deg_genes$condition <- cond
      
      write.csv(deg_genes, 
                file.path(output, paste0("scTenifoldKnk_IL7R_", result_name, "_genes.csv")), 
                row.names = FALSE)
      
      all_knk_results[[result_name]] <- deg_genes
      cat("成功! 显著基因数:", sum(deg_genes$p.adj < 0.05), "\n")
      
    }, error = function(e) {
      cat("失败:", conditionMessage(e), "\n")
    })
  }
}

cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat(">>> 汇总分析结果\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

if (length(all_knk_results) > 0) {
  combined_results <- bind_rows(all_knk_results)
  write.csv(combined_results, 
            file.path(output, "scTenifoldKnk_IL7R_KO_all_celltypes.csv"), 
            row.names = FALSE)
  
  summary_stats <- combined_results %>%
    group_by(celltype) %>%
    summarise(
      total_genes = n(),
      sig_genes_005 = sum(p.adj < 0.05),
      sig_genes_001 = sum(p.adj < 0.01),
      top_gene = gene[which.min(p.adj)],
      top_gene_padj = min(p.adj)
    )
  
  print(summary_stats)
  write.csv(summary_stats, 
            file.path(output, "scTenifoldKnk_summary_by_celltype.csv"), 
            row.names = FALSE)
  
  sig_by_celltype <- lapply(all_knk_results, function(x) {
    x %>% filter(p.adj < 0.05) %>% pull(gene)
  })
  
  if (length(sig_by_celltype) >= 2) {
    common_genes <- Reduce(intersect, sig_by_celltype)
    cat("\n三种关键细胞共有的显著调控基因数:", length(common_genes), "\n")
    
    if (length(common_genes) > 0) {
      cat("共有基因:", paste(head(common_genes, 20), collapse = ", "), "\n")
      write.csv(data.frame(gene = common_genes), 
                file.path(output, "scTenifoldKnk_common_sig_genes.csv"), 
                row.names = FALSE)
    }
  }
}
saveRDS(scRNA, file.path(output, "GSE175817_Seurat_annotated.rds"))