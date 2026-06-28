rm(list = ls()); gc()

ORIGINAL_DIR <- ""
OUTDIR <- file.path(ORIGINAL_DIR, "07_f")

if (!dir.exists(OUTDIR)) {
  dir.create(OUTDIR, recursive = TRUE)
}

setwd(ORIGINAL_DIR)
library(Seurat)
library(scMetabolism)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)


seurat_obj <- readRDS(file.path(ORIGINAL_DIR, "GSE175817_Seurat_annotated.rds"))

DefaultAssay(seurat_obj) <- "RNA"

key_celltypes <- c("T_cell")
available_celltypes <- key_celltypes[key_celltypes %in% unique(seurat_obj$celltype)]
cat("可用的关键细胞类型:", paste(available_celltypes, collapse = ", "), "\n")

seurat_subset <- subset(seurat_obj, subset = celltype %in% available_celltypes)
cat("关键细胞总数:", ncol(seurat_subset), "\n")

cat("Seurat版本:", as.character(packageVersion("Seurat")), "\n")
cat("RNA Assay类型:", class(seurat_subset[["RNA"]]), "\n")

if (inherits(seurat_subset[["RNA"]], "Assay5")) {
  cat("检测到Assay5格式，正在转换...\n")
  
  counts_mat <- GetAssayData(seurat_subset, assay = "RNA", layer = "counts")
  data_mat <- GetAssayData(seurat_subset, assay = "RNA", layer = "data")

  if (is.null(counts_mat) || length(counts_mat) == 0) {
    cat("counts层为空，使用data层作为counts...\n")
    counts_mat <- data_mat
  }
  
  new_assay <- CreateAssayObject(counts = counts_mat)
  
 
  if (!is.null(data_mat) && length(data_mat) > 0) {
    new_assay <- SetAssayData(new_assay, slot = "data", new.data = data_mat)
  }
  
  seurat_subset[["RNA"]] <- new_assay
  DefaultAssay(seurat_subset) <- "RNA"
  
  cat("Assay转换完成！\n")
}

cat("转换后RNA Assay类型:", class(seurat_subset[["RNA"]]), "\n")

seurat_metabolism <- sc.metabolism.Seurat(
  obj = seurat_subset,
  method = "AUCell",
  imputation = FALSE,
  ncores = 4,
  metabolism.type = "KEGG"
)

metabolism_matrix <- as.matrix(seurat_metabolism[["METABOLISM"]]$score)
cat("代谢通路数量:", nrow(metabolism_matrix), "\n")

Idents(seurat_metabolism) <- seurat_metabolism$celltype
cell_types <- seurat_metabolism$celltype

available_celltypes <- c("T_cell")

avg_metabolism <- sapply(available_celltypes, function(ct) {
  cells <- which(cell_types == ct)
  rowMeans(metabolism_matrix[, cells, drop = FALSE])
})

avg_metabolism_df <- as.data.frame(avg_metabolism)
head(avg_metabolism_df)

avg_metabolism <- as.matrix(avg_metabolism)
if (is.null(ncol(avg_metabolism)) || ncol(avg_metabolism) == 1) {
  colnames(avg_metabolism) <- available_celltypes[1]
}


pathway_var <- apply(avg_metabolism, 1, var, na.rm = TRUE)
pathway_var[is.na(pathway_var)] <- 0  

if (all(pathway_var == 0, na.rm = TRUE)) {
  pathway_mean <- rowMeans(avg_metabolism, na.rm = TRUE)
  top_pathways <- names(sort(pathway_mean, decreasing = TRUE))[1:min(30, nrow(avg_metabolism))]
} else {
  top_pathways <- names(sort(pathway_var, decreasing = TRUE))[1:min(30, length(pathway_var))]
}

top_pathways <- top_pathways[!is.na(top_pathways) & top_pathways %in% rownames(avg_metabolism)]

plot_data <- avg_metabolism[top_pathways, , drop = FALSE]
cat("绑图数据维度:", dim(plot_data), "\n")
print(head(plot_data))

cat("NA数量:", sum(is.na(plot_data)), "\n")

plot_data <- plot_data[rowSums(!is.na(plot_data)) > 0, , drop = FALSE]
cat("清理后维度:", dim(plot_data), "\n")

if (nrow(plot_data) >= 2) {
  p <- pheatmap(
    plot_data,
    scale = "none",
    clustering_method = "ward.D2",
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    fontsize_row = 8,
    fontsize_col = 12,
    main = "Metabolic Pathway Activity in T Cells",
    angle_col = 45,
    cluster_cols = FALSE
  )

  ggsave(file.path(OUTDIR, "Fig7F_Metabolism_heatmap.png"), p, width = 10, height = 8, dpi = 300)
  ggsave(file.path(OUTDIR, "Fig7F_Metabolism_heatmap.pdf"), p, width = 10, height = 8)
  cat("图片已保存\n")
} else {
  cat("警告: 有效通路数量不足，无法绑制热图\n")
}

pathways_of_interest <- c(
  "Glycolysis / Gluconeogenesis",
  "Oxidative phosphorylation", 
  "Fatty acid metabolism",
  "Glutathione metabolism",
  "Citrate cycle (TCA cycle)",
  "Pentose phosphate pathway"
)

pathways_available <- pathways_of_interest[pathways_of_interest %in% rownames(metabolism_matrix)]

if (length(pathways_available) > 0) {
  plot_data <- data.frame()
  
  for (pathway in pathways_available) {
    temp_df <- data.frame(
      Pathway = pathway,
      Activity = as.numeric(metabolism_matrix[pathway, ]),
      CellType = seurat_metabolism$celltype
    )
    plot_data <- rbind(plot_data, temp_df)
  }
  
  p_boxplot <- ggplot(plot_data, aes(x = CellType, y = Activity, fill = CellType)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
    facet_wrap(~ Pathway, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = c("T_cell" = "#E74C3C", "Macrophage" = "#3498DB", "DC" = "#2ECC71")) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(size = 10, face = "bold"),
      legend.position = "bottom"
    ) +
    labs(
      title = "Metabolic Pathway Activity Comparison",
      x = "Cell Type",
      y = "AUCell Activity Score",
      fill = "Cell Type"
    )
  
  ggsave(file.path(OUTDIR, "Fig7G_Metabolism_boxplot.pdf"), p_boxplot, width = 12, height = 10)
  ggsave(file.path(OUTDIR, "Fig7G_Metabolism_boxplot.png"), p_boxplot, width = 12, height = 10, dpi = 300)
}