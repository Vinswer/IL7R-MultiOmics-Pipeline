log_file <- "cellchat_run.log"
sink(log_file, append = TRUE, split = TRUE)

cat("Start time:", as.character(Sys.time()), "\n")

ORIGINAL_DIR <- ""

input_rds <- "03_single_annotated/GSE175817_Seurat_annotated.rds"
output_dir <- "07_hk"

set.seed(123)

library(Seurat)
library(scran)
library(SingleCellExperiment)
library(ReactomeGSA)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(RColorBrewer)
library(viridis)
library(scales)
library(reshape2)
library(cowplot)



celltype_column_manual <- "celltype"

seurat_obj <- readRDS(input_rds)

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

cat("Data overview:\n")
print(seurat_obj)


cat("\nAvailable metadata columns:\n")
print(colnames(seurat_obj@meta.data))

if (!is.null(celltype_column_manual)) {
  celltype_column <- celltype_column_manual
  if (!celltype_column %in% colnames(seurat_obj@meta.data)) {
    stop(paste("指定的细胞类型列", celltype_column, "不存在于metadata中!"))
  }
} else {
  possible_celltype_cols <- c("cell_type", "celltype", "CellType", "cell_annotation", 
                              "annotation", "cell.type", "Cell_Type", "Cell_type",
                              "predicted.celltype", "SingleR_labels", "scType_labels")
  celltype_column <- NULL
  for (col in possible_celltype_cols) {
    if (col %in% colnames(seurat_obj@meta.data)) {
      celltype_column <- col
      break
    }
  }
  
  if (is.null(celltype_column)) {
    cat("未自动检测到细胞类型列!\n")
    cat("请在脚本开头设置 celltype_column_manual 变量\n")
    cat("可用的metadata列:\n")
    print(colnames(seurat_obj@meta.data))
    stop("请手动指定细胞类型列名")
  }
}

cat("\n使用的细胞类型列:", celltype_column, "\n")
cat("\nCell types in data:\n")
print(table(seurat_obj@meta.data[[celltype_column]]))

sce <- as.SingleCellExperiment(seurat_obj)

hs.pairs <- readRDS(system.file("exdata", "human_cycle_markers.rds", package = "scran"))

if (is.null(hs.pairs) || length(hs.pairs) == 0) {
  
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  
  seurat_obj <- CellCycleScoring(seurat_obj, 
                                 s.features = s.genes, 
                                 g2m.features = g2m.genes,
                                 set.ident = FALSE)

  cell_cycle_scores <- data.frame(
    cell = colnames(seurat_obj),
    S.Score = seurat_obj$S.Score,
    G2M.Score = seurat_obj$G2M.Score,
    G1.Score = -1 * (seurat_obj$S.Score + seurat_obj$G2M.Score),  
    Phase = seurat_obj$Phase,
    stringsAsFactors = FALSE
  )

  cell_cycle_scores$G1.Score <- scales::rescale(cell_cycle_scores$G1.Score, to = c(0, 1))
  
} else {
 
  if (!"logcounts" %in% assayNames(sce)) {
    logcounts(sce) <- as.matrix(GetAssayData(seurat_obj, slot = "data"))
  }
  
  cc_results <- cyclone(sce, pairs = hs.pairs)
  
  cell_cycle_scores <- data.frame(
    cell = colnames(sce),
    G1.Score = cc_results$scores$G1,
    S.Score = cc_results$scores$S,
    G2M.Score = cc_results$scores$G2M,
    Phase = cc_results$phases,
    stringsAsFactors = FALSE
  )
}

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

seurat_obj <- CellCycleScoring(seurat_obj, 
                               s.features = s.genes, 
                               g2m.features = g2m.genes,
                               set.ident = FALSE)

seurat_obj$G1.Score <- -1 * (seurat_obj$S.Score + seurat_obj$G2M.Score)
seurat_obj$G1.Score <- scales::rescale(seurat_obj$G1.Score, to = c(0, 1))

cell_cycle_data <- data.frame(
  cell = colnames(seurat_obj),
  cell_type = seurat_obj@meta.data[[celltype_column]],
  G1.Score = seurat_obj$G1.Score,
  S.Score = seurat_obj$S.Score,
  G2M.Score = seurat_obj$G2M.Score,
  Phase = seurat_obj$Phase,
  stringsAsFactors = FALSE
)

print(table(cell_cycle_data$Phase))

write.csv(cell_cycle_data, 
          file.path(output_dir, "cell_cycle_scores.csv"), 
          row.names = FALSE)

cycle_proportion <- cell_cycle_data %>%
  group_by(cell_type, Phase) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(cell_type) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

cycle_proportion$Phase <- factor(cycle_proportion$Phase, 
                                 levels = c("G1", "S", "G2M"))
cycle_colors <- c("G1" = "#4DAF4A",   
                  "S" = "#377EB8",    
                  "G2M" = "#E41A1C")  

fig_h <- ggplot(cycle_proportion, aes(x = cell_type, y = proportion, fill = Phase)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  scale_fill_manual(values = cycle_colors, name = "Cell Cycle") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(x = "Cell Type", y = "Proportion", 
       title = "Cell Cycle Distribution by Cell Type") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")
  )

ggsave(file.path(output_dir, "Fig7H_cell_cycle_proportion_barplot.pdf"), 
       fig_h, width = 10, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Fig7H_cell_cycle_proportion_barplot.png"), 
       fig_h, width = 10, height = 6, dpi = 300)

score_matrix <- cell_cycle_data %>%
  group_by(cell_type) %>%
  summarise(
    G1 = mean(G1.Score, na.rm = TRUE),
    S = mean(S.Score, na.rm = TRUE),
    G2M = mean(G2M.Score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  column_to_rownames("cell_type") %>%
  as.matrix()

score_matrix_scaled <- scale(score_matrix)

annotation_row <- data.frame(
  CellType = rownames(score_matrix)
)
rownames(annotation_row) <- rownames(score_matrix)

pdf(file.path(output_dir, "Fig7I_cell_cycle_scores_heatmap.pdf"), 
    width = 6, height = 8)
fig_i <- pheatmap(
  score_matrix_scaled,
  color = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 9,
  fontsize_col = 11,
  main = "Cell Cycle Scores by Cell Type",
  angle_col = "0",
  border_color = "white",
  cellwidth = 40,
  cellheight = 15
)
dev.off()

png(file.path(output_dir, "Fig7I_cell_cycle_scores_heatmap.png"), 
    width = 6, height = 8, units = "in", res = 300)
pheatmap(
  score_matrix_scaled,
  color = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 9,
  fontsize_col = 11,
  main = "Cell Cycle Scores by Cell Type",
  angle_col = "0",
  border_color = "white",
  cellwidth = 40,
  cellheight = 15
)
dev.off()

write.csv(score_matrix, 
          file.path(output_dir, "cell_cycle_score_matrix.csv"))

expr_matrix <- GetAssayData(seurat_obj, slot = "data")
cell_groups <- seurat_obj@meta.data[[celltype_column]]
names(cell_groups) <- colnames(seurat_obj)

tryCatch({
  
  cell_types <- unique(as.character(cell_groups))

  pseudobulk_matrix <- sapply(cell_types, function(ct) {
    cells <- names(cell_groups)[cell_groups == ct]
    if (length(cells) > 1) {
      rowMeans(expr_matrix[, cells, drop = FALSE])
    } else {
      expr_matrix[, cells]
    }
  })
  colnames(pseudobulk_matrix) <- cell_types
  
  reactome_request <- ReactomeGSA::build_request(
    data = pseudobulk_matrix,
    organism = "Homo sapiens"
  )

  reactome_result <- ReactomeGSA::perform_reactome_analysis(reactome_request)

  pathway_results <- ReactomeGSA::get_result(reactome_result)
  
}, error = function(e) {
  cat("ReactomeGSA standard method failed, using alternative approach...\n")
  cat("Error:", conditionMessage(e), "\n")
})

if (!requireNamespace("GSVA", quietly = TRUE)) {
  BiocManager::install("GSVA")
}
if (!requireNamespace("msigdbr", quietly = TRUE)) {
  install.packages("msigdbr")
}

library(GSVA)
library(msigdbr)

reactome_genesets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")

pathway_list <- split(reactome_genesets$gene_symbol, reactome_genesets$gs_name)

pathway_list <- pathway_list[sapply(pathway_list, length) >= 10 & 
                               sapply(pathway_list, length) <= 500]

cell_types <- unique(as.character(seurat_obj@meta.data[[celltype_column]]))
cat("Cell types found:", paste(cell_types, collapse = ", "), "\n")

pseudobulk_matrix <- sapply(cell_types, function(ct) {
  cells <- colnames(seurat_obj)[seurat_obj@meta.data[[celltype_column]] == ct]
  if (length(cells) > 1) {
    rowMeans(as.matrix(GetAssayData(seurat_obj, slot = "data")[, cells]))
  } else {
    as.matrix(GetAssayData(seurat_obj, slot = "data")[, cells])
  }
})
colnames(pseudobulk_matrix) <- cell_types

gsva_results <- gsva(
  expr = as.matrix(pseudobulk_matrix),
  gset.idx.list = pathway_list,
  method = "gsva",
  kcdf = "Gaussian",
  min.sz = 10,
  max.sz = 500,
  parallel.sz = 1,
  verbose = TRUE
)


rownames(gsva_results) <- gsub("REACTOME_", "", rownames(gsva_results))
rownames(gsva_results) <- gsub("_", " ", rownames(gsva_results))

pathway_var <- apply(gsva_results, 1, var)
pathway_range <- apply(gsva_results, 1, function(x) max(x) - min(x))

top_n <- 30
top_pathways <- names(sort(pathway_var, decreasing = TRUE))[1:top_n]

top_pathway_scores <- gsva_results[top_pathways, ]

write.csv(gsva_results, 
          file.path(output_dir, "reactome_pathway_scores_all.csv"))
write.csv(top_pathway_scores, 
          file.path(output_dir, "reactome_pathway_scores_top30.csv"))

pathway_scores_scaled <- t(scale(t(top_pathway_scores)))

pathway_scores_scaled[pathway_scores_scaled > 2] <- 2
pathway_scores_scaled[pathway_scores_scaled < -2] <- -2

col_annotation <- data.frame(
  CellType = colnames(pathway_scores_scaled),
  row.names = colnames(pathway_scores_scaled)
)

heatmap_colors <- colorRampPalette(c("#2166AC", "#4393C3", "#92C5DE", 
                                     "#F7F7F7", 
                                     "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(100)

pdf(file.path(output_dir, "Fig7J_pathway_heatmap.pdf"), width = 12, height = 10)
fig_j <- pheatmap(
  pathway_scores_scaled,
  color = heatmap_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 9,
  main = "Pathway Activity Scores (Normalized)",
  angle_col = "45",
  border_color = NA,
  cellwidth = 20,
  cellheight = 8,
  treeheight_row = 30,
  treeheight_col = 30
)
dev.off()

png(file.path(output_dir, "Fig7J_pathway_heatmap.png"), 
    width = 12, height = 10, units = "in", res = 300)
pheatmap(
  pathway_scores_scaled,
  color = heatmap_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 9,
  main = "Pathway Activity Scores (Normalized)",
  angle_col = "45",
  border_color = NA,
  cellwidth = 20,
  cellheight = 8,
  treeheight_row = 30,
  treeheight_col = 30
)
dev.off()

cat("Fig.7J saved!\n")

pathway_diff <- apply(top_pathway_scores, 1, function(x) {
  max(x) - min(x)
})

top_diff_pathways <- names(sort(pathway_diff, decreasing = TRUE))[1:15]

barplot_data <- top_pathway_scores[top_diff_pathways, ] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Pathway") %>%
  pivot_longer(cols = -Pathway, names_to = "CellType", values_to = "Score")

barplot_data$Pathway_short <- sapply(barplot_data$Pathway, function(x) {
  if (nchar(x) > 40) {
    paste0(substr(x, 1, 37), "...")
  } else {
    x
  }
})

fig_k <- ggplot(barplot_data, aes(x = CellType, y = Score, fill = Score > 0)) +
  geom_bar(stat = "identity", width = 0.7) +
  facet_wrap(~ Pathway_short, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("TRUE" = "#00BFC4", "FALSE" = "#F8766D"),
                    labels = c("Downregulated", "Upregulated"),
                    name = "") +
  labs(x = "Cell Type", y = "Pathway Activity Score",
       title = "Top Variable Pathway Activities by Cell Type") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 8),
    strip.text = element_text(size = 7, face = "bold"),
    strip.background = element_rect(fill = "grey95"),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(output_dir, "Fig7K_pathway_activity_barplot.pdf"), 
       fig_k, width = 14, height = 12, dpi = 300)
ggsave(file.path(output_dir, "Fig7K_pathway_activity_barplot.png"), 
       fig_k, width = 14, height = 12, dpi = 300)

cat("Fig.7K saved!\n")

selected_pathways <- names(sort(pathway_diff, decreasing = TRUE))[1:10]

simple_barplot_data <- top_pathway_scores[selected_pathways, ] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Pathway")

if (ncol(top_pathway_scores) <= 6) {
  simple_barplot_long <- simple_barplot_data %>%
    pivot_longer(cols = -Pathway, names_to = "CellType", values_to = "Score")
  
  simple_barplot_long$Pathway <- factor(simple_barplot_long$Pathway, 
                                        levels = rev(selected_pathways))
  
  fig_k_simple <- ggplot(simple_barplot_long, 
                         aes(x = Score, y = Pathway, fill = CellType)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.7) +
    scale_fill_brewer(palette = "Set2", name = "Cell Type") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    labs(x = "Pathway Activity Score", y = "",
         title = "Pathway Activity Comparison") +
    theme_classic() +
    theme(
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 10),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold")
    )
  
  ggsave(file.path(output_dir, "Fig7K_pathway_activity_simple.pdf"), 
         fig_k_simple, width = 12, height = 8, dpi = 300)
  ggsave(file.path(output_dir, "Fig7K_pathway_activity_simple.png"), 
         fig_k_simple, width = 12, height = 8, dpi = 300)
}

library(grid)
library(gridExtra)

score_matrix_long <- score_matrix_scaled %>%
  as.data.frame() %>%
  tibble::rownames_to_column("CellType") %>%
  pivot_longer(cols = -CellType, names_to = "Phase", values_to = "Score")

score_matrix_long$Phase <- factor(score_matrix_long$Phase, levels = c("G1", "S", "G2M"))

fig_i_ggplot <- ggplot(score_matrix_long, aes(x = Phase, y = CellType, fill = Score)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#DC0000",
                       midpoint = 0, name = "Z-score") +
  labs(x = "Cell Cycle Phase", y = "Cell Type", title = "Cell Cycle Scores") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 11, face = "bold"),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    panel.grid = element_blank()
  )

combined_fig <- plot_grid(
  fig_h, fig_i_ggplot,
  ncol = 2,
  labels = c("H", "I"),
  label_size = 14,
  rel_widths = c(1.2, 0.8)
)

ggsave(file.path(output_dir, "Fig7_HI_combined.pdf"), 
       combined_fig, width = 14, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Fig7_HI_combined.png"), 
       combined_fig, width = 14, height = 6, dpi = 300)

saveRDS(seurat_obj, 
        file.path(output_dir, "GSE175817_Seurat_with_cellcycle.rds"))

sink(file.path(output_dir, "analysis_summary.txt"))
cat("Cell Cycle and ReactomeGSA Analysis Summary\n")
cat("Dataset: GSE175817\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")


cat("1. Cell Cycle Analysis Results\n")
cat("Total cells analyzed:", nrow(cell_cycle_data), "\n")
cat("\nCell cycle phase distribution:\n")
print(table(cell_cycle_data$Phase))
cat("\nCell cycle phase by cell type:\n")
print(table(cell_cycle_data$cell_type, cell_cycle_data$Phase))

cat("\n\n2. Pathway Analysis Results\n")
cat("Total pathways analyzed:", nrow(gsva_results), "\n")
cat("Cell types compared:", ncol(gsva_results), "\n")
cat("\nTop 10 most variable pathways:\n")
print(head(sort(pathway_var, decreasing = TRUE), 10))

cat("\n\n3. Output Files\n")
cat("- Fig7H_cell_cycle_proportion_barplot.pdf/png\n")
cat("- Fig7I_cell_cycle_scores_heatmap.pdf/png\n")
cat("- Fig7J_pathway_heatmap.pdf/png\n")
cat("- Fig7K_pathway_activity_barplot.pdf/png\n")
cat("- cell_cycle_scores.csv\n")
cat("- cell_cycle_score_matrix.csv\n")
cat("- reactome_pathway_scores_all.csv\n")
cat("- reactome_pathway_scores_top30.csv\n")
cat("- GSE175817_Seurat_with_cellcycle.rds\n")

sink()

cat("Analysis completed successfully!\n")
cat("Results saved to:", output_dir, "\n")