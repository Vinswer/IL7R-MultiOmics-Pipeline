rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output <- file.path(ORIGINAL_DIR, "02_single_cell")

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
library(GEOquery)
library(R.utils)

data_dir <- file.path(ORIGINAL_DIR, "00_rawdata/GSE175817")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

geo_id <- "GSE175817"
tar_file_path <- file.path(data_dir, paste0(geo_id, "_RAW.tar"))
if (!file.exists(tar_file_path)) {
  options(timeout = 600)
  url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175817/suppl/GSE175817_RAW.tar"
  download.file(url, destfile = tar_file_path, mode = "wb", method = "libcurl")
}

raw_dir <- file.path(data_dir, "raw_data")
if (file.exists(tar_file_path) && !dir.exists(raw_dir)) {
  untar(tar_file_path, exdir = raw_dir)
}

gz_files <- list.files(raw_dir, pattern = "\\.gz$", full.names = TRUE)

sample_names <- unique(gsub("_.*", "", basename(gz_files)))
cat("检测到样本：", paste(sample_names, collapse = ", "), "\n")

seurat_list <- list()

for (sample in sample_names) {
  csv_file <- gz_files[grep(paste0("^", sample), basename(gz_files))]
  
  if (length(csv_file) > 0) {
    cat("正在读取样本：", sample, "\n")
    
    expr_matrix <- read.csv(gzfile(csv_file[1]), row.names = 1, check.names = FALSE)
    cat("  维度：", nrow(expr_matrix), "x", ncol(expr_matrix), "\n")
    
    seurat_obj <- CreateSeuratObject(
      counts = expr_matrix,
      project = sample,
      min.cells = 3,     
      min.features = 200  
    )
    seurat_obj$sample <- sample
    seurat_list[[sample]] <- seurat_obj
    cat("  成功读取", ncol(seurat_obj), "个细胞\n")
  }
}

if (length(seurat_list) > 1) {
  scRNA <- merge(seurat_list[[1]], 
                 y = seurat_list[-1], 
                 add.cell.ids = names(seurat_list),
                 project = "GSE175817_Acne")
} else {
  scRNA <- seurat_list[[1]]
}

cat("原始细胞数：", ncol(scRNA), "\n")
cat("原始基因数：", nrow(scRNA), "\n")

cell_names <- colnames(scRNA)
scRNA$condition <- ifelse(grepl("_L_", cell_names), "Lesional", 
                          ifelse(grepl("_NL_", cell_names), "Non-lesional", "Unknown"))

scRNA$donor <- scRNA$sample 

cat("\n各condition细胞数：\n")
print(table(scRNA$condition))
cat("\n各donor x condition细胞数：\n")
print(table(scRNA$donor, scRNA$condition))

scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^MT-")

scRNA$log10_nCount <- log10(scRNA$nCount_RNA + 1)
scRNA$log10_nFeature <- log10(scRNA$nFeature_RNA + 1)

Fig_QC1_pre <- VlnPlot(scRNA, features = "nFeature_RNA", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = c(200, 4000), linetype = "dashed", color = "red") +
  ggtitle("nFeature_RNA (Gene Count) - Before Filter") +
  theme(legend.position = "none", axis.title.x = element_blank()) +
  annotate("text", x = 0.5, y = 4200, label = "Upper: 4000", color = "red", hjust = 0) +
  annotate("text", x = 0.5, y = 400, label = "Lower: 200", color = "red", hjust = 0)

ggsave(file.path(output, "01_QC1_nFeature_before.png"), Fig_QC1_pre, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "01_QC1_nFeature_before.pdf"), Fig_QC1_pre, width = 10, height = 6)

Fig_QC_condition <- VlnPlot(scRNA, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                            group.by = "condition", pt.size = 0)
ggsave(file.path(output, "01_QC_by_condition.png"), Fig_QC_condition, width = 12, height = 4)
ggsave(file.path(output, "01_QC_by_condition.pdf"), Fig_QC_condition, width = 12, height = 4)

Fig_QC2_pre <- VlnPlot(scRNA, features = "nCount_RNA", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = c(500, 10000), linetype = "dashed", color = "red") +
  ggtitle("nCount_RNA (Total Expression) - Before Filter") +
  theme(legend.position = "none", axis.title.x = element_blank()) +
  annotate("text", x = 0.5, y = 10500, label = "Upper: 10000", color = "red", hjust = 0) +
  annotate("text", x = 0.5, y = 1000, label = "Lower: 500", color = "red", hjust = 0)

ggsave(file.path(output, "02_QC1_nCount_before.png"), Fig_QC2_pre, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "02_QC1_nCount_before.pdf"), Fig_QC2_pre, width = 10, height = 6)

Fig_QC3_pre <- VlnPlot(scRNA, features = "percent.mt", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = 15, linetype = "dashed", color = "red") +
  ggtitle("Mitochondrial Gene Percentage - Before Filter") +
  theme(legend.position = "none", axis.title.x = element_blank()) +
  annotate("text", x = 0.5, y = 16, label = "Threshold: 15%", color = "red", hjust = 0)

ggsave(file.path(output, "01_QC3_percentMT_before.png"), Fig_QC3_pre, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "01_QC3_percentMT_before.pdf"), Fig_QC3_pre, width = 10, height = 6)

Fig_QC4_pre <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", 
                              group.by = "sample", pt.size = 0.5) +
  geom_vline(xintercept = c(500, 10000), linetype = "dashed", color = "red") +
  geom_hline(yintercept = c(200, 4000), linetype = "dashed", color = "red") +
  ggtitle("nCount vs nFeature - Before Filter")

ggsave(file.path(output, "01_QC4_scatter_nCount_nFeature_before.png"), Fig_QC4_pre, width = 10, height = 8, dpi = 300)
ggsave(file.path(output, "01_QC4_scatter_nCount_nFeature_before.pdf"), Fig_QC4_pre, width = 10, height = 8)

Fig_QC5_pre <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.mt",
                              group.by = "sample", pt.size = 0.5) +
  geom_vline(xintercept = c(500, 10000), linetype = "dashed", color = "red") +
  geom_hline(yintercept = 15, linetype = "dashed", color = "red") +
  ggtitle("nCount vs percent.mt - Before Filter")

ggsave(file.path(output, "01_QC5_scatter_nCount_MT_before.png"), Fig_QC5_pre, width = 10, height = 8, dpi = 300)
ggsave(file.path(output, "01_QC5_scatter_nCount_MT_before.pdf"), Fig_QC5_pre, width = 10, height = 8)

Fig2A_combined <- (Fig_QC1_pre | Fig_QC2_pre | Fig_QC3_pre) +
  plot_annotation(title = "Quality Control Metrics - Before Filtering",
                  tag_levels = 'A')

ggsave(file.path(output, "01_QC_combined_before.png"), Fig2A_combined, width = 15, height = 5, dpi = 300)
ggsave(file.path(output, "01_QC_combined_before.pdf"), Fig2A_combined, width = 15, height = 5)

scRNA_filtered <- subset(
  scRNA,
  subset = nFeature_RNA > 200 &     
    nFeature_RNA < 4000 &           
    percent.mt < 15 &               
    nCount_RNA > 500 &            
    nCount_RNA < 10000          
)
scRNA_filtered <- JoinLayers(scRNA_filtered)
counts <- GetAssayData(scRNA_filtered, slot = "counts")
genes_keep <- rowSums(counts > 0) >= 3
scRNA_filtered <- subset(scRNA_filtered, features = names(genes_keep)[genes_keep])

cat("重新过滤后基因数：", nrow(scRNA_filtered), "\n")
cat("\n--- 第一次质控结果 ---\n")
cat("质控前细胞数：", ncol(scRNA), "\n")
cat("质控后细胞数：", ncol(scRNA_filtered), "\n")
cat("过滤细胞数：", ncol(scRNA) - ncol(scRNA_filtered), "\n")
cat("保留比例：", round(ncol(scRNA_filtered) / ncol(scRNA) * 100, 2), "%\n")
cat("质控后基因数：", nrow(scRNA_filtered), "\n")

cat("\n各样本质控后细胞数：\n")
print(table(scRNA_filtered$sample))
cat("\n质控后各condition细胞数：\n")
print(table(scRNA_filtered$condition))

Fig_QC1_post <- VlnPlot(scRNA_filtered, features = "nFeature_RNA", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = c(200, 4000), linetype = "dashed", color = "blue") +
  ggtitle("nFeature_RNA (Gene Count) - After Filter") +
  theme(legend.position = "none", axis.title.x = element_blank())

ggsave(file.path(output, "02_QC1_nFeature_after.png"), Fig_QC1_post, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "02_QC1_nFeature_after.pdf"), Fig_QC1_post, width = 10, height = 6)

Fig2_QC_condition <- VlnPlot(scRNA_filtered, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                            group.by = "condition", pt.size = 0)
ggsave(file.path(output, "02_QC_by_condition.png"), Fig2_QC_condition, width = 12, height = 4)
ggsave(file.path(output, "02_QC_by_condition.pdf"), Fig2_QC_condition, width = 12, height = 4)

# 5.2 nCount_RNA分布
Fig_QC2_post <- VlnPlot(scRNA_filtered, features = "nCount_RNA", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = c(500, 10000), linetype = "dashed", color = "blue") +
  ggtitle("nCount_RNA (Total Expression) - After Filter") +
  theme(legend.position = "none", axis.title.x = element_blank())

ggsave(file.path(output, "02_QC2_nCount_after.png"), Fig_QC2_post, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "02_QC2_nCount_after.pdf"), Fig_QC2_post, width = 10, height = 6)

Fig_QC3_post <- VlnPlot(scRNA_filtered, features = "percent.mt", group.by = "sample", pt.size = 0) +
  geom_hline(yintercept = 15, linetype = "dashed", color = "blue") +
  ggtitle("Mitochondrial Gene Percentage - After Filter") +
  theme(legend.position = "none", axis.title.x = element_blank())

ggsave(file.path(output, "02_QC3_percentMT_after.png"), Fig_QC3_post, width = 10, height = 6, dpi = 300)
ggsave(file.path(output, "02_QC3_percentMT_after.pdf"), Fig_QC3_post, width = 10, height = 6)

Fig_QC4_post <- FeatureScatter(scRNA_filtered, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",
                               group.by = "sample", pt.size = 0.5) +
  ggtitle("nCount vs nFeature - After Filter")

ggsave(file.path(output, "02_QC4_scatter_nCount_nFeature_after.png"), Fig_QC4_post, width = 10, height = 8, dpi = 300)
ggsave(file.path(output, "02_QC4_scatter_nCount_nFeature_after.pdf"), Fig_QC4_post, width = 10, height = 8)

Fig2B_combined <- (Fig_QC1_post | Fig_QC2_post | Fig_QC3_post) +
  plot_annotation(title = "Quality Control Metrics - After Filtering",
                  tag_levels = 'A')

ggsave(file.path(output, "02_Fig2B_QC_combined_after.png"), Fig2B_combined, width = 15, height = 5, dpi = 300)
ggsave(file.path(output, "02_Fig2B_QC_combined_after.pdf"), Fig2B_combined, width = 15, height = 5)


Fig_QC_compare <- (Fig_QC1_pre + Fig_QC1_post) / (Fig_QC2_pre + Fig_QC2_post) / (Fig_QC3_pre + Fig_QC3_post) +
  plot_annotation(title = "QC Comparison: Before vs After Filtering")

ggsave(file.path(output, "02_Fig2_QC_comparison.png"), Fig_QC_compare, width = 14, height = 12, dpi = 300)
ggsave(file.path(output, "02_Fig2_QC_comparison.pdf"), Fig_QC_compare, width = 14, height = 12)

qc_summary <- data.frame(
  Sample = unique(scRNA_filtered$sample),
  stringsAsFactors = FALSE
)

qc_by_sample <- scRNA_filtered@meta.data %>%
  group_by(sample) %>%
  summarise(
    n_cells = n(),
    mean_nFeature = mean(nFeature_RNA),
    median_nFeature = median(nFeature_RNA),
    mean_nCount = mean(nCount_RNA),
    median_nCount = median(nCount_RNA),
    mean_MT = mean(percent.mt),
    median_MT = median(percent.mt),
    .groups = "drop"
  )

cat("\n各样本质控指标统计：\n")
print(qc_by_sample)

write.csv(qc_by_sample, file.path(output, "QC_statistics_by_sample.csv"), row.names = FALSE)

overall_stats <- data.frame(
  Metric = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  Mean = c(mean(scRNA_filtered$nFeature_RNA), 
           mean(scRNA_filtered$nCount_RNA), 
           mean(scRNA_filtered$percent.mt)),
  Median = c(median(scRNA_filtered$nFeature_RNA), 
             median(scRNA_filtered$nCount_RNA), 
             median(scRNA_filtered$percent.mt)),
  SD = c(sd(scRNA_filtered$nFeature_RNA), 
         sd(scRNA_filtered$nCount_RNA), 
         sd(scRNA_filtered$percent.mt)),
  Min = c(min(scRNA_filtered$nFeature_RNA), 
          min(scRNA_filtered$nCount_RNA), 
          min(scRNA_filtered$percent.mt)),
  Max = c(max(scRNA_filtered$nFeature_RNA), 
          max(scRNA_filtered$nCount_RNA), 
          max(scRNA_filtered$percent.mt))
)

cat("\n整体质控指标统计：\n")
print(overall_stats)

write.csv(overall_stats, file.path(output, "QC_overall_statistics.csv"), row.names = FALSE)

Fig_density_nFeature <- ggplot(scRNA_filtered@meta.data, aes(x = nFeature_RNA, fill = sample)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = c(200, 4000), linetype = "dashed", color = "red") +
  theme_classic() +
  ggtitle("nFeature_RNA Density Distribution") +
  xlab("Number of Genes") +
  ylab("Density")

Fig_density_nCount <- ggplot(scRNA_filtered@meta.data, aes(x = nCount_RNA, fill = sample)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = c(500, 10000), linetype = "dashed", color = "red") +
  theme_classic() +
  ggtitle("nCount_RNA Density Distribution") +
  xlab("Total UMI Count") +
  ylab("Density")

Fig_density_MT <- ggplot(scRNA_filtered@meta.data, aes(x = percent.mt, fill = sample)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = 15, linetype = "dashed", color = "red") +
  theme_classic() +
  ggtitle("Mitochondrial % Density Distribution") +
  xlab("Mitochondrial Gene Percentage") +
  ylab("Density")

Fig_density_combined <- Fig_density_nFeature / Fig_density_nCount / Fig_density_MT +
  plot_annotation(title = "Secondary QC: Density Distributions")

ggsave(file.path(output, "02_QC_secondary_density.png"), Fig_density_combined, width = 10, height = 12, dpi = 300)
ggsave(file.path(output, "02_QC_secondary_density.pdf"), Fig_density_combined, width = 10, height = 12)

Fig_box_nFeature <- ggplot(scRNA_filtered@meta.data, aes(x = sample, y = nFeature_RNA, fill = sample)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  ggtitle("nFeature_RNA by Sample") +
  xlab("") + ylab("Number of Genes")

Fig_box_nCount <- ggplot(scRNA_filtered@meta.data, aes(x = sample, y = nCount_RNA, fill = sample)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  ggtitle("nCount_RNA by Sample") +
  xlab("") + ylab("Total UMI Count")

Fig_box_MT <- ggplot(scRNA_filtered@meta.data, aes(x = sample, y = percent.mt, fill = sample)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  ggtitle("percent.mt by Sample") +
  xlab("") + ylab("Mitochondrial %")

Fig_box_combined <- (Fig_box_nFeature | Fig_box_nCount | Fig_box_MT) +
  plot_annotation(title = "Secondary QC: Sample Comparison")

ggsave(file.path(output, "02_QC_secondary_boxplot.png"), Fig_box_combined, width = 15, height = 5, dpi = 300)
ggsave(file.path(output, "02_QC_secondary_boxplot.pdf"), Fig_box_combined, width = 15, height = 5)

scRNA_filtered <- NormalizeData(scRNA_filtered, 
                                normalization.method = "LogNormalize",
                                scale.factor = 10000)

scRNA_filtered <- FindVariableFeatures(scRNA_filtered, 
                                       selection.method = "vst",
                                       nfeatures = 3000)

top10_hvg <- head(VariableFeatures(scRNA_filtered), 10)

Fig2C <- VariableFeaturePlot(scRNA_filtered)
Fig2C <- LabelPoints(plot = Fig2C, points = top10_hvg, repel = TRUE)

ggsave(file.path(output, "03_Fig2C_HighlyVariableGenes.png"), Fig2C, width = 8, height = 6, dpi = 300)
ggsave(file.path(output, "03_Fig2C_HighlyVariableGenes.pdf"), Fig2C, width = 8, height = 6)

all_genes <- rownames(scRNA_filtered)
scRNA_filtered <- ScaleData(scRNA_filtered, features = all_genes)

scRNA_filtered <- RunPCA(scRNA_filtered, 
                         features = VariableFeatures(scRNA_filtered),
                         npcs = 50)

Fig2D <- ElbowPlot(scRNA_filtered, ndims = 50) +
  ggtitle("Elbow Plot") +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red") +
  theme_classic()

ggsave(file.path(output, "04_Fig2D_ElbowPlot.png"), Fig2D, width = 6, height = 4, dpi = 300)
ggsave(file.path(output, "04_Fig2D_ElbowPlot.pdf"), Fig2D, width = 6, height = 4)

n_pcs <- 20 

scRNA_filtered <- FindNeighbors(scRNA_filtered, dims = 1:n_pcs)
scRNA_filtered <- FindClusters(scRNA_filtered, resolution = 1)

scRNA_filtered <- RunUMAP(scRNA_filtered, dims = 1:n_pcs)

Fig2F <- DimPlot(scRNA_filtered, reduction = "umap", 
                 label = TRUE, label.size = 4, 
                 pt.size = 0.5) +
  ggtitle("UMAP Clustering") +
  theme(legend.position = "right")

ggsave(file.path(output, "05_Fig2F_UMAP_Clustering.png"), Fig2F, width = 8, height = 6, dpi = 300)
ggsave(file.path(output, "05_Fig2F_UMAP_Clustering.pdf"), Fig2F, width = 8, height = 6)

Fig_UMAP_condition <- DimPlot(scRNA_filtered, reduction = "umap", 
                              group.by = "condition", pt.size = 0.5) +
  ggtitle("UMAP by Condition")
ggsave(file.path(output, "05_UMAP_by_condition.png"), Fig_UMAP_condition, width = 8, height = 6)
ggsave(file.path(output, "05_UMAP_by_condition.pdf"), Fig_UMAP_condition, width = 8, height = 6)

Fig_UMAP_donor <- DimPlot(scRNA_filtered, reduction = "umap", 
                          group.by = "donor", pt.size = 0.5) +
  ggtitle("UMAP by Donor")
ggsave(file.path(output, "05_UMAP_by_donor.png"), Fig_UMAP_donor, width = 8, height = 6)

Fig_UMAP_split <- DimPlot(scRNA_filtered, reduction = "umap", 
                          split.by = "condition", pt.size = 0.3)
ggsave(file.path(output, "05_UMAP_split_condition.png"), Fig_UMAP_split, width = 12, height = 5)
ggsave(file.path(output, "05_UMAP_split_condition.pdf"), Fig_UMAP_split, width = 12, height = 5)

cat("最终细胞数：", ncol(scRNA_filtered), "\n")
cat("最终基因数：", nrow(scRNA_filtered), "\n")
cat("聚类数目：", length(unique(Idents(scRNA_filtered))), "\n")
cat("使用的PC数：", n_pcs, "\n")

cat("\n各cluster细胞数：\n")
cluster_counts <- table(Idents(scRNA_filtered))
print(cluster_counts)

saveRDS(scRNA_filtered, file = file.path(output, "GSE175817_Seurat_clustered.rds"))

umap_data <- data.frame(
  Cell = colnames(scRNA_filtered),
  UMAP_1 = Embeddings(scRNA_filtered, "umap")[, 1],
  UMAP_2 = Embeddings(scRNA_filtered, "umap")[, 2],
  Cluster = Idents(scRNA_filtered),
  Sample = scRNA_filtered$sample,
  Condition = scRNA_filtered$condition,  # 新增
  Donor = scRNA_filtered$donor           # 新增
)
write.csv(umap_data, file = file.path(output, "umap_cluster_info.csv"), row.names = FALSE)

qc_report <- data.frame(
  Step = c("原始数据", "第一次质控后", "过滤比例"),
  Cells = c(ncol(scRNA), ncol(scRNA_filtered), 
            paste0(round((1 - ncol(scRNA_filtered)/ncol(scRNA)) * 100, 2), "%")),
  Genes = c(nrow(scRNA), nrow(scRNA_filtered), 
            paste0(round((1 - nrow(scRNA_filtered)/nrow(scRNA)) * 100, 2), "%"))
)

print(qc_report)

write.csv(qc_report, file.path(output, "QC_report.csv"), row.names = FALSE)