log_file <- "cellchat_run.log"
sink(log_file, append = TRUE, split = TRUE)

cat("Start time:", as.character(Sys.time()), "\n")

ORIGINAL_DIR <- ""
in_rds <- file.path(ORIGINAL_DIR, "03_single_annotated/GSE175817_Seurat_annotated.rds")

OUTDIR <- file.path(ORIGINAL_DIR, "07_TF_metabolism_Fig7")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

set.seed(123)

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(dorothea)     
library(decoupleR)    
library(pheatmap)
library(Matrix)
library(scMetabolism)

seurat_obj <- readRDS(in_rds)

group_col <- if ("celltype" %in% colnames(seurat_obj@meta.data)) "celltype" else "seurat_clusters"
message("Using group column: ", group_col)

DefaultAssay(seurat_obj) <- "RNA"

expr_mat <- GetAssayData(seurat_obj, slot = "data") 

regulons <- dorothea::dorothea_hs %>%
  dplyr::filter(confidence %in% c("A","B","C")) %>%  
  dplyr::select(tf, target, mor, confidence)

viper_res <- decoupleR::run_viper(
  mat = as.matrix(expr_mat),
  net = regulons,
  .source = "tf",
  .target = "target",
  .mor = "mor",
  minsize = 5,     
  verbose = FALSE
)

tf_act_mat <- viper_res %>%
  dplyr::select(statistic, source, condition) %>%
  tidyr::pivot_wider(names_from = condition, values_from = statistic) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()

tf_assay <- CreateAssayObject(data = tf_act_mat)
seurat_obj[["TFact"]] <- tf_assay
DefaultAssay(seurat_obj) <- "TFact"
candidate_tfs <- c("STAT3","RELA","JUN","FOS","NFKB1","IRF1","HIF1A","MYC")
candidate_tfs <- candidate_tfs[candidate_tfs %in% rownames(seurat_obj[["TFact"]])]

if (length(candidate_tfs) == 0) {
  warning("No candidate TFs found in TF activity assay. Please check TF symbols.")
} else {
  p <- FeaturePlot(
    seurat_obj,
    features = candidate_tfs,
    reduction = "umap",
    ncol = 4,
    order = TRUE
  )

  png(file.path(OUTDIR, "Fig7D_TFactivity_UMAP.png"), width = 12, height = 8, units = "in", res = 300)
  print(p)
  dev.off()
  
  pdf(file.path(OUTDIR, "Fig7D_TFactivity_UMAP.pdf"), width = 12, height = 8)
  print(p)
  dev.off()
}

DefaultAssay(seurat_obj) <- "TFact"
Idents(seurat_obj) <- seurat_obj@meta.data[[group_col]]

avg_tf <- AverageExpression(seurat_obj, assays = "TFact", slot = "data")$TFact

spec_df <- apply(avg_tf, 1, function(x) {
  g_max <- names(which.max(x))
  v_max <- max(x, na.rm = TRUE)
  v_other <- mean(x[names(x) != g_max], na.rm = TRUE)
  c(best_group = g_max, max_value = v_max, spec = v_max - v_other)
}) %>% t() %>% as.data.frame()

spec_df$TF <- rownames(spec_df)
spec_df$max_value <- as.numeric(spec_df$max_value)
spec_df$spec <- as.numeric(spec_df$spec)

top_n <- 30
top_tf <- spec_df %>%
  arrange(desc(spec)) %>%
  slice_head(n = top_n) %>%
  pull(TF)

bar_df <- spec_df %>%
  filter(TF %in% top_tf) %>%
  arrange(best_group, desc(spec))

p_bar <- ggplot(bar_df, aes(x = reorder(TF, spec), y = spec, fill = best_group)) +
  geom_col(width = 0.85) +
  coord_flip() +
  theme_classic(base_size = 12) +
  labs(x = "Transcription Factors", y = "Specificity score (max - mean others)", fill = group_col)

ggsave(
  filename = file.path(OUTDIR, "Fig7E_TFactivity_specificity_barplot.pdf"),
  plot = p_bar, width = 10, height = 8
)
ggsave(
  filename = file.path(OUTDIR, "Fig7E_TFactivity_specificity_barplot.png"),
  plot = p_bar, width = 10, height = 8
)
pheatmap::pheatmap(
  avg_tf[top_tf, , drop = FALSE],
  scale = "row",
  fontsize_row = 7,
  fontsize_col = 9,
  filename = file.path(OUTDIR, "Fig7E_TFactivity_TopTFs_heatmap.pdf"),
  width = 8, height = 10
)
pheatmap::pheatmap(
  avg_tf[top_tf, , drop = FALSE],
  scale = "row",
  fontsize_row = 7,
  fontsize_col = 9,
  filename = file.path(OUTDIR, "Fig7E_TFactivity_TopTFs_heatmap.png"),
  width = 8, height = 10
)

saveRDS(seurat_obj, file.path(OUTDIR, "GSE175817_with_TFact_and_Metabolism.rds"))

message("All done. Outputs saved to: ", OUTDIR)