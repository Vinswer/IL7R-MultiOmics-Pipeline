rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output <- file.path(ORIGINAL_DIR, "01_IL7R")

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(ORIGINAL_DIR)

library(GEOquery)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(msigdbr)
library(DOSE)
library(psych)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(RColorBrewer)
library(scales)
library(cowplot)

dir.create(file.path(ORIGINAL_DIR, "00_rawdata/GSE108110"), recursive = TRUE, showWarnings = FALSE)

gse <- getGEO(filename = file.path(ORIGINAL_DIR, "00_rawdata/GSE108110/GSE108110_series_matrix.txt.gz"),
              getGPL = TRUE)

expr_data <- exprs(gse)
pheno_data <- pData(gse)
feature_data <- fData(gse)

gene_col <- "Gene Symbol"

probe_gene_map <- data.frame(
  probe_id = rownames(feature_data),
  gene_symbol = as.character(feature_data[[gene_col]]),
  stringsAsFactors = FALSE
)

probe_gene_map <- probe_gene_map %>%
  filter(!is.na(gene_symbol) & 
           gene_symbol != "" & 
           gene_symbol != "---" &
           gene_symbol != "NA")

probe_gene_map$gene_symbol <- sapply(
  strsplit(probe_gene_map$gene_symbol, "///|//|;"), 
  function(x) trimws(x[1])
)

valid_probes <- intersect(rownames(expr_data), probe_gene_map$probe_id)
expr_filtered <- expr_data[valid_probes, ]

expr_df <- as.data.frame(expr_filtered)
expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(expr_df, probe_gene_map, by = "probe_id", all.x = TRUE)


sample_cols <- setdiff(colnames(expr_df), c("probe_id", "gene_symbol"))

expr_by_gene <- expr_df %>%
  filter(!is.na(gene_symbol)) %>%
  select(-probe_id) %>%
  group_by(gene_symbol) %>%
  summarise(across(all_of(sample_cols), mean, na.rm = TRUE), .groups = "drop")


gene_symbols <- expr_by_gene$gene_symbol
expr_matrix <- as.matrix(expr_by_gene[, -1])
rownames(expr_matrix) <- gene_symbols

il7r_gene <- "IL7R"


il7r_expr <- as.numeric(expr_matrix[il7r_gene, ])


other_genes <- setdiff(rownames(expr_matrix), il7r_gene)
n_genes <- length(other_genes)


correlation_results <- data.frame(
  gene = character(n_genes),
  correlation = numeric(n_genes),
  p_value = numeric(n_genes),
  stringsAsFactors = FALSE
)


for (i in seq_len(n_genes)) {
  gene <- other_genes[i]
  gene_expr <- as.numeric(expr_matrix[gene, ])
  
  cor_result <- suppressWarnings(
    corr.test(il7r_expr, gene_expr, method = "spearman", adjust = "none")
  )
  
  correlation_results$gene[i] <- gene
  correlation_results$correlation[i] <- cor_result$r
  correlation_results$p_value[i] <- cor_result$p
  
}


correlation_results <- correlation_results %>%
  filter(!is.na(correlation) & is.finite(correlation))


sig_pos <- sum(correlation_results$correlation > 0 & correlation_results$p_value < 0.05)
sig_neg <- sum(correlation_results$correlation < 0 & correlation_results$p_value < 0.05)

gene_list_sorted <- correlation_results %>%
  arrange(desc(correlation))

gsea_gene_list <- gene_list_sorted$correlation
names(gsea_gene_list) <- gene_list_sorted$gene

hallmark_sets <- msigdbr(species = "Homo sapiens", category = "H")

kegg_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")

reactome_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")

gobp_sets <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")

all_gene_sets <- rbind(hallmark_sets, kegg_sets, reactome_sets, gobp_sets)

term2gene <- all_gene_sets %>%
  dplyr::select(gs_name, gene_symbol) %>%
  distinct()

set.seed(42)

gsea_result <- GSEA(
  geneList = gsea_gene_list,
  TERM2GENE = term2gene,
  pvalueCutoff = 1,        
  minGSSize = 15,       
  maxGSSize = 500,     
  pAdjustMethod = "BH",   
  verbose = TRUE,
  seed = TRUE,
  nPermSimple = 10000  
)

gsea_df <- as.data.frame(gsea_result)
write.csv(gsea_df, file.path(output, "01_GSEA_all_results.csv"), 
          row.names = FALSE)

significant_pathways <- gsea_df %>%
  filter(abs(NES) > 1 & p.adjust < 0.25 & pvalue < 0.05) %>%
  arrange(desc(NES))

positive_enriched <- significant_pathways %>% filter(NES > 0)
negative_enriched <- significant_pathways %>% filter(NES < 0)

hallmark_results <- gsea_df %>%
  filter(grepl("^HALLMARK_", ID)) %>%
  filter(abs(NES) > 1 & p.adjust < 0.25 & pvalue < 0.05)

if (nrow(hallmark_results) > 0) {

  hallmark_plot_data <- hallmark_results %>%
    mutate(
      pathway_name = str_replace(ID, "^HALLMARK_", ""),
      pathway_name = str_replace_all(pathway_name, "_", " "),
      direction = factor(ifelse(NES > 0, "Activated", "Suppressed"))
    ) %>%
    arrange(NES)
  
  hallmark_plot_data$pathway_name <- factor(hallmark_plot_data$pathway_name,
                                            levels = hallmark_plot_data$pathway_name)
  
  p6 <- ggplot(hallmark_plot_data, aes(x = NES, y = pathway_name, fill = direction)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_manual(values = c("Activated" = "#E41A1C", "Suppressed" = "#377EB8")) +
    labs(
      title = "GSEA: Hallmark Gene Sets",
      subtitle = "Associated with IL-7R Expression",
      x = "Normalized Enrichment Score (NES)",
      y = "",
      fill = "IL-7R High"
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 9)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40")
  
  ggsave(file.path(output, "01_GSEA_hallmark.png"), p6, 
         width = 10, height = 8, dpi = 300)
  ggsave(file.path(output, "01_GSEA_hallmark.pdf"), p6, 
         width = 10, height = 8, dpi = 300)

}

library(GEOquery)
library(ggplot2)
library(ggpubr)
library(ggsignif)


expr_data <- exprs(gse)
pdata <- pData(gse)
fdata <- fData(gse)

idx <- grep("^IL7R$", fdata[["Gene Symbol"]], ignore.case = TRUE)
il7r_probes <- rownames(fdata)[idx]
il7r_expr <- colMeans(expr_data[il7r_probes, , drop = FALSE], na.rm = TRUE)

group <- ifelse(pdata$source_name_ch1 == "Scar-prone papule at 21 days", "Scar",
                ifelse(pdata$source_name_ch1 == "Non-scar-prone non-lesional skin", "Non-scar", NA))


analysis_df <- data.frame(
  Sample = names(il7r_expr),
  IL7R_Expression = as.numeric(il7r_expr),
  Group = factor(group, levels = c("Non-scar", "Scar"))
)

analysis_df <- analysis_df[!is.na(analysis_df$Group), ]
print(table(analysis_df$Group))

wilcox_test <- wilcox.test(IL7R_Expression ~ Group, 
                           data = analysis_df, 
                           exact = FALSE,
                           alternative = "two.sided")
p_value <- wilcox_test$p.value
p_adjusted <- p.adjust(p_value, method = "BH")

print(paste("Wilcoxon P-value:", signif(p_value, 3)))
print(paste("BH-adjusted P-value:", signif(p_adjusted, 3)))

get_signif_label <- function(p) {
  if (p < 0.001) return("***")
  else if (p < 0.01) return("**")
  else if (p < 0.05) return("*")
  else return("ns")
}
signif_label <- get_signif_label(p_adjusted)

fig_1d <- ggplot(analysis_df, aes(x = Group, y = IL7R_Expression, fill = Group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(aes(color = Group), width = 0.15, size = 2.5, alpha = 0.8) +
  geom_signif(comparisons = list(c("Non-scar", "Scar")),
              annotations = paste0(signif_label, "\nPadj = ", signif(p_adjusted, 2)),
              y_position = max(analysis_df$IL7R_Expression) * 1.05,
              tip_length = 0.02,
              textsize = 4) +
  scale_fill_manual(values = c("Non-scar" = "#4DBBD5", "Scar" = "#E64B35")) +
  scale_color_manual(values = c("Non-scar" = "#3A8FB7", "Scar" = "#C23A2B")) +
  
  labs(title = "IL7R Expression in GSE108110",
       x = NULL,
       y = "IL7R Expression Level") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold", size = 12),
    legend.position = "none"
  )

print(fig_1d)
ggsave(file.path(output, "04_IL7R_Expression.png"), fig_1d, width = 4, height = 5, dpi = 300)
ggsave(file.path(output, "04_IL7R_Expression.pdf"), fig_1d, width = 4, height = 5, dpi = 300)

roc_obj <- roc(response = analysis_df$Group,
               predictor = analysis_df$IL7R_Expression,
               levels = c("Non-scar", "Scar"))

auc_value <- auc(roc_obj)
ci_value <- ci.auc(roc_obj, conf.level = 0.95)

print(paste("AUC：", round(auc_value, 3)))
print(paste("95% CI：", round(ci_value[1], 3), "-", round(ci_value[3], 3)))

roc_data <- data.frame(
  Sensitivity = roc_obj$sensitivities,
  Specificity = roc_obj$specificities,
  FPR = 1 - roc_obj$specificities
)

fig_1e <- ggplot(roc_data, aes(x = FPR, y = Sensitivity)) +
  geom_path(color = "#E64B35", size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  geom_area(alpha = 0.2, fill = "#E64B35") +
  annotate("text", x = 0.6, y = 0.3, 
           label = paste0("AUC = ", round(auc_value, 3), "\n",
                          "95% CI: ", round(ci_value[1], 3), " - ", round(ci_value[3], 3)),
           size = 5, fontface = "bold", hjust = 0) +
  labs(title = "ROC Curve for IL7R in GSE108110",
       x = "1 - Specificity",
       y = "Sensitivity") +
  coord_equal() +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

print(fig_1e)
ggsave(file.path(output, "05_ROC.png"), fig_1e, width = 6, height = 6, dpi = 300)
ggsave(file.path(output, "05_ROC.pdf"), fig_1e, width = 6, height = 6, dpi = 300)
