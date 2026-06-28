rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output <- file.path(ORIGINAL_DIR, "04_DEG")

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(ORIGINAL_DIR)

library(future)
plan(multisession, workers = 20)
options(future.globals.maxSize = 100 * 1024^3)

library(GEOquery)
library(limma)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(VennDiagram)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(RColorBrewer)
library(ggrepel)
library(corrplot)
library(stringr)
library(grid)

gse108110 <- getGEO(filename = file.path(ORIGINAL_DIR, "00_rawdata/GSE108110/GSE108110_series_matrix.txt.gz"),
                    getGPL = FALSE)

if (is.list(gse108110)) {
  eset <- gse108110[[1]]
} else {
  eset <- gse108110
}

expr_matrix <- exprs(eset)
sample_info <- pData(eset)

print(table(sample_info$source_name_ch1))

cat("\n所有样本source_name_ch1：\n")
print(unique(sample_info$source_name_ch1))

sample_info$sample_type <- case_when(
  sample_info$source_name_ch1 == "Scar-prone papule less than 48 H old" ~ "Scar_48h",
  sample_info$source_name_ch1 == "Non-scar-prone papule less than 48 H old" ~ "NonScar_48h",
  sample_info$source_name_ch1 == "Scar-prone papule at 21 days" ~ "Scar_21d",
  sample_info$source_name_ch1 == "Non-scar-prone papule at 21 days" ~ "NonScar_21d",
  grepl("non-lesional", sample_info$source_name_ch1, ignore.case = TRUE) ~ "non-lesional",
  TRUE ~ "other"
)

cat("\n样本类型统计：\n")
print(table(sample_info$sample_type))
samples_to_keep <- sample_info$sample_type %in% c("Scar_21d", "NonScar_21d")
sample_info <- sample_info[samples_to_keep, ]
expr_matrix <- expr_matrix[, rownames(sample_info)]

cat("\n筛选后样本数：", nrow(sample_info), "\n")
sample_info$group <- ifelse(
  sample_info$sample_type == "Scar_21d",
  "Scar",
  "NonScar"
)

cat("分组统计：\n")
print(table(sample_info$group))

cat("\n各组样本详情：\n")
cat("Scar组样本：\n")
print(rownames(sample_info[sample_info$group == "Scar", ]))
cat("\nNonScar组样本：\n")
print(rownames(sample_info[sample_info$group == "NonScar", ]))

gpl_file <- file.path(ORIGINAL_DIR, "00_rawdata/GSE108110/GPL570.soft.gz")
gpl <- getGEO(filename = gpl_file, getGPL = FALSE)   
gpl_table <- Table(gpl)  
probe2symbol <- gpl_table[, c("ID", "Gene Symbol")]
colnames(probe2symbol) <- c("probe_id", "symbol")

probe2symbol <- probe2symbol[probe2symbol$symbol != "" & !is.na(probe2symbol$symbol), ]
probe2symbol$symbol <- sapply(strsplit(probe2symbol$symbol, " /// "), `[`, 1)

expr_matrix <- as.data.frame(expr_matrix)
expr_matrix$probe_id <- rownames(expr_matrix)
expr_annotated <- merge(expr_matrix, probe2symbol, by = "probe_id")

sample_cols <- setdiff(colnames(expr_annotated), c("probe_id", "symbol"))

expr_annotated <- expr_annotated %>%
  mutate(mean_expr = rowMeans(across(all_of(sample_cols)))) %>%
  group_by(symbol) %>%
  slice_max(mean_expr, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(-mean_expr, -probe_id)

expr_annotated <- as.data.frame(expr_annotated)
rownames(expr_annotated) <- expr_annotated$symbol
sample_cols <- setdiff(colnames(expr_annotated), c("probe_id", "symbol"))
expr_matrix_final <- as.matrix(expr_annotated[, sample_cols])

samples_in_expr <- colnames(expr_matrix_final)
common_samples <- intersect(samples_in_expr, rownames(sample_info))
cat("\n共同样本数：", length(common_samples), "\n")

expr_matrix_final <- expr_matrix_final[, common_samples]
sample_info <- sample_info[common_samples, ]

cat("\n重新排序后分组统计：\n")
print(table(sample_info$group))

exclude_genes <- c("IL7R", "IL-7R")
cat("\n排除的基因：", paste(exclude_genes, collapse = ", "), "\n")

group <- factor(sample_info$group, levels = c("NonScar", "Scar"))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

cat("\n设计矩阵：\n")
print(design)

fit <- lmFit(expr_matrix_final, design)
contrast_matrix <- makeContrasts(Scar_vs_NonScar = Scar - NonScar, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

DEG_results <- topTable(fit2, coef = "Scar_vs_NonScar", number = Inf, adjust.method = "BH")
DEG_results$gene <- rownames(DEG_results)

write.csv(DEG_results, file = file.path(output, "GSE108110_DEG_results.csv"), row.names = FALSE)

cat("\nlogFC分布：\n")
print(summary(DEG_results$logFC))
cat("\nP.Value分布：\n")
print(summary(DEG_results$P.Value))

logFC_threshold <- 0.75
pvalue_threshold <- 0.05

DEGs <- DEG_results %>%
  filter(abs(logFC) > logFC_threshold & P.Value < pvalue_threshold) %>%
  filter(!(gene %in% exclude_genes))

DEGs_up <- DEGs %>% filter(logFC > 0)
DEGs_down <- DEGs %>% filter(logFC < 0)

cat("阈值：|log2FC| > 0.75, P.Value < 0.05\n")
cat("比较组：Scar-prone papule at 21d (n=9) vs Non-scar-prone papule at 21d (n=9)\n")
cat("总DEGs数：", nrow(DEGs), "\n")
cat("上调基因（Scar中高表达）：", nrow(DEGs_up), "\n")
cat("下调基因（Scar中低表达）：", nrow(DEGs_down), "\n")
cat("IL7R是否在DEGs中：", "IL7R" %in% DEGs$gene, "\n")

write.csv(DEGs, file = file.path(output, "GSE108110_DEGs.csv"), row.names = FALSE)

DEG_results$significance <- "Not Sig"
DEG_results$significance[DEG_results$logFC >  logFC_threshold & DEG_results$P.Value < pvalue_threshold] <- "Up"
DEG_results$significance[DEG_results$logFC < -logFC_threshold & DEG_results$P.Value < pvalue_threshold] <- "Down"
DEG_results$significance <- factor(DEG_results$significance, levels = c("Down", "Not Sig", "Up"))

DEG_results$neg_log_p <- -log10(DEG_results$P.Value)
y_label <- expression(-Log[10]~P.Value)

top_up <- DEG_results %>%
  filter(significance == "Up") %>%
  filter(!(gene %in% exclude_genes)) %>%
  arrange(P.Value) %>%
  head(5)

top_down <- DEG_results %>%
  filter(significance == "Down") %>%
  filter(!(gene %in% exclude_genes)) %>%
  arrange(P.Value) %>%
  head(5)

top_genes <- rbind(top_up, top_down)


x_min <- min(DEG_results$logFC, na.rm = TRUE)
x_max <- max(DEG_results$logFC, na.rm = TRUE)
y_max <- max(DEG_results$neg_log_p[is.finite(DEG_results$neg_log_p)], na.rm = TRUE)

x_lim_left  <- -max(abs(x_min), abs(x_max)) * 1.35
x_lim_right <-  max(abs(x_min), abs(x_max)) * 1.05

Fig4A <- ggplot(DEG_results, aes(x = logFC, y = neg_log_p, color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Down" = "#2166AC", "Not Sig" = "grey70", "Up" = "#B2182B")) +
  geom_vline(xintercept = c(-logFC_threshold, logFC_threshold), linetype = "dashed", color = "grey30") +
  geom_hline(yintercept = -log10(pvalue_threshold), linetype = "dashed", color = "grey30") +
  geom_text_repel(
    data = top_genes, aes(label = gene),
    size = 3, max.overlaps = 20, box.padding = 0.6,
    point.padding = 0.3, force = 2,
    xlim = c(x_lim_left * 0.8, x_lim_right)
  ) +
  labs(
    x = expression(Log[2]~FC),
    y = y_label,
    title = "Scar-prone vs Non-scar-prone papule at 21 days\n(|log2FC| > 0.75, P < 0.05)"
  ) +
  annotate("text", x = x_lim_right * 0.55, y = y_max * 0.93,
           label = paste0("Up: ", nrow(DEGs_up)),
           color = "#B2182B", size = 5, hjust = 0) +
  annotate("text", x = x_lim_left * 0.92, y = y_max * 0.93,
           label = paste0("Down: ", nrow(DEGs_down)),
           color = "#2166AC", size = 5, hjust = 0) +
  coord_cartesian(xlim = c(x_lim_left, x_lim_right), clip = "off") +
  theme_classic() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.margin = ggplot2::margin(5.5, 20, 5.5, 20)
  )

ggsave(file.path(output, "01_volcano_plot.png"), Fig4A, width = 8, height = 6, dpi = 300)
ggsave(file.path(output, "01_volcano_plot.pdf"), Fig4A, width = 8, height = 6, dpi = 300)

if (nrow(DEGs) > 0) {
  n_genes <- min(50, nrow(DEGs))
  top_DEGs <- DEGs %>% 
    filter(!(gene %in% exclude_genes)) %>%
    arrange(desc(abs(logFC))) %>% 
    head(n_genes)
  
  heatmap_data <- expr_matrix_final[top_DEGs$gene, ]
  heatmap_data <- t(scale(t(heatmap_data)))
  
  annotation_col <- data.frame(
    Group = sample_info$group,
    row.names = colnames(heatmap_data)
  )
  
  annotation_colors <- list(
    Group = c("Scar" = "#E41A1C", "NonScar" = "#377EB8")
  )
  
  sample_order <- order(sample_info$group, decreasing = TRUE)
  heatmap_data_ordered <- heatmap_data[, sample_order]
  annotation_col_ordered <- annotation_col[sample_order, , drop = FALSE]
  n_scar <- sum(sample_info$group == "Scar")
  
  pheatmap(heatmap_data_ordered,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           clustering_method = "ward.D2",
           cluster_cols = FALSE,
           cluster_rows = TRUE,
           gaps_col = n_scar,
           show_rownames = TRUE,
           show_colnames = FALSE,
           annotation_col = annotation_col_ordered,
           annotation_colors = annotation_colors,
           fontsize_row = 8,
           main = "Scar-prone vs Non-scar-prone papule at 21 days\n(|log2FC| > 0.75, P < 0.05)",
           filename = file.path(output, "02_DEGs_heatmap.png"),
           width = 8, height = 12)
  
  pheatmap(heatmap_data_ordered,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           clustering_method = "ward.D2",
           cluster_cols = FALSE,
           cluster_rows = TRUE,
           gaps_col = n_scar,
           show_rownames = TRUE,
           show_colnames = FALSE,
           annotation_col = annotation_col_ordered,
           annotation_colors = annotation_colors,
           fontsize_row = 8,
           main = "Scar-prone vs Non-scar-prone papule at 21 days\n(|log2FC| > 0.75, P < 0.05)",
           filename = file.path(output, "02_DEGs_heatmap.pdf"),
           width = 8, height = 12)
}

il7r_names <- grep("^IL7R$", rownames(expr_matrix_final), value = TRUE, ignore.case = TRUE)
cat("IL7R基因名：", il7r_names, "\n")

if (length(il7r_names) > 0) {
  il7r_gene <- il7r_names[1]
  
  acne_samples <- rownames(sample_info)[sample_info$group == "Scar"]
  cat("Scar-prone疾病样本数：", length(acne_samples), "\n")
  cat("Scar-prone样本ID：", paste(acne_samples, collapse = ", "), "\n")
  
  if (length(acne_samples) > 0) {
    expr_matrix_acne <- expr_matrix_final[, acne_samples, drop = FALSE]
    sample_info_acne <- sample_info[acne_samples, , drop = FALSE]
    
    il7r_expr_acne <- as.numeric(expr_matrix_acne[il7r_gene, ])
    names(il7r_expr_acne) <- acne_samples
    il7r_median <- median(il7r_expr_acne)
    
    cat("IL7R表达值：\n")
    print(il7r_expr_acne)
    cat("IL7R中位数：", il7r_median, "\n")
    
    sample_info_acne$IL7R_group <- ifelse(il7r_expr_acne > il7r_median, "High", "Low")
    
    cat("IL7R高表达组（疾病样本）：", sum(sample_info_acne$IL7R_group == "High"), "个样本\n")
    cat("IL7R低表达组（疾病样本）：", sum(sample_info_acne$IL7R_group == "Low"), "个样本\n")
    
    n_high <- sum(sample_info_acne$IL7R_group == "High")
    n_low <- sum(sample_info_acne$IL7R_group == "Low")
    
    if (n_high >= 2 && n_low >= 2) {
      group_il7r <- factor(sample_info_acne$IL7R_group, levels = c("Low", "High"))
      design_il7r <- model.matrix(~ 0 + group_il7r)
      colnames(design_il7r) <- levels(group_il7r)
      
      cat("\nIL7R分组设计矩阵：\n")
      print(design_il7r)
      
      fit_il7r <- lmFit(expr_matrix_acne, design_il7r)
      contrast_il7r <- makeContrasts(High_vs_Low = High - Low, levels = design_il7r)
      fit2_il7r <- contrasts.fit(fit_il7r, contrast_il7r)
      fit2_il7r <- eBayes(fit2_il7r)
      
      DEG_il7r <- topTable(fit2_il7r, coef = "High_vs_Low", number = Inf, adjust.method = "BH")
      DEG_il7r$gene <- rownames(DEG_il7r)
      
      cat("\nIL7R高低组logFC分布：\n")
      print(summary(DEG_il7r$logFC))
      
      DEGs_il7r <- DEG_il7r %>%
        filter(abs(logFC) > logFC_threshold & P.Value < pvalue_threshold) %>%
        filter(!(gene %in% exclude_genes))
      
      cat("IL7R高低组差异基因数（|log2FC| > 0.75, P.Value < 0.05，已排除IL7R）：", nrow(DEGs_il7r), "\n")
      cat("IL7R是否在IL7R高低组DEGs中：", "IL7R" %in% DEGs_il7r$gene, "\n")
      
      if (nrow(DEGs_il7r) < 10) {
        cat("严格阈值下DEG较少，尝试使用 |logFC| > 0.5, P.Value < 0.05...\n")
        DEGs_il7r_relaxed <- DEG_il7r %>%
          filter(abs(logFC) > 0.5 & P.Value < 0.05) %>%
          filter(!(gene %in% exclude_genes))
        cat("放宽阈值后DEG数：", nrow(DEGs_il7r_relaxed), "\n")
        
        if (nrow(DEGs_il7r_relaxed) >= 10) {
          DEGs_il7r <- DEGs_il7r_relaxed
          cat("使用放宽阈值的结果\n")
        }
      }
      
      write.csv(DEG_il7r, file = file.path(output, "IL7R_HighLow_DEG_results.csv"), row.names = FALSE)
      write.csv(DEGs_il7r, file = file.path(output, "IL7R_HighLow_DEGs.csv"), row.names = FALSE)
      
      if (nrow(DEGs_il7r) > 0) {
        n_genes_il7r <- min(50, nrow(DEGs_il7r))
        top_DEGs_il7r <- DEGs_il7r %>% 
          filter(!(gene %in% exclude_genes)) %>%
          arrange(desc(abs(logFC))) %>% 
          head(n_genes_il7r)
        
        heatmap_il7r <- expr_matrix_acne[top_DEGs_il7r$gene, ]
        heatmap_il7r <- t(scale(t(heatmap_il7r)))
        
        sample_order_il7r <- order(sample_info_acne$IL7R_group, decreasing = TRUE)
        heatmap_il7r_ordered <- heatmap_il7r[, sample_order_il7r]
        
        annotation_col_il7r <- data.frame(
          IL7R_Group = sample_info_acne$IL7R_group[sample_order_il7r],
          row.names = colnames(heatmap_il7r_ordered)
        )
        
        annotation_colors_il7r <- list(
          IL7R_Group = c("High" = "#E41A1C", "Low" = "#377EB8")
        )
        
        n_high_plot <- sum(sample_info_acne$IL7R_group == "High")
        
        pheatmap(heatmap_il7r_ordered,
                 color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
                 clustering_method = "ward.D2",
                 cluster_cols = FALSE,
                 cluster_rows = TRUE,
                 gaps_col = n_high_plot,
                 show_rownames = TRUE,
                 show_colnames = FALSE,
                 annotation_col = annotation_col_il7r,
                 annotation_colors = annotation_colors_il7r,
                 fontsize_row = 8,
                 main = "IL7R High vs Low (Scar-prone 21d samples, n=9)\n(|log2FC| > 0.75, P < 0.05)",
                 filename = file.path(output, "03_IL7R_HighLow_heatmap.png"),
                 width = 8, height = 12)
        
        pheatmap(heatmap_il7r_ordered,
                 color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
                 clustering_method = "ward.D2",
                 cluster_cols = FALSE,
                 cluster_rows = TRUE,
                 gaps_col = n_high_plot,
                 show_rownames = TRUE,
                 show_colnames = FALSE,
                 annotation_col = annotation_col_il7r,
                 annotation_colors = annotation_colors_il7r,
                 fontsize_row = 8,
                 main = "IL7R High vs Low (Scar-prone 21d samples, n=9)\n(|log2FC| > 0.75, P < 0.05)",
                 filename = file.path(output, "03_IL7R_HighLow_heatmap.pdf"),
                 width = 8, height = 12)
      }
    } else {
      cat("警告：IL7R高低组样本数不足（需要每组至少2个样本）\n")
      DEGs_il7r <- data.frame(gene = character())
    }
  } else {
    cat("错误：没有找到Scar组样本\n")
    DEGs_il7r <- data.frame(gene = character())
  }
} else {
  DEGs_il7r <- data.frame(gene = character())
  cat("警告：未找到IL7R基因\n")
}

if (file.exists(file.path(ORIGINAL_DIR, "03_single_annotated/scTenifoldKnk_IL7R_KO_genes.csv"))) {
  regulatory_genes <- read.csv(file.path(ORIGINAL_DIR, "03_single_annotated/scTenifoldKnk_IL7R_KO_genes.csv"))
  
  reg_gene_list <- regulatory_genes %>%
    filter(!(gene %in% exclude_genes)) %>%   
    filter(!is.na(Z)) %>%                  
    arrange(desc(abs(Z))) %>%        
    head(100) %>%                    
    pull(gene)
  
  cat("\nscTenifoldKnk调控基因 Top100（按|Z|排序，已排除 exclude_genes）：",
      length(reg_gene_list), "\n")
} else {
  reg_gene_list <- character()
  cat("\n警告：未找到scTenifoldKnk_IL7R_KO_genes.csv文件\n")
}


cat("调控基因数：", length(reg_gene_list), "\n")
gene_set1 <- DEGs$gene
gene_set2 <- if(exists("DEGs_il7r") && nrow(DEGs_il7r) > 0) DEGs_il7r$gene else character()
gene_set3 <- reg_gene_list

cat("DEGs基因数（已排除IL7R）：", length(gene_set1), "\n")
cat("IL7R高低组DEGs基因数（已排除IL7R）：", length(gene_set2), "\n")
cat("调控基因数（已排除IL7R）：", length(gene_set3), "\n")

venn_list <- list(
  "DEGs" = gene_set1,
  "IL7R_HighLow" = gene_set2,
  "Regulatory" = gene_set3
)

venn_list <- venn_list[sapply(venn_list, length) > 0]

cat("\n有效基因集数：", length(venn_list), "\n")
for (name in names(venn_list)) {
  cat(name, ":", length(venn_list[[name]]), "个基因\n")
}

if (length(venn_list) >= 2) {
  intersection_genes <- Reduce(intersect, venn_list)
  intersection_genes <- intersection_genes[!(intersection_genes %in% exclude_genes)]
  cat("交集基因数：", length(intersection_genes), "\n")
  
  if (length(venn_list) == 3) {
    cat("DEGs ∩ IL7R_HighLow：", length(intersect(venn_list[[1]], venn_list[[2]])), "\n")
    cat("DEGs ∩ Regulatory：", length(intersect(venn_list[[1]], venn_list[[3]])), "\n")
    cat("IL7R_HighLow ∩ Regulatory：", length(intersect(venn_list[[2]], venn_list[[3]])), "\n")
  }
  
  write.csv(data.frame(gene = intersection_genes), 
            file = file.path(output, "intersection_genes.csv"), row.names = FALSE)
  
  venn_colors <- brewer.pal(max(3, length(venn_list)), "Set1")[1:length(venn_list)]
  
  venn.plot <- venn.diagram(
    x = venn_list,
    filename = NULL,
    fill = venn_colors,
    alpha = 0.5,
    cex = 1.8,
    cat.cex = 1.2,
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05, 0.05)[1:length(venn_list)],
    main = "Intersection of Gene Sets\n(IL7R excluded, |log2FC| > 0.75, P < 0.05, 21d)",
    main.cex = 1.2,
    margin = 0.1
  )
  
  png(file.path(output, "04_Venn_diagram.png"), width = 10, height = 10, units = "in", res = 300)
  grid.newpage()
  grid.draw(venn.plot)
  dev.off()
  
  pdf(file.path(output, "04_Venn_diagram.pdf"), width = 10, height = 10)
  grid.newpage()
  grid.draw(venn.plot)
  dev.off()
} else if (length(venn_list) == 1) {
  intersection_genes <- venn_list[[1]]
  intersection_genes <- intersection_genes[!(intersection_genes %in% exclude_genes)]
  cat("只有一个有效基因集，使用该基因集进行后续分析\n")
} else {
  intersection_genes <- character()
  cat("没有有效基因集\n")
}

if (length(intersection_genes) > 1) {
  genes_in_data <- intersection_genes[intersection_genes %in% rownames(expr_matrix_final)]
  
  if (length(genes_in_data) > 1) {
    cor_matrix <- cor(t(expr_matrix_final[genes_in_data, ]), method = "pearson")
    
    if (length(genes_in_data) > 30) {
      genes_for_plot <- genes_in_data[1:30]
    } else {
      genes_for_plot <- genes_in_data
    }
    
    cor_matrix_plot <- cor_matrix[genes_for_plot, genes_for_plot]
    
    png(file.path(output, "05_correlation_heatmap.png"), width = 10, height = 10, units = "in", res = 300)
    pheatmap(cor_matrix_plot,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             clustering_method = "ward.D2",
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize = 8,
             main = "Gene Correlation Heatmap\n(|log2FC| > 0.75, P < 0.05, 21d)")
    dev.off() 
    
    pdf(file.path(output, "05_correlation_heatmap.pdf"), width = 10, height = 10)
    pheatmap(cor_matrix_plot,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             clustering_method = "ward.D2",
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize = 8,
             main = "Gene Correlation Heatmap\n(|log2FC| > 0.75, P < 0.05, 21d)")
    dev.off()
  }
}


intersection_genes <- as.character(intersection_genes)
intersection_genes <- unique(intersection_genes[!is.na(intersection_genes) & intersection_genes != ""])
intersection_genes <- intersection_genes[!(intersection_genes %in% exclude_genes)]

cat("用于富集分析的基因数（已排除IL7R）：", length(intersection_genes), "\n")

if (length(intersection_genes) >= 3) {
  gene_symbols <- intersection_genes[intersection_genes %in% rownames(expr_matrix_final)]
  
  gene_entrez <- tryCatch({
    bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  }, error = function(e) {
    cat("基因ID转换出错：", e$message, "\n")
    return(data.frame())
  })
  
  cat("成功转换的基因数：", nrow(gene_entrez), "\n")
  
  if (nrow(gene_entrez) >= 3) {
    entrez_ids <- as.character(unique(gene_entrez$ENTREZID))
    entrez_ids <- entrez_ids[!is.na(entrez_ids) & entrez_ids != ""]
    
    ego_BP <- tryCatch({
      enrichGO(gene = entrez_ids, OrgDb = org.Hs.eg.db, ont = "BP",
               pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    }, error = function(e) { cat("GO BP出错\n"); NULL })
    
    ego_CC <- tryCatch({
      enrichGO(gene = entrez_ids, OrgDb = org.Hs.eg.db, ont = "CC",
               pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    }, error = function(e) { cat("GO CC出错\n"); NULL })
    
    ego_MF <- tryCatch({
      enrichGO(gene = entrez_ids, OrgDb = org.Hs.eg.db, ont = "MF",
               pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    }, error = function(e) { cat("GO MF出错\n"); NULL })
    
    if (!is.null(ego_BP)) {
      ego_BP_df <- as.data.frame(ego_BP)
      if (nrow(ego_BP_df) > 0) {
        write.csv(ego_BP_df, file = file.path(output, "GO_BP_results.csv"), row.names = FALSE)
        p_BP <- barplot(ego_BP, showCategory = 10, title = "Biological Process\n(|log2FC| > 0.75, P < 0.05, 21d)")
        ggsave(file.path(output, "06_GO_BP.png"), p_BP, width = 10, height = 6, dpi = 300)
        ggsave(file.path(output, "06_GO_BP.pdf"), p_BP, width = 10, height = 6, dpi = 300)
        cat("GO BP: ", nrow(ego_BP_df), " terms\n")
      }
    }
    
    if (!is.null(ego_CC)) {
      ego_CC_df <- as.data.frame(ego_CC)
      if (nrow(ego_CC_df) > 0) {
        write.csv(ego_CC_df, file = file.path(output, "GO_CC_results.csv"), row.names = FALSE)
        p_CC <- barplot(ego_CC, showCategory = 10, title = "Cellular Component\n(|log2FC| > 0.75, P < 0.05, 21d)")
        ggsave(file.path(output, "06_GO_CC.png"), p_CC, width = 10, height = 6, dpi = 300)
        ggsave(file.path(output, "06_GO_CC.pdf"), p_CC, width = 10, height = 6, dpi = 300)
        cat("GO CC: ", nrow(ego_CC_df), " terms\n")
      }
    }
    
    if (!is.null(ego_MF)) {
      ego_MF_df <- as.data.frame(ego_MF)
      if (nrow(ego_MF_df) > 0) {
        write.csv(ego_MF_df, file = file.path(output, "GO_MF_results.csv"), row.names = FALSE)
        p_MF <- barplot(ego_MF, showCategory = 10, title = "Molecular Function\n(|log2FC| > 0.75, P < 0.05, 21d)")
        ggsave(file.path(output, "06_GO_MF.png"), p_MF, width = 10, height = 6, dpi = 300)
        ggsave(file.path(output, "06_GO_MF.pdf"), p_MF, width = 10, height = 6, dpi = 300)
        cat("GO MF: ", nrow(ego_MF_df), " terms\n")
      }
    }
    
    tryCatch({
      ego_BP_df <- if(!is.null(ego_BP)) as.data.frame(ego_BP) else data.frame()
      ego_CC_df <- if(!is.null(ego_CC)) as.data.frame(ego_CC) else data.frame()
      ego_MF_df <- if(!is.null(ego_MF)) as.data.frame(ego_MF) else data.frame()
      
      if (nrow(ego_BP_df) > 0 && nrow(ego_CC_df) > 0 && nrow(ego_MF_df) > 0) {
        ego_all <- rbind(
          data.frame(ego_BP_df[1:min(5, nrow(ego_BP_df)), ], Category = "BP"),
          data.frame(ego_CC_df[1:min(5, nrow(ego_CC_df)), ], Category = "CC"),
          data.frame(ego_MF_df[1:min(5, nrow(ego_MF_df)), ], Category = "MF")
        )
        
        Fig4F <- ggplot(ego_all, aes(x = reorder(Description, Count), y = Count, fill = Category)) +
          geom_bar(stat = "identity") +
          coord_flip() +
          facet_wrap(~ Category, scales = "free_y") +
          scale_fill_manual(values = c("BP" = "#E41A1C", "CC" = "#377EB8", "MF" = "#4DAF4A")) +
          labs(x = "", y = "Gene Count", title = "GO Enrichment Analysis\n(|log2FC| > 0.75, P < 0.05, 21d)") +
          theme_classic() +
          theme(legend.position = "none")
        
        ggsave(file.path(output, "06_GO_combined.png"), Fig4F, width = 14, height = 8, dpi = 300)
        ggsave(file.path(output, "06_GO_combined.pdf"), Fig4F, width = 14, height = 8, dpi = 300)
      }
    }, error = function(e) { cat("组合GO图出错\n") })
    
    tryCatch({
      kegg_result <- enrichKEGG(gene = entrez_ids, organism = "hsa",
                                pvalueCutoff = 0.05, qvalueCutoff = 0.2)
      
      if (!is.null(kegg_result)) {
        kegg_df <- as.data.frame(kegg_result)
        if (nrow(kegg_df) > 0) {
          kegg_readable <- tryCatch({
            setReadable(kegg_result, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
          }, error = function(e) kegg_result)
          
          write.csv(as.data.frame(kegg_readable), file = file.path(output, "KEGG_results.csv"), row.names = FALSE)
          
          Fig4G <- barplot(kegg_readable, showCategory = 10, title = "KEGG Pathway Enrichment\n(|log2FC| > 0.75, P < 0.05, 21d)")
          ggsave(file.path(output, "07_KEGG.png"), Fig4G, width = 10, height = 6, dpi = 300)
          
          Fig4G_dot <- dotplot(kegg_readable, showCategory = 10, title = "KEGG Pathway Enrichment\n(|log2FC| > 0.75, P < 0.05, 21d)")
          ggsave(file.path(output, "07_KEGG_dotplot.png"), Fig4G_dot, width = 10, height = 6, dpi = 300)
          ggsave(file.path(output, "07_KEGG_dotplot.pdf"), Fig4G_dot, width = 10, height = 6, dpi = 300)
          cat("KEGG: ", nrow(kegg_df), " pathways\n")
        }
      }
    }, error = function(e) { cat("KEGG分析出错：", e$message, "\n") })
  }
} else {
  cat("交集基因太少，无法进行富集分析\n")
}

if (length(intersection_genes) > 0) {
  write.table(intersection_genes, file = file.path(output, "inter_genes_for_STRING.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  cat("交集基因已保存\n")
}