rm(list = ls()); gc()

ORIGINAL_DIR <- "/data/nas1/chengyuzhen_OD/project/01_project_1349/project_1349_results_20260208"
output_dir <- file.path(ORIGINAL_DIR, "05_ML")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

setwd(ORIGINAL_DIR)

library(GEOquery)
library(e1071)
library(caret)
library(xgboost)
library(randomForest)
library(gbm)
library(nnet)
library(Boruta)
library(pROC)
library(ggplot2)
library(ggpubr)
library(VennDiagram)
library(RColorBrewer)
library(dplyr)
library(tidyr)
library(gridExtra)
library(scales)
library(Biobase)
library(grid)
library(glmnet)

intersection_genes_file <- file.path(ORIGINAL_DIR, "04_DEG/intersection_genes.csv")

train_geo_file <- file.path(ORIGINAL_DIR, "00_rawdata/GSE108110/GSE108110_series_matrix.txt.gz")
valid_geo_file <- file.path(ORIGINAL_DIR, "00_rawdata/GSE53795/GSE53795_series_matrix.txt.gz")

set.seed(12345)

if (file.exists(train_geo_file)) {
  gse_train <- getGEO(filename = train_geo_file, getGPL = FALSE)
} else {
  dir.create(dirname(train_geo_file), recursive = TRUE, showWarnings = FALSE)
  gse_train_list <- getGEO("GSE108110", destdir = dirname(train_geo_file))
  gse_train <- gse_train_list[[1]]
}

train_expr_raw <- exprs(gse_train)
train_pheno <- pData(gse_train)
cat("训练集原始表达矩阵维度：", dim(train_expr_raw), "\n")

valid_dir <- dirname(valid_geo_file)
if (!dir.exists(valid_dir)) dir.create(valid_dir, recursive = TRUE)

if (file.exists(valid_geo_file)) {
  gse_valid <- getGEO(filename = valid_geo_file, getGPL = FALSE)
} else {
  gse_valid_list <- getGEO("GSE53795", destdir = valid_dir)
  gse_valid <- gse_valid_list[[1]]
}

valid_expr_raw <- exprs(gse_valid)
valid_pheno <- pData(gse_valid)
valid_fData <- fData(gse_valid)
cat("验证集原始表达矩阵维度：", dim(valid_expr_raw), "\n")

intersection_genes <- read.table(intersection_genes_file, header = FALSE, stringsAsFactors = FALSE)$V1

map_probes_to_genes <- function(expr_matrix, fData_df = NULL, gpl_file = NULL) {
  
  find_symbol_col <- function(df) {
    if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) return(NULL)
    symbol_cols <- c("Gene Symbol", "GENE_SYMBOL", "gene_symbol", "Symbol", "SYMBOL")
    for (col in symbol_cols) {
      if (col %in% colnames(df)) return(col)
    }
    matched_cols <- grep("symbol", colnames(df), ignore.case = TRUE, value = TRUE)
    if (length(matched_cols) > 0) return(matched_cols[1])
    return(NULL)
  }
  
  symbol_col <- find_symbol_col(fData_df)
  
  if (is.null(symbol_col) && !is.null(gpl_file) && file.exists(gpl_file)) {
    cat("fData无Gene Symbol列，从GPL文件读取注释：", gpl_file, "\n")
    gpl <- getGEO(filename = gpl_file)
    fData_df <- Table(gpl)
    rownames(fData_df) <- fData_df$ID
    symbol_col <- find_symbol_col(fData_df)
  }
  
  if (is.null(symbol_col)) {
    warning("未找到Gene Symbol列，返回原始矩阵")
    return(expr_matrix)
  }
  
  cat("使用的Gene Symbol列：", symbol_col, "\n")
  
  probe_to_gene <- fData_df[[symbol_col]]
  names(probe_to_gene) <- rownames(fData_df)
  
  probe_to_gene <- sapply(probe_to_gene, function(x) {
    if (is.na(x) || x == "" || x == "---") return(NA)
    strsplit(as.character(x), "\\s*///\\s*")[[1]][1]
  })
  
  valid_probes <- rownames(expr_matrix)[rownames(expr_matrix) %in% names(probe_to_gene)]
  expr_filtered <- expr_matrix[valid_probes, , drop = FALSE]
  gene_symbols <- probe_to_gene[valid_probes]
  
  keep_idx <- !is.na(gene_symbols) & gene_symbols != "" & gene_symbols != "---"
  expr_filtered <- expr_filtered[keep_idx, , drop = FALSE]
  gene_symbols <- gene_symbols[keep_idx]
  
  cat("有效探针数：", length(gene_symbols), "\n")
  
  unique_genes <- unique(gene_symbols)
  expr_by_gene <- matrix(NA, nrow = length(unique_genes), ncol = ncol(expr_filtered))
  rownames(expr_by_gene) <- unique_genes
  colnames(expr_by_gene) <- colnames(expr_filtered)
  
  for (gene in unique_genes) {
    idx <- which(gene_symbols == gene)
    expr_by_gene[gene, ] <- if (length(idx) == 1) expr_filtered[idx, ] else colMeans(expr_filtered[idx, , drop = FALSE], na.rm = TRUE)
  }
  
  cat("映射后基因数：", nrow(expr_by_gene), "\n")
  return(expr_by_gene)
}


gpl570_file <- file.path(ORIGINAL_DIR, "00_rawdata/GPL570.soft.gz")
gpl_dir <- dirname(gpl570_file)

if (file.exists(gpl570_file)) {
  gpl570 <- getGEO(filename = gpl570_file)
} else {
  cat("下载 GPL570 注释文件...\n")
  gpl570 <- getGEO("GPL570", destdir = gpl_dir)
}

gpl570_table <- Table(gpl570)
rownames(gpl570_table) <- gpl570_table$ID

train_fData <- gpl570_table
valid_fData <- gpl570_table

cat("GPL570 注释维度：", dim(gpl570_table), "\n")
cat("GPL570 注释维度：", dim(train_fData), "\n")
cat("Gene Symbol 列存在：", "Gene Symbol" %in% colnames(train_fData), "\n")
train_expr <- map_probes_to_genes(train_expr_raw, train_fData, gpl_file = gpl570_file)
cat("训练集映射后维度：", dim(train_expr), "\n")

cat("\n--- 验证集探针映射 ---\n")
valid_expr <- map_probes_to_genes(valid_expr_raw, valid_fData)
cat("验证集映射后维度：", dim(valid_expr), "\n")

cat("\n--- 训练集分组 ---\n")
train_group <- data.frame(
  Sample = colnames(train_expr),
  stringsAsFactors = FALSE
)

train_group$source_name <- train_pheno$source_name_ch1[match(train_group$Sample, rownames(train_pheno))]

train_group$Group <- ifelse(
  grepl("non-lesional", train_group$source_name, ignore.case = TRUE),
  "Normal",   
  "Disease"  
)

train_group <- train_group[!is.na(train_group$Group), ]

valid_group <- data.frame(Sample = colnames(valid_expr), stringsAsFactors = FALSE)
valid_titles <- valid_pheno$title[match(valid_group$Sample, rownames(valid_pheno))]

valid_group$Group <- ifelse(grepl("non lesional|non-lesion", valid_titles, ignore.case = TRUE), 
                            "Normal", 
                            ifelse(grepl("lesion", valid_titles, ignore.case = TRUE), 
                                   "Disease", NA))

valid_group <- valid_group[!is.na(valid_group$Group), ]
valid_data_available <- nrow(valid_group) > 0 && length(unique(valid_group$Group)) == 2

cat("验证集分组：\n")
print(table(valid_group$Group))

common_genes_train <- intersect(intersection_genes, rownames(train_expr))
cat("交集基因中存在于训练集的基因数：", length(common_genes_train), "\n")

if (length(common_genes_train) < 5) stop("交集基因数量过少！")

train_data <- as.data.frame(t(train_expr[common_genes_train, ]))
train_data$Sample <- rownames(train_data)
train_data <- merge(train_data, train_group[, c("Sample", "Group")], by = "Sample")
rownames(train_data) <- train_data$Sample
train_data$Sample <- NULL
train_data$Group <- as.factor(train_data$Group)

cat("训练集样本数：", nrow(train_data), "\n")

common_genes_valid <- intersect(common_genes_train, rownames(valid_expr))
valid_data <- as.data.frame(t(valid_expr[common_genes_valid, ]))
valid_data$Sample <- rownames(valid_data)
valid_data <- merge(valid_data, valid_group[, c("Sample", "Group")], by = "Sample")
rownames(valid_data) <- valid_data$Sample
valid_data$Sample <- NULL
valid_data$Group <- as.factor(valid_data$Group)

cat("验证集样本数：", nrow(valid_data), "\n")
cat("验证集分组：\n")
print(table(valid_data$Group))

if (valid_data_available) {
  common_genes_valid <- intersect(common_genes_train, rownames(valid_expr))
  if (length(common_genes_valid) >= 3) {
    valid_data <- as.data.frame(t(valid_expr[common_genes_valid, ]))
    valid_data$Sample <- rownames(valid_data)
    valid_data <- merge(valid_data, valid_group[, c("Sample", "Group")], by = "Sample")
    rownames(valid_data) <- valid_data$Sample
    valid_data$Sample <- NULL
    valid_data$Group <- as.factor(valid_data$Group)
    cat("验证集样本数：", nrow(valid_data), "\n")
  } else {
    valid_data_available <- FALSE
  }
}

feature_genes <- setdiff(colnames(train_data), "Group")
if (valid_data_available) {
  feature_genes <- intersect(feature_genes, setdiff(colnames(valid_data), "Group"))
  train_data <- train_data[, c(feature_genes, "Group")]
  valid_data <- valid_data[, c(feature_genes, "Group")]
}

cat("最终特征基因数：", length(feature_genes), "\n")

X_train <- as.matrix(train_data[, feature_genes])
y_train <- train_data$Group
y_numeric <- as.numeric(y_train) - 1

all_methods <- list()
method_criteria <- list()
gene_ranks <- list()  

svm_rfe_selection <- function(X, y, n_folds = 10, elimination_rate = 0.2) {
  genes <- colnames(X)
  results <- list(n_features = c(), cv_error = c(), genes_at_step = list(), final_weights = NULL)
  current_genes <- genes
  step <- 1
  
  min_class_size <- min(table(y))
  actual_folds <- min(n_folds, min_class_size)
  
  while (length(current_genes) > 1) {
    X_current <- X[, current_genes, drop = FALSE]
    set.seed(12345 + step)
    folds <- createFolds(y, k = actual_folds, list = TRUE, returnTrain = FALSE)
    cv_errors <- c()
    gene_weights <- matrix(0, nrow = length(folds), ncol = length(current_genes))
    colnames(gene_weights) <- current_genes
    
    for (i in seq_along(folds)) {
      test_idx <- folds[[i]]
      train_idx <- setdiff(1:nrow(X_current), test_idx)
      
      tryCatch({
        svm_model <- svm(x = X_current[train_idx, , drop = FALSE], 
                         y = y[train_idx], kernel = "linear", scale = TRUE)
        w <- t(svm_model$coefs) %*% svm_model$SV
        gene_weights[i, ] <- abs(as.vector(w))
        pred <- predict(svm_model, X_current[test_idx, , drop = FALSE])
        cv_errors <- c(cv_errors, mean(pred != y[test_idx]))
      }, error = function(e) cv_errors <- c(cv_errors, NA))
    }
    
    results$n_features <- c(results$n_features, length(current_genes))
    results$cv_error <- c(results$cv_error, mean(cv_errors, na.rm = TRUE))
    results$genes_at_step[[step]] <- current_genes
    
    if (step == 1) {
      results$final_weights <- colMeans(gene_weights, na.rm = TRUE)
    }
    
    avg_weights <- colMeans(gene_weights, na.rm = TRUE)
    sorted_genes <- names(sort(avg_weights, decreasing = TRUE))
    n_to_keep <- length(current_genes) - max(1, floor(length(current_genes) * elimination_rate))
    
    if (n_to_keep < 1) break
    current_genes <- sorted_genes[1:n_to_keep]
    step <- step + 1
    if (length(current_genes) <= 3) break
  }
  return(results)
}

svm_results <- svm_rfe_selection(X_train, y_train)
step_sel <- which.min(svm_results$cv_error)
all_methods[["SVM_RFE"]] <- svm_results$genes_at_step[[step_sel]]
method_criteria[["SVM_RFE"]] <- paste0("CV error最小点 (error=", round(min(svm_results$cv_error), 4), ")")

gene_ranks[["SVM_RFE"]] <- sort(svm_results$final_weights, decreasing = TRUE)

cat("SVM-RFE 筛选标准：", method_criteria[["SVM_RFE"]], "\n")
cat("SVM-RFE 选择基因数：", length(all_methods[["SVM_RFE"]]), "\n")

svm_plot_data <- data.frame(Variables = svm_results$n_features, CV_Error = svm_results$cv_error)
p_svm <- ggplot(svm_plot_data, aes(x = Variables, y = CV_Error)) +
  geom_line(color = "#2E8B57", size = 1) + 
  geom_point(color = "#2E8B57", size = 2) +
  geom_point(data = svm_plot_data[step_sel, ], color = "red", size = 4, shape = 17) +
  geom_vline(xintercept = svm_plot_data$Variables[step_sel], linetype = "dashed", color = "red", alpha = 0.5) +
  annotate("text", x = svm_plot_data$Variables[step_sel], y = max(svm_plot_data$CV_Error) * 0.9,
           label = paste0("Optimal: ", svm_plot_data$Variables[step_sel], " genes"), hjust = -0.1, color = "red") +
  labs(x = "Number of Variables", y = "CV Error", title = "A    SVM-RFE") +
  theme_classic() + theme(plot.title = element_text(size = 14, face = "bold"))
ggsave(file.path(output_dir, "00_SVM_RFE.png"), p_svm, width = 6, height = 5, dpi = 300)
ggsave(file.path(output_dir, "00_SVM_RFE.pdf"), p_svm, width = 6, height = 5)


X_scaled <- scale(X_train)
lr_pvals <- apply(X_scaled, 2, function(x) {
  tryCatch({
    fit <- glm(y_numeric ~ x, family = binomial)
    summary(fit)$coefficients[2, 4]
  }, error = function(e) NA)
})
lr_pvals <- lr_pvals[!is.na(lr_pvals)]

lr_padj <- p.adjust(lr_pvals, method = "BH")
lr_genes <- names(lr_padj)[lr_padj < 0.05]

if (length(lr_genes) < 3) {
  lr_genes <- names(lr_padj)[lr_padj < 0.1]
  method_criteria[["LR"]] <- "FDR (BH) < 0.1"
} else {
  method_criteria[["LR"]] <- "FDR (BH) < 0.05"
}

if (length(lr_genes) < 3) {
  lr_genes <- names(lr_pvals)[lr_pvals < 0.01]
  method_criteria[["LR"]] <- "Nominal p < 0.01"
}

all_methods[["LR"]] <- lr_genes


gene_ranks[["LR"]] <- sort(-log10(lr_pvals), decreasing = TRUE)

cat("LR 筛选标准：", method_criteria[["LR"]], "\n")
cat("LR 选择基因数：", length(all_methods[["LR"]]), "\n")


lr_df <- data.frame(Gene = names(lr_padj), Pval = lr_pvals[names(lr_padj)], FDR = lr_padj)
lr_df <- lr_df[order(lr_df$FDR), ]
lr_df$Significant <- lr_df$Gene %in% lr_genes
lr_plot <- lr_df[1:min(20, nrow(lr_df)), ]
lr_plot$Gene <- factor(lr_plot$Gene, levels = rev(lr_plot$Gene))

p_lr <- ggplot(lr_plot, aes(x = -log10(FDR), y = Gene, fill = Significant)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  scale_fill_manual(values = c("grey60", "#E74C3C")) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  labs(x = "-log10(FDR)", y = "", title = "B    Logistic Regression") +
  theme_classic() + theme(plot.title = element_text(size = 14, face = "bold"), legend.position = "none")
ggsave(file.path(output_dir, "00_LR.png"), p_lr, width = 6, height = 5, dpi = 300)
ggsave(file.path(output_dir, "00_LR.pdf"), p_lr, width = 6, height = 5)


set.seed(12345)
rf_model <- randomForest(x = X_train, y = y_train, ntree = 1000, importance = TRUE, localImp = FALSE)
oob_error <- rf_model$err.rate[nrow(rf_model$err.rate), "OOB"]
cat("RF OOB错误率：", round(oob_error, 3), "\n")

rf_imp <- importance(rf_model, type = 1, scale = TRUE)
rf_zscore <- rf_imp[, 1]
rf_genes <- names(rf_zscore)[rf_zscore > 5.5]

if (length(rf_genes) < 3) {
  rf_genes <- names(rf_zscore)[rf_zscore > 2]
  method_criteria[["RF"]] <- "Z-score > 2 (p < 0.05)"
} else {
  method_criteria[["RF"]] <- "Z-score > 5.5"
}

if (length(rf_genes) < 3) {
  rf_genes <- names(rf_zscore)[rf_zscore > 1.5]
  method_criteria[["RF"]] <- "Z-score > 1.5 (p < 0.067)"
}

all_methods[["RF"]] <- rf_genes
gene_ranks[["RF"]] <- sort(rf_zscore, decreasing = TRUE)

cat("RF 筛选标准：", method_criteria[["RF"]], "\n")
cat("RF 选择基因数：", length(all_methods[["RF"]]), "\n")

rf_df <- data.frame(Gene = names(rf_zscore), Zscore = rf_zscore)
rf_df <- rf_df[order(-rf_df$Zscore), ]
rf_df$Significant <- rf_df$Gene %in% rf_genes
rf_plot <- rf_df[1:min(20, nrow(rf_df)), ]
rf_plot$Gene <- factor(rf_plot$Gene, levels = rf_plot$Gene)

p_rf <- ggplot(rf_plot, aes(x = Gene, y = Zscore, fill = Significant)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  scale_fill_manual(values = c("grey60", "#DAA520")) +
  geom_hline(yintercept = 5.5, linetype = "dashed", color = "red") +
  annotate("text", x = nrow(rf_plot), y = 5.7, label = "Z = 5.5", color = "red", hjust = 1) +
  labs(x = "Variables", y = "Z-score (MeanDecreaseAccuracy)", title = "C    Random Forest") +
  theme_classic() + 
  theme(plot.title = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
ggsave(file.path(output_dir, "00_RF.png"), p_rf, width = 8, height = 5, dpi = 300)
ggsave(file.path(output_dir, "00_RF.pdf"), p_rf, width = 8, height = 5)

all_selected_genes <- unique(unlist(all_methods))
cat("被至少一种方法选中的基因总数：", length(all_selected_genes), "\n")

gene_scores <- data.frame(Gene = all_selected_genes, stringsAsFactors = FALSE)


gene_scores$Votes <- sapply(gene_scores$Gene, function(g) {
  sum(sapply(all_methods, function(m) g %in% m))
})

for (method in names(gene_ranks)) {
  ranks <- gene_ranks[[method]]
  
  normalized_scores <- (ranks - min(ranks)) / (max(ranks) - min(ranks) + 1e-10)
  gene_scores[[paste0(method, "_score")]] <- sapply(gene_scores$Gene, function(g) {
    if (g %in% names(normalized_scores)) normalized_scores[g] else 0
  })
}

gene_scores$Total_Score <- gene_scores$Votes * 2 + 
  gene_scores$SVM_RFE_score + 
  gene_scores$LR_score + 
  gene_scores$RF_score

gene_scores <- gene_scores[order(-gene_scores$Total_Score, -gene_scores$Votes), ]

cat("\n基因综合评分（Top 10）：\n")
print(head(gene_scores, 10))

write.csv(gene_scores, file.path(output_dir, "ML_gene_scores_all.csv"), row.names = FALSE)

summary_df <- data.frame(
  Method = names(all_methods),
  N_Genes = sapply(all_methods, length),
  Criteria = sapply(names(all_methods), function(m) method_criteria[[m]]),
  Genes = sapply(all_methods, function(x) paste(head(x, 5), collapse = ", "))
)
summary_df$Genes <- ifelse(summary_df$N_Genes > 5, paste0(summary_df$Genes, ", ..."), summary_df$Genes)

print(summary_df, row.names = FALSE)
write.csv(summary_df, file.path(output_dir, "ML_methods_summary.csv"), row.names = FALSE)


library(VennDiagram)
library(grid)

# ── 三方法交集，最多保留5个基因 ──────────────────────────────────────
intersection_3methods <- Reduce(intersect, list(
  all_methods[["SVM_RFE"]],
  all_methods[["LR"]],
  all_methods[["RF"]]
))

cat("三方法交集基因数：", length(intersection_3methods), "\n")
if (length(intersection_3methods) > 0) {
  cat("交集基因：", paste(intersection_3methods, collapse = ", "), "\n")
}

if (length(intersection_3methods) == 0) {
  cat("三方法交集为空，使用被至少2种方法选中的基因\n")
  all_selected <- unlist(all_methods)
  gene_freq <- sort(table(all_selected), decreasing = TRUE)
  intersection_3methods <- names(gene_freq)[gene_freq >= 2]
  cat("被至少2种方法选中的基因：", paste(intersection_3methods, collapse = ", "), "\n")
}

# 按综合评分排序后截取前5个
intersection_3methods <- intersection_3methods[
  order(match(intersection_3methods, gene_scores$Gene))
][1:min(5, length(intersection_3methods))]

cat("最终用于分析的基因：", paste(intersection_3methods, collapse = ", "), "\n")

# 保存交集基因
write.csv(data.frame(Gene = intersection_3methods),
          file.path(output_dir, "KEY_GENES_3methods_intersection.csv"), row.names = FALSE)

# 保存综合评分中对应的前5行
write.csv(gene_scores[gene_scores$Gene %in% intersection_3methods, ],
          file.path(output_dir, "KEY_GENES_top5.csv"), row.names = FALSE)

# Venn图：各方法中属于最终基因的部分
venn_list <- list(
  SVM_RFE = intersect(all_methods[["SVM_RFE"]], intersection_3methods),
  LR      = intersect(all_methods[["LR"]],      intersection_3methods),
  RF      = intersect(all_methods[["RF"]],       intersection_3methods)
)

venn_colors <- c("#E74C3C", "#3498DB", "#2ECC71")

venn.plot <- venn.diagram(
  x = venn_list,
  filename = NULL,
  fill = venn_colors,
  alpha = 0.5,
  cex = 1.8,
  cat.cex = 1.4,
  cat.fontface = "bold",
  cat.pos = c(-30, 30, 180),
  cat.dist = c(0.05, 0.05, 0.05),
  main = "Key Genes in Three ML Methods",
  main.cex = 1.6,
  main.fontface = "bold",
  sub = paste0("Key genes: ", paste(intersection_3methods, collapse = ", ")),
  sub.cex = 1.0
)

png(file.path(output_dir, "00_Venn_top5_genes.png"), width = 8, height = 8, units = "in", res = 300)
grid.newpage()
grid.draw(venn.plot)
dev.off()

pdf(file.path(output_dir, "00_Venn_top5_genes.pdf"), width = 8, height = 8)
grid.newpage()
grid.draw(venn.plot)
dev.off()

# 全方法Venn图（所有筛选基因，不限制数量）
venn_list_all <- list(
  SVM_RFE = all_methods[["SVM_RFE"]],
  LR = all_methods[["LR"]],
  RF = all_methods[["RF"]]
)

venn.plot.all <- venn.diagram(
  x = venn_list_all,
  filename = NULL,
  fill = venn_colors,
  alpha = 0.5,
  cex = 1.8,
  cat.cex = 1.4,
  cat.fontface = "bold",
  cat.pos = c(-30, 30, 180),
  cat.dist = c(0.05, 0.05, 0.05),
  main = "Gene Selection by Three ML Methods",
  main.cex = 1.6,
  main.fontface = "bold"
)

png(file.path(output_dir, "00_Venn_3methods_all.png"), width = 8, height = 8, units = "in", res = 300)
grid.newpage()
grid.draw(venn.plot.all)
dev.off()

pdf(file.path(output_dir, "00_Venn_3methods_all.pdf"), width = 8, height = 8)
grid.newpage()
grid.draw(venn.plot.all)
dev.off()

# ── 后续所有分析均使用截取后的 intersection_3methods ─────────────────
best_genes <- intersection_3methods

key_genes <- best_genes
if (length(key_genes) == 0) {
  cat("交集为空，使用出现频率最高的基因\n")
  all_selected <- unlist(all_methods)
  gene_freq <- sort(table(all_selected), decreasing = TRUE)
  key_genes <- names(gene_freq)[1:min(5, length(gene_freq))]
}

valid_key_genes <- intersect(key_genes, colnames(train_data))
cat("用于后续ROC和表达分析的基因：", paste(valid_key_genes, collapse = ", "), "\n")

roc_results_train <- list()
roc_results_valid <- list()
p_values_train <- list()
p_values_valid <- list()
direction_consistent <- c()

for (gene in valid_key_genes) {
  roc_train <- roc(train_data$Group, train_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
  auc_train <- as.numeric(auc(roc_train))
  if (auc_train < 0.5) {
    roc_train <- roc(train_data$Group, train_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
    auc_train <- as.numeric(auc(roc_train))
  }
  roc_results_train[[gene]] <- roc_train
  p_values_train[[gene]] <- wilcox.test(train_data[[gene]] ~ train_data$Group, exact = FALSE)$p.value
  
  cat(gene, "- 训练集AUC:", round(auc_train, 3), 
      ", P值:", formatC(p_values_train[[gene]], format = "e", digits = 2), "\n")
  
  if (valid_data_available && gene %in% colnames(valid_data)) {
    roc_valid <- roc(valid_data$Group, valid_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
    auc_valid <- as.numeric(auc(roc_valid))
    if (auc_valid < 0.5) {
      roc_valid <- roc(valid_data$Group, valid_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
      auc_valid <- as.numeric(auc(roc_valid))
    }
    roc_results_valid[[gene]] <- roc_valid
    p_values_valid[[gene]] <- wilcox.test(valid_data[[gene]] ~ valid_data$Group, exact = FALSE)$p.value
    
    train_dir <- sign(mean(train_data[[gene]][train_data$Group == "Disease"]) - 
                        mean(train_data[[gene]][train_data$Group == "Normal"]))
    valid_dir <- sign(mean(valid_data[[gene]][valid_data$Group == "Disease"]) - 
                        mean(valid_data[[gene]][valid_data$Group == "Normal"]))
    direction_consistent[gene] <- (train_dir == valid_dir)
    
    cat("       验证集AUC:", round(auc_valid, 3), 
        ", P值:", formatC(p_values_valid[[gene]], format = "e", digits = 2),
        ", 方向一致:", direction_consistent[gene], "\n")
  }
}

adjusted_p_train <- p.adjust(unlist(p_values_train), method = "BH")
names(adjusted_p_train) <- names(p_values_train)

if (length(p_values_valid) > 0) {
  adjusted_p_valid <- p.adjust(unlist(p_values_valid), method = "BH")
  names(adjusted_p_valid) <- names(p_values_valid)
}

library(pROC)
library(ggplot2)
library(cowplot)

roc_plots_train <- list()
auc_train_list <- list()

for (gene in valid_key_genes) {
  roc_obj <- roc(train_data$Group, train_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  if (auc_val < 0.5) {
    roc_obj <- roc(train_data$Group, train_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
  }
  
  auc_train_list[[gene]] <- auc_val
  ci_obj <- ci.auc(roc_obj, quiet = TRUE)
  
  roc_df <- data.frame(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities
  )
  roc_df <- roc_df[order(roc_df$FPR, roc_df$TPR), ]
  
  p <- ggplot(roc_df, aes(x = FPR, y = TPR)) +
    geom_step(color = "#E74C3C", linewidth = 1.2, direction = "vh") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    annotate("text", x = 0.55, y = 0.25, hjust = 0, size = 3.5,
             label = paste0("AUC = ", round(auc_val, 3), 
                            "\n95%CI: ", round(ci_obj[1], 3), "-", round(ci_obj[3], 3))) +
    labs(x = "1 - Specificity", y = "Sensitivity", title = gene) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_classic() +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9)
    )
  
  roc_plots_train[[gene]] <- p
}

n_genes <- length(valid_key_genes)
n_col <- min(5, n_genes) 
n_row <- ceiling(n_genes / n_col)

p_train_combined <- plot_grid(
  plotlist = roc_plots_train,
  ncol = n_col,
  nrow = n_row,
  labels = "AUTO",
  label_size = 14
)

title_train <- ggdraw() + 
  draw_label("ROC Curves - Training Set (GSE108110)", fontface = "bold", size = 16)

p_train_final <- plot_grid(title_train, p_train_combined, ncol = 1, rel_heights = c(0.08, 1))

ggsave(file.path(output_dir, "05_ROC_Train_combined.png"), p_train_final, 
       width = 4 * n_col, height = 4 * n_row + 0.5, dpi = 300)
ggsave(file.path(output_dir, "05_ROC_Train_combined.pdf"), p_train_final, 
       width = 4 * n_col, height = 4 * n_row + 0.5)

cat("训练集ROC组合图已保存\n")

if (valid_data_available) {
  roc_plots_valid <- list()
  auc_valid_list <- list()
  
  valid_key_genes_available <- intersect(valid_key_genes, colnames(valid_data))
  
  for (gene in valid_key_genes_available) {
    roc_obj <- roc(valid_data$Group, valid_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
    
    if (auc_val < 0.5) {
      roc_obj <- roc(valid_data$Group, valid_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
      auc_val <- as.numeric(auc(roc_obj))
    }
    
    auc_valid_list[[gene]] <- auc_val
    ci_obj <- ci.auc(roc_obj, quiet = TRUE)
    
    roc_df <- data.frame(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities
    )
    roc_df <- roc_df[order(roc_df$FPR, roc_df$TPR), ]
    
    p <- ggplot(roc_df, aes(x = FPR, y = TPR)) +
      geom_step(color = "#3498DB", linewidth = 1.2, direction = "vh") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
      annotate("text", x = 0.55, y = 0.25, hjust = 0, size = 3.5,
               label = paste0("AUC = ", round(auc_val, 3), 
                              "\n95%CI: ", round(ci_obj[1], 3), "-", round(ci_obj[3], 3))) +
      labs(x = "1 - Specificity", y = "Sensitivity", title = gene) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      theme_classic() +
      theme(
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 9)
      )
    
    roc_plots_valid[[gene]] <- p
  }
  
  n_genes_valid <- length(valid_key_genes_available)
  n_col_valid <- min(5, n_genes_valid)
  n_row_valid <- ceiling(n_genes_valid / n_col_valid)
  
  p_valid_combined <- plot_grid(
    plotlist = roc_plots_valid,
    ncol = n_col_valid,
    nrow = n_row_valid,
    labels = "AUTO",
    label_size = 14
  )
  
  title_valid <- ggdraw() + 
    draw_label("ROC Curves - Validation Set (GSE53795)", fontface = "bold", size = 16)
  
  p_valid_final <- plot_grid(title_valid, p_valid_combined, ncol = 1, rel_heights = c(0.08, 1))
  
  ggsave(file.path(output_dir, "05_ROC_Valid_combined.png"), p_valid_final, 
         width = 4 * n_col_valid, height = 4 * n_row_valid + 0.5, dpi = 300)
  ggsave(file.path(output_dir, "05_ROC_Valid_combined.pdf"), p_valid_final, 
         width = 4 * n_col_valid, height = 4 * n_row_valid + 0.5)
  
  cat("验证集ROC组合图已保存\n")
}


library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)

train_plot_data <- train_data[, c(valid_key_genes, "Group")]
train_long <- pivot_longer(train_plot_data, cols = all_of(valid_key_genes), 
                           names_to = "Gene", values_to = "Expression")
train_long$Gene <- factor(train_long$Gene, levels = valid_key_genes)

get_signif_label <- function(p) {
  if (p < 0.001) return("***")
  else if (p < 0.01) return("**")
  else if (p < 0.05) return("*")
  else return("ns")
}

signif_train <- data.frame(
  Gene = factor(valid_key_genes, levels = valid_key_genes),
  label = sapply(valid_key_genes, function(g) get_signif_label(p_values_train[[g]])),
  p_value = sapply(valid_key_genes, function(g) p_values_train[[g]])
)

y_positions <- train_long %>%
  group_by(Gene) %>%
  summarise(y_pos = max(Expression) * 1.05, .groups = "drop")
signif_train <- merge(signif_train, y_positions, by = "Gene")
signif_train$Gene <- factor(signif_train$Gene, levels = valid_key_genes)

format_pval <- function(p) {
  if (p < 0.001) return(sprintf("P = %.2e", p))
  else if (p < 0.01) return(sprintf("P = %.3f", p))
  else return(sprintf("P = %.2f", p))
}
signif_train$p_label <- sapply(signif_train$p_value, format_pval)

p_train_violin <- ggplot(train_long, aes(x = Group, y = Expression, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  facet_wrap(~ Gene, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Normal" = "#3498DB", "Disease" = "#E74C3C"),
                    labels = c("Normal" = "Control", "Disease" = "Disease")) +
  geom_text(data = signif_train, aes(x = 1.5, y = y_pos, label = p_label),
            inherit.aes = FALSE, size = 3.5, color = "black") +
  
  geom_text(data = signif_train, aes(x = 1.5, y = y_pos * 1.08, label = label),
            inherit.aes = FALSE, size = 5, color = "black") +
  labs(x = "", y = "Expression", title = "Expression in GSE108110 (Training)") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(output_dir, "06_Expression_Train_all_violin.png"), p_train_violin, 
       width = 3 * length(valid_key_genes), height = 5, dpi = 300)
ggsave(file.path(output_dir, "06_Expression_Train_all_violin.pdf"), p_train_violin, 
       width = 3 * length(valid_key_genes), height = 5)

if (valid_data_available) {
  valid_key_genes_available <- intersect(valid_key_genes, colnames(valid_data))
  
  valid_plot_data <- valid_data[, c(valid_key_genes_available, "Group")]
  valid_long <- pivot_longer(valid_plot_data, cols = all_of(valid_key_genes_available), 
                             names_to = "Gene", values_to = "Expression")
  valid_long$Gene <- factor(valid_long$Gene, levels = valid_key_genes_available)
  
  p_valid_violin <- ggplot(valid_long, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(trim = FALSE, alpha = 0.8) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    facet_wrap(~ Gene, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c("Normal" = "#3498DB", "Disease" = "#E74C3C"),
                      labels = c("Normal" = "Control", "Disease" = "Disease")) +
    stat_compare_means(method = "wilcox.test", label = "p.signif", 
                       label.x = 1.5, label.y.npc = 0.95, size = 5) +
    labs(x = "", y = "Expression", title = "Expression in GSE53795 (Validation)") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_rect(fill = "white", color = "black"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  ggsave(file.path(output_dir, "06_Expression_Valid_all_violin.png"), p_valid_violin, 
         width = 3 * length(valid_key_genes_available), height = 5, dpi = 300)
  ggsave(file.path(output_dir, "06_Expression_Valid_all_violin.pdf"), p_valid_violin, 
         width = 3 * length(valid_key_genes_available), height = 5)
}

if (valid_data_available) {
  library(cowplot)
  
  p_combined_violin <- plot_grid(p_train_violin, p_valid_violin, 
                                 ncol = 1, align = "v", axis = "lr",
                                 rel_heights = c(1, 1))
  
  ggsave(file.path(output_dir, "06_Expression_Combined_violin.png"), p_combined_violin, 
         width = 3 * length(valid_key_genes), height = 10, dpi = 300)
  ggsave(file.path(output_dir, "06_Expression_Combined_violin.pdf"), p_combined_violin, 
         width = 3 * length(valid_key_genes), height = 10)
}

cat("小提琴图已保存\n")

summary_df <- data.frame(
  Gene = valid_key_genes,
  AUC_Train = sapply(valid_key_genes, function(g) round(as.numeric(auc(roc_results_train[[g]])), 3)),
  P_Train = sapply(valid_key_genes, function(g) formatC(p_values_train[[g]], format = "e", digits = 2)),
  P_Train_Adj = sapply(valid_key_genes, function(g) formatC(adjusted_p_train[g], format = "e", digits = 2))
)

if (valid_data_available && length(roc_results_valid) > 0) {
  summary_df$AUC_Valid <- sapply(valid_key_genes, function(g)
    if (g %in% names(roc_results_valid)) round(as.numeric(auc(roc_results_valid[[g]])), 3) else NA)
  summary_df$P_Valid <- sapply(valid_key_genes, function(g)
    if (g %in% names(p_values_valid)) formatC(p_values_valid[[g]], format = "e", digits = 2) else NA)
  summary_df$P_Valid_Adj <- sapply(valid_key_genes, function(g)
    if (g %in% names(adjusted_p_valid)) formatC(adjusted_p_valid[g], format = "e", digits = 2) else NA)
  summary_df$Direction_Consistent <- sapply(valid_key_genes, function(g)
    if (g %in% names(direction_consistent)) direction_consistent[g] else NA)
}

write.csv(summary_df, file.path(output_dir, "Key_genes_ROC_summary.csv"), row.names = FALSE)


key_genes <- best_genes
valid_key_genes <- intersect(key_genes, colnames(train_data))
cat("用于ROC分析的基因：", paste(valid_key_genes, collapse = ", "), "\n")

roc_results_train <- list()
roc_results_valid <- list()
p_values_train <- list()
p_values_valid <- list()
direction_consistent <- c()

for (gene in valid_key_genes) {
  
  roc_train <- roc(train_data$Group, train_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
  auc_train <- as.numeric(auc(roc_train))
  if (auc_train < 0.5) {
    roc_train <- roc(train_data$Group, train_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
    auc_train <- as.numeric(auc(roc_train))
  }
  roc_results_train[[gene]] <- roc_train
  p_values_train[[gene]] <- wilcox.test(train_data[[gene]] ~ train_data$Group, exact = FALSE)$p.value
  
  cat(gene, "- 训练集AUC:", round(auc_train, 3), 
      ", P值:", formatC(p_values_train[[gene]], format = "e", digits = 2), "\n")
  
  if (valid_data_available && gene %in% colnames(valid_data)) {
    roc_valid <- roc(valid_data$Group, valid_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
    auc_valid <- as.numeric(auc(roc_valid))
    if (auc_valid < 0.5) {
      roc_valid <- roc(valid_data$Group, valid_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
      auc_valid <- as.numeric(auc(roc_valid))
    }
    roc_results_valid[[gene]] <- roc_valid
    p_values_valid[[gene]] <- wilcox.test(valid_data[[gene]] ~ valid_data$Group, exact = FALSE)$p.value
    
    train_dir <- sign(mean(train_data[[gene]][train_data$Group == "Disease"]) - 
                        mean(train_data[[gene]][train_data$Group == "Normal"]))
    valid_dir <- sign(mean(valid_data[[gene]][valid_data$Group == "Disease"]) - 
                        mean(valid_data[[gene]][valid_data$Group == "Normal"]))
    direction_consistent[gene] <- (train_dir == valid_dir)
    
    cat("       验证集AUC:", round(auc_valid, 3), 
        ", P值:", formatC(p_values_valid[[gene]], format = "e", digits = 2),
        ", 方向一致:", direction_consistent[gene], "\n")
  }
}

adjusted_p_train <- p.adjust(unlist(p_values_train), method = "BH")
names(adjusted_p_train) <- names(p_values_train)

if (length(p_values_valid) > 0) {
  adjusted_p_valid <- p.adjust(unlist(p_values_valid), method = "BH")
  names(adjusted_p_valid) <- names(p_values_valid)
}

library(pROC)
library(ggplot2)
library(RColorBrewer)

n_genes <- length(valid_key_genes)
if (n_genes <= 8) {
  gene_colors <- brewer.pal(max(3, n_genes), "Set1")[1:n_genes]
} else {
  gene_colors <- colorRampPalette(brewer.pal(8, "Set1"))(n_genes)
}
names(gene_colors) <- valid_key_genes

roc_train_list <- list()
auc_train_list <- list()

for (gene in valid_key_genes) {
  roc_obj <- roc(train_data$Group, train_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  if (auc_val < 0.5) {
    roc_obj <- roc(train_data$Group, train_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
  }
  
  roc_train_list[[gene]] <- roc_obj
  auc_train_list[[gene]] <- auc_val
}

train_roc_df <- data.frame()
for (gene in valid_key_genes) {
  roc_obj <- roc_train_list[[gene]]
  df <- data.frame(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities,
    Gene = gene
  )
  df <- df[order(df$FPR, df$TPR), ]
  train_roc_df <- rbind(train_roc_df, df)
}

legend_labels_train <- sapply(valid_key_genes, function(g) {
  paste0(g, " (AUC = ", round(auc_train_list[[g]], 3), ")")
})

p_roc_train_all <- ggplot(train_roc_df, aes(x = FPR, y = TPR, color = Gene)) +
  geom_step(linewidth = 1.2, direction = "vh") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = gene_colors, labels = legend_labels_train) +
  labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", 
       title = "ROC Curves - Training Set (GSE108110)",
       color = "Gene") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold")
  )

ggsave(file.path(output_dir, "05_ROC_Train_all.png"), p_roc_train_all, 
       width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "05_ROC_Train_all.pdf"), p_roc_train_all, 
       width = 8, height = 6)

cat("训练集ROC总图已保存\n")

if (valid_data_available) {
  roc_valid_list <- list()
  auc_valid_list <- list()
  
  valid_key_genes_available <- intersect(valid_key_genes, colnames(valid_data))
  
  for (gene in valid_key_genes_available) {
    roc_obj <- roc(valid_data$Group, valid_data[[gene]], levels = c("Normal", "Disease"), quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
    
    if (auc_val < 0.5) {
      roc_obj <- roc(valid_data$Group, valid_data[[gene]], levels = c("Disease", "Normal"), quiet = TRUE)
      auc_val <- as.numeric(auc(roc_obj))
    }
    
    roc_valid_list[[gene]] <- roc_obj
    auc_valid_list[[gene]] <- auc_val
  }
  
  valid_roc_df <- data.frame()
  for (gene in valid_key_genes_available) {
    roc_obj <- roc_valid_list[[gene]]
    df <- data.frame(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities,
      Gene = gene
    )
    df <- df[order(df$FPR, df$TPR), ]
    valid_roc_df <- rbind(valid_roc_df, df)
  }
  
  legend_labels_valid <- sapply(valid_key_genes_available, function(g) {
    paste0(g, " (AUC = ", round(auc_valid_list[[g]], 3), ")")
  })
  
  p_roc_valid_all <- ggplot(valid_roc_df, aes(x = FPR, y = TPR, color = Gene)) +
    geom_step(linewidth = 1.2, direction = "vh") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    scale_color_manual(values = gene_colors[valid_key_genes_available], 
                       labels = legend_labels_valid) +
    labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", 
         title = "ROC Curves - Validation Set (GSE53795)",
         color = "Gene") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_classic() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11, face = "bold")
    )
  
  ggsave(file.path(output_dir, "05_ROC_Valid_all.png"), p_roc_valid_all, 
         width = 8, height = 6, dpi = 300)
  ggsave(file.path(output_dir, "05_ROC_Valid_all.pdf"), p_roc_valid_all, 
         width = 8, height = 6)
  
  cat("验证集ROC总图已保存\n")
  
  library(cowplot)
  
  p_roc_combined <- plot_grid(
    p_roc_train_all + theme(legend.position = "bottom") + 
      guides(color = guide_legend(nrow = 2)),
    p_roc_valid_all + theme(legend.position = "bottom") + 
      guides(color = guide_legend(nrow = 2)),
    ncol = 2, 
    labels = c("A", "B"),
    label_size = 16
  )
  
  ggsave(file.path(output_dir, "05_ROC_Combined.png"), p_roc_combined, 
         width = 14, height = 7, dpi = 300)
  ggsave(file.path(output_dir, "05_ROC_Combined.pdf"), p_roc_combined, 
         width = 14, height = 7)
  
  cat("训练集+验证集ROC组合图已保存\n")
}


auc_summary <- data.frame(
  Gene = valid_key_genes,
  AUC_Train = sapply(valid_key_genes, function(g) round(auc_train_list[[g]], 3)),
  AUC_Valid = sapply(valid_key_genes, function(g) {
    if (g %in% names(auc_valid_list)) round(auc_valid_list[[g]], 3) else NA
  })
)

print(auc_summary)
write.csv(auc_summary, file.path(output_dir, "05_AUC_summary.csv"), row.names = FALSE)

library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)
train_data$Group <- train_group$Group[match(rownames(train_data), train_group$Sample)]
train_data$Group <- ifelse(train_data$Group == "Disease", "Scar",
                           ifelse(train_data$Group == "Normal", "Non-scar", train_data$Group))
train_data$Group <- factor(train_data$Group, levels = c("Non-scar", "Scar"))

print(table(train_data$Group, useNA = "always"))

if (valid_data_available) {
  valid_data$Group <- as.character(valid_data$Group)
  valid_data$Group <- ifelse(valid_data$Group == "Disease", "Scar",
                             ifelse(valid_data$Group == "Normal", "Non-scar", valid_data$Group))
  valid_data$Group <- factor(valid_data$Group, levels = c("Non-scar", "Scar"))
  
  cat("验证集分组（转换后）：\n")
  print(table(valid_data$Group, useNA = "always"))
}


get_signif_label <- function(p) {
  if (p < 0.001) return("***")
  else if (p < 0.01) return("**")
  else if (p < 0.05) return("*")
  else return("ns")
}

format_pval <- function(p) {
  if (p < 0.001) return(sprintf("P = %.2e", p))
  else if (p < 0.01) return(sprintf("P = %.3f", p))
  else return(sprintf("P = %.2f", p))
}

train_data_plot <- train_data[!is.na(train_data$Group), ]
cat("训练集绑图样本数：", nrow(train_data_plot), "\n")

train_plot_data <- train_data_plot[, c(valid_key_genes, "Group")]
train_long <- pivot_longer(train_plot_data, cols = all_of(valid_key_genes), 
                           names_to = "Gene", values_to = "Expression")
train_long$Gene <- factor(train_long$Gene, levels = valid_key_genes)

p_values_train_plot <- list()
for (gene in valid_key_genes) {
  p_values_train_plot[[gene]] <- wilcox.test(
    train_data_plot[[gene]] ~ train_data_plot$Group, 
    exact = FALSE
  )$p.value
}

signif_train <- data.frame(
  Gene = factor(valid_key_genes, levels = valid_key_genes),
  label = sapply(valid_key_genes, function(g) get_signif_label(p_values_train_plot[[g]])),
  p_value = sapply(valid_key_genes, function(g) p_values_train_plot[[g]])
)

y_positions_train <- train_long %>%
  group_by(Gene) %>%
  summarise(y_pos = max(Expression) * 1.05, .groups = "drop")
signif_train <- merge(signif_train, y_positions_train, by = "Gene")
signif_train$Gene <- factor(signif_train$Gene, levels = valid_key_genes)
signif_train$p_label <- sapply(signif_train$p_value, format_pval)

p_train_violin <- ggplot(train_long, aes(x = Group, y = Expression, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  facet_wrap(~ Gene, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Non-scar" = "#3498DB", "Scar" = "#E74C3C")) +
  geom_text(data = signif_train, aes(x = 1.5, y = y_pos, label = p_label),
            inherit.aes = FALSE, size = 3.5, color = "black") +
  geom_text(data = signif_train, aes(x = 1.5, y = y_pos * 1.08, label = label),
            inherit.aes = FALSE, size = 5, color = "black") +
  labs(x = "", y = "Expression", title = "Expression in GSE108110 (Training)") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(output_dir, "06_Expression_Train_all_violin.png"), p_train_violin, 
       width = 3 * length(valid_key_genes), height = 5, dpi = 300)
ggsave(file.path(output_dir, "06_Expression_Train_all_violin.pdf"), p_train_violin, 
       width = 3 * length(valid_key_genes), height = 5)

cat("训练集小提琴图已保存\n")

if (valid_data_available) {
  valid_data_plot <- valid_data[!is.na(valid_data$Group), ]
  valid_key_genes_available <- intersect(valid_key_genes, colnames(valid_data_plot))
  cat("验证集绑图样本数：", nrow(valid_data_plot), "\n")
  
  valid_plot_data <- valid_data_plot[, c(valid_key_genes_available, "Group")]
  valid_long <- pivot_longer(valid_plot_data, cols = all_of(valid_key_genes_available), 
                             names_to = "Gene", values_to = "Expression")
  valid_long$Gene <- factor(valid_long$Gene, levels = valid_key_genes_available)
  
  p_values_valid_plot <- list()
  for (gene in valid_key_genes_available) {
    p_values_valid_plot[[gene]] <- wilcox.test(
      valid_data_plot[[gene]] ~ valid_data_plot$Group, 
      exact = FALSE
    )$p.value
  }
  
  signif_valid <- data.frame(
    Gene = factor(valid_key_genes_available, levels = valid_key_genes_available),
    label = sapply(valid_key_genes_available, function(g) get_signif_label(p_values_valid_plot[[g]])),
    p_value = sapply(valid_key_genes_available, function(g) p_values_valid_plot[[g]])
  )
  
  y_positions_valid <- valid_long %>%
    group_by(Gene) %>%
    summarise(y_pos = max(Expression) * 1.05, .groups = "drop")
  signif_valid <- merge(signif_valid, y_positions_valid, by = "Gene")
  signif_valid$Gene <- factor(signif_valid$Gene, levels = valid_key_genes_available)
  signif_valid$p_label <- sapply(signif_valid$p_value, format_pval)
  
  p_valid_violin <- ggplot(valid_long, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(trim = FALSE, alpha = 0.8) +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    facet_wrap(~ Gene, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c("Non-scar" = "#3498DB", "Scar" = "#E74C3C")) +
    geom_text(data = signif_valid, aes(x = 1.5, y = y_pos, label = p_label),
              inherit.aes = FALSE, size = 3.5, color = "black") +
    geom_text(data = signif_valid, aes(x = 1.5, y = y_pos * 1.08, label = label),
              inherit.aes = FALSE, size = 5, color = "black") +
    labs(x = "", y = "Expression", title = "Expression in GSE53795 (Validation)") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_rect(fill = "white", color = "black"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  ggsave(file.path(output_dir, "06_Expression_Valid_all_violin.png"), p_valid_violin, 
         width = 3 * length(valid_key_genes_available), height = 5, dpi = 300)
  ggsave(file.path(output_dir, "06_Expression_Valid_all_violin.pdf"), p_valid_violin, 
         width = 3 * length(valid_key_genes_available), height = 5)
  
  cat("验证集小提琴图已保存\n")
  
  p_combined_violin <- plot_grid(p_train_violin, p_valid_violin, 
                                 ncol = 1, align = "v", axis = "lr",
                                 rel_heights = c(1, 1))
  
  ggsave(file.path(output_dir, "06_Expression_Combined_violin.png"), p_combined_violin, 
         width = 3 * length(valid_key_genes), height = 10, dpi = 300)
  ggsave(file.path(output_dir, "06_Expression_Combined_violin.pdf"), p_combined_violin, 
         width = 3 * length(valid_key_genes), height = 10)
  
  cat("组合小提琴图已保存\n")
}

cat("小提琴图绘制完成！\n")


summary_df <- data.frame(
  Gene = valid_key_genes,
  AUC_Train = sapply(valid_key_genes, function(g) round(as.numeric(auc(roc_results_train[[g]])), 3)),
  P_Train = sapply(valid_key_genes, function(g) formatC(p_values_train[[g]], format = "e", digits = 2)),
  P_Train_Adj = sapply(valid_key_genes, function(g) formatC(adjusted_p_train[g], format = "e", digits = 2))
)

if (valid_data_available && length(roc_results_valid) > 0) {
  summary_df$AUC_Valid <- sapply(valid_key_genes, function(g)
    if (g %in% names(roc_results_valid)) round(as.numeric(auc(roc_results_valid[[g]])), 3) else NA)
  summary_df$P_Valid <- sapply(valid_key_genes, function(g)
    if (g %in% names(p_values_valid)) formatC(p_values_valid[[g]], format = "e", digits = 2) else NA)
  summary_df$P_Valid_Adj <- sapply(valid_key_genes, function(g)
    if (g %in% names(adjusted_p_valid)) formatC(adjusted_p_valid[g], format = "e", digits = 2) else NA)
  summary_df$Direction_Consistent <- sapply(valid_key_genes, function(g)
    if (g %in% names(direction_consistent)) direction_consistent[g] else NA)
}

write.csv(summary_df, file.path(output_dir, "Key_genes_ROC_summary.csv"), row.names = FALSE)