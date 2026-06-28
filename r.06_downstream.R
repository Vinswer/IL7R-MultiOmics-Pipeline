rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output_dir <- file.path(ORIGINAL_DIR, "06_downstream")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

setwd(ORIGINAL_DIR)

library(multiMiR)
library(psych)
library(clusterProfiler)
library(org.Hs.eg.db)
library(msigdbr)
library(ggplot2)
library(dplyr)
library(GEOquery)
library(enrichplot)

key_genes_file <- file.path(ORIGINAL_DIR, "05_ML/KEY_GENES_3methods_intersection.csv")
if (file.exists(key_genes_file)) {
  key_genes_df <- read.csv(key_genes_file, header = TRUE, stringsAsFactors = FALSE)
  key_genes <- key_genes_df[[1]] 
  key_genes <- key_genes[key_genes != "" & !is.na(key_genes)]
  cat("成功读取", length(key_genes), "个关键基因:", paste(key_genes, collapse = ", "), "\n")
}

tf_genesets <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:GTRD")
if (nrow(tf_genesets) == 0) {
  tf_genesets <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:TFT_Legacy")
}
cat("加载了", length(unique(tf_genesets$gs_name)), "个TF基因集\n")

tf_names <- unique(tf_genesets$gs_name)

overlap_list <- lapply(tf_names, function(tf) {
  targets <- tf_genesets$gene_symbol[tf_genesets$gs_name == tf]
  overlap <- intersect(key_genes, targets)
  
  if (length(overlap) > 0) {
    return(data.frame(
      TF_geneset = tf,
      TF = sapply(strsplit(tf, "_"), `[`, 1),
      Overlap_count = length(overlap),
      Overlap_genes = paste(overlap, collapse = ", "),
      Total_targets = length(targets),
      Overlap_ratio = round(length(overlap) / length(key_genes), 4),
      stringsAsFactors = FALSE
    ))
  }
  return(NULL)
})

tf_results <- do.call(rbind, Filter(Negate(is.null), overlap_list))
tf_results <- tf_results %>% arrange(desc(Overlap_count), desc(Overlap_ratio))

write.csv(tf_results, file.path(output_dir, "01_TF_prediction_MSigDB.csv"), row.names = FALSE)

library(tidyverse)
library(tidygraph)
library(ggraph)
library(igraph)

tf_file <- file.path(output_dir, "01_TF_prediction_MSigDB.csv")

if (file.exists(tf_file)) {
  tf_data <- read.csv(tf_file, stringsAsFactors = FALSE)
  
  if (nrow(tf_data) > 0 && any(tf_data$Overlap_count >= 1)) {
    
    tf_filtered <- tf_data %>%
      filter(Overlap_count >= 1)

    if (nrow(tf_filtered) > 50) {
      tf_filtered <- tf_filtered %>%
        arrange(desc(Overlap_count)) %>%
        head(50)
    }
    
    edges <- tf_filtered %>%
      select(TF, Overlap_genes) %>%
      separate_rows(Overlap_genes, sep = ", ") %>%
      rename(from = TF, to = Overlap_genes) %>%
      filter(to != "" & !is.na(to)) %>%
      mutate(Interaction_Score = 1) %>%
      distinct()
    
    cat("构建网络: ", nrow(edges), " 条边\n")

    nodes_tf <- data.frame(
      name = unique(edges$from),
      type = "TF",
      stringsAsFactors = FALSE
    )
    
    nodes_target <- data.frame(
      name = unique(edges$to),
      type = "Target",
      stringsAsFactors = FALSE
    )
    
    nodes <- rbind(nodes_tf, nodes_target)
    cat("节点数: ", nrow(nodes), " (TF: ", nrow(nodes_tf), ", Target: ", nrow(nodes_target), ")\n")
    

    tf_graph <- tbl_graph(nodes = nodes, edges = edges, directed = TRUE) %>%
      mutate(degree = centrality_degree(mode = "all"))
    
    set.seed(42)

    tf_plot <- ggraph(tf_graph, layout = "fr") +

      geom_edge_link(
        aes(alpha = Interaction_Score, width = Interaction_Score),
        color = "gray50",
        arrow = arrow(length = unit(2, "mm"), type = "closed"),
        end_cap = circle(3, "mm")
      ) +

      geom_node_point(
        aes(size = degree, fill = type),
        shape = 21, 
        color = "white", 
        stroke = 0.8,
        alpha = 0.9
      ) +

      geom_node_text(
        aes(label = name),
        repel = TRUE, 
        size = 3,
        max.overlaps = 20
      ) +

      scale_edge_width_continuous(range = c(0.3, 1.2), guide = "none") +
      scale_edge_alpha_continuous(range = c(0.4, 0.8), guide = "none") +
      scale_size_continuous(range = c(4, 14), name = "Degree") +
      scale_fill_manual(
        values = c("TF" = "#E74C3C", "Target" = "#3498DB"), 
        name = "Node Type"
      ) +

      theme_void() +
      theme(
        legend.position = "right",
        legend.box = "vertical",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.margin = ggplot2::margin(10, 10, 10, 10)
      ) +
      labs(title = "TF-Target Regulatory Network")
    
    ggsave(file.path(output_dir, "01_TF_target_network.png"), tf_plot, 
           width = 12, height = 10, dpi = 300, bg = "white")
    ggsave(file.path(output_dir, "01_TF_target_network.pdf"), tf_plot, 
           width = 12, height = 10)
    
    cat("已保存: 01_TF_target_network.png\n")
    cat("已保存: 01_TF_target_network.pdf\n")
    
  } else {
    cat("警告: TF预测结果中没有找到与关键基因的交集\n")
  }
} else {
  cat("警告: TF预测结果文件不存在\n")
}


mirna_results <- tryCatch({
  get_multimir(org = "hsa", target = key_genes, table = "validated", summary = TRUE)
}, error = function(e) {
  cat("验证数据获取失败，尝试全部数据...\n")
  get_multimir(org = "hsa", target = key_genes, table = "all", summary = TRUE)
})

if (!is.null(mirna_results) && nrow(mirna_results@data) > 0) {
  mirna_data <- mirna_results@data
  cat("找到", nrow(mirna_data), "条miRNA-mRNA关系\n")

  mirna_edges <- data.frame(
    source = mirna_data$mature_mirna_id,
    target = mirna_data$target_symbol,
    interaction = "targets",
    database = mirna_data$database,
    stringsAsFactors = FALSE
  )
  mirna_edges <- unique(mirna_edges)

  mirna_counts <- table(mirna_edges$source)
  top_mirnas <- names(sort(mirna_counts, decreasing = TRUE))[1:min(30, length(mirna_counts))]
  mirna_edges <- mirna_edges[mirna_edges$source %in% top_mirnas, ]
  
  write.csv(mirna_edges, file.path(output_dir, "03_mRNA_miRNA.csv"), row.names = FALSE)
  cat("已保存: 03_mRNA_miRNA.csv (", nrow(mirna_edges), "条边)\n")
  

  nodes <- data.frame(
    id = c(unique(mirna_edges$source), unique(mirna_edges$target)),
    type = c(rep("miRNA", length(unique(mirna_edges$source))), 
             rep("mRNA", length(unique(mirna_edges$target)))),
    stringsAsFactors = FALSE
  )
  write.csv(nodes, file.path(output_dir, "03_mRNA_miRNA_nodes.csv"), row.names = FALSE)
  cat("已保存: 03_mRNA_miRNA_nodes.csv (节点表)\n")
} else {
  cat("警告: 未找到miRNA-mRNA关系\n")
}

NES_CUTOFF <- 1      
FDR_CUTOFF <- 0.25    
PVALUE_CUTOFF <- 0.05 

map_probes_to_genes <- function(expr_matrix, fData_df) {
  symbol_col <- NULL
  for (col in c("Gene Symbol", "GENE_SYMBOL", "gene_symbol", "Symbol", "SYMBOL")) {
    if (col %in% colnames(fData_df)) { symbol_col <- col; break }
  }
  if (is.null(symbol_col)) {
    matched <- grep("symbol|gene", colnames(fData_df), ignore.case = TRUE, value = TRUE)
    if (length(matched) > 0) symbol_col <- matched[1]
  }
  if (is.null(symbol_col)) return(expr_matrix)
  
  probe_to_gene <- fData_df[[symbol_col]]
  names(probe_to_gene) <- rownames(fData_df)
  
  valid_probes <- rownames(expr_matrix)[rownames(expr_matrix) %in% names(probe_to_gene)]
  expr_filtered <- expr_matrix[valid_probes, , drop = FALSE]
  gene_symbols <- probe_to_gene[valid_probes]
  
  keep_idx <- !is.na(gene_symbols) & gene_symbols != "" & gene_symbols != "---"
  expr_filtered <- expr_filtered[keep_idx, , drop = FALSE]
  gene_symbols <- gene_symbols[keep_idx]
  
  unique_genes <- unique(gene_symbols)
  expr_by_gene <- matrix(NA, nrow = length(unique_genes), ncol = ncol(expr_filtered))
  rownames(expr_by_gene) <- unique_genes
  colnames(expr_by_gene) <- colnames(expr_filtered)
  
  for (gene in unique_genes) {
    idx <- which(gene_symbols == gene)
    expr_by_gene[gene, ] <- if (length(idx) == 1) {
      expr_filtered[idx, ]
    } else {
      colMeans(expr_filtered[idx, , drop = FALSE], na.rm = TRUE)
    }
  }
  return(expr_by_gene)
}

gse_train <- NULL
train_fData <- NULL

tryCatch({
  gse_train_list <- getGEO("GSE108110", GSEMatrix = TRUE, getGPL = TRUE, 
                           destdir = file.path(ORIGINAL_DIR, "00_rawdata"))
  gse_train <- gse_train_list[[1]]
  train_fData <- fData(gse_train)
}, error = function(e) {
  cat("方法1失败，尝试备用方法...\n")
})

if (is.null(train_fData) || ncol(train_fData) == 0) {
  train_geo_file <- file.path(ORIGINAL_DIR, "00_rawdata/GSE108110_series_matrix.txt.gz")
  if (file.exists(train_geo_file)) {
    gse_train <- getGEO(filename = train_geo_file, getGPL = FALSE)
  }
  gpl <- getGEO("GPL570", destdir = file.path(ORIGINAL_DIR, "00_rawdata"))
  train_fData <- Table(gpl)
  rownames(train_fData) <- train_fData$ID
}


train_expr_raw <- exprs(gse_train)
expr_matrix <- map_probes_to_genes(train_expr_raw, train_fData)
cat("表达矩阵:", nrow(expr_matrix), "基因 x", ncol(expr_matrix), "样本\n")

hallmark_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, entrez_gene)

all_gsea_results <- list()

for (key_gene in key_genes) {
  
  cat("处理关键基因:", key_gene, "\n")

  if (!(key_gene %in% rownames(expr_matrix))) {
    cat("警告:", key_gene, "不在表达矩阵中，跳过\n")
    next
  }
  
  key_gene_expr <- as.numeric(expr_matrix[key_gene, ])

  other_genes <- rownames(expr_matrix)[rownames(expr_matrix) != key_gene]
  other_expr <- expr_matrix[other_genes, , drop = FALSE]

  cor_results <- sapply(seq_len(nrow(other_expr)), function(i) {
    cor_test <- psych::corr.test(
      x = key_gene_expr,
      y = as.numeric(other_expr[i, ]),
      method = "spearman",
      adjust = "none"
    )
    return(cor_test$r)
  })
  
  names(cor_results) <- other_genes

  cor_results <- cor_results[!is.na(cor_results)]
  
  cor_results <- sort(cor_results, decreasing = TRUE)
  
  cat("计算完成，共", length(cor_results), "个基因\n")
  cat("相关性范围:", round(min(cor_results), 4), "到", round(max(cor_results), 4), "\n")
 
  entrez_map <- bitr(names(cor_results), 
                     fromType = "SYMBOL", 
                     toType = "ENTREZID", 
                     OrgDb = org.Hs.eg.db)

  gene_list <- cor_results[entrez_map$SYMBOL]
  names(gene_list) <- entrez_map$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  cat("成功映射", length(gene_list), "个基因到ENTREZID\n")

  
  gsea_result <- tryCatch({
    GSEA(gene_list, 
         TERM2GENE = hallmark_t2g, 
         pvalueCutoff = 1,       
         minGSSize = 10, 
         maxGSSize = 500, 
         verbose = FALSE, 
         seed = 42)
  }, error = function(e) {
    cat("GSEA分析失败:", e$message, "\n")
    return(NULL)
  })
  
  if (is.null(gsea_result) || nrow(gsea_result@result) == 0) {
    cat("未找到显著富集的通路\n")
    next
  }
  
 
  result_df <- gsea_result@result
  
  filtered_result <- result_df %>%
    filter(abs(NES) > NES_CUTOFF & 
             p.adjust < FDR_CUTOFF & 
             pvalue < PVALUE_CUTOFF)
  
  cat("原始结果:", nrow(result_df), "条通路\n")
  cat("筛选后 (|NES|>", NES_CUTOFF, ", FDR<", FDR_CUTOFF, ", P<", PVALUE_CUTOFF, "):", 
      nrow(filtered_result), "条通路\n")
  
  if (nrow(filtered_result) == 0) {
    cat("警告: 筛选后无显著通路，使用较宽松的标准展示前10条\n")
    filtered_result <- result_df %>%
      arrange(pvalue) %>%
      head(10)
  }
  
  all_gsea_results[[key_gene]] <- list(
    gsea_object = gsea_result,
    filtered_result = filtered_result,
    correlation = cor_results
  )
  
 
  result_filename <- file.path(output_dir, paste0("04_GSEA_", key_gene, "_results.csv"))
  write.csv(filtered_result, result_filename, row.names = FALSE)
  cat("已保存结果表格:", basename(result_filename), "\n")
  
  top_pathways <- filtered_result %>%
    arrange(pvalue) %>%
    head(8)
  
  if (nrow(top_pathways) > 0) {
   
    pathway_indices <- which(gsea_result@result$ID %in% top_pathways$ID)
    
    if (length(pathway_indices) > 0) {
      p_gsea <- gseaplot2(
        gsea_result, 
        geneSetID = pathway_indices,
        title = key_gene,
        color = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", 
                  "#FF7F00", "#FFFF33", "#A65628", "#F781BF")[1:length(pathway_indices)],
        base_size = 11,
        rel_heights = c(1.5, 0.5, 1),  
        subplots = 1:3,                
        pvalue_table = FALSE       
      )
      
      png_filename <- file.path(output_dir, paste0("04_GSEA_", key_gene, "_enrichplot.png"))
      pdf_filename <- file.path(output_dir, paste0("04_GSEA_", key_gene, "_enrichplot.pdf"))
      
      ggsave(png_filename, p_gsea, width = 10, height = 8, dpi = 300)
      ggsave(pdf_filename, p_gsea, width = 10, height = 8)
      
      cat("已保存图片:", basename(png_filename), "\n")
    }
  }
  
  top5_pathways <- filtered_result %>%
    arrange(pvalue) %>%
    head(5)
  
  for (i in seq_len(nrow(top5_pathways))) {
    pathway_id <- top5_pathways$ID[i]
    pathway_idx <- which(gsea_result@result$ID == pathway_id)
    
    if (length(pathway_idx) > 0) {
      p_single <- gseaplot2(
        gsea_result,
        geneSetID = pathway_idx,
        title = paste0(key_gene, " - ", gsub("HALLMARK_", "", pathway_id)),
        base_size = 12,
        rel_heights = c(1.5, 0.5, 1),
        subplots = 1:3,
        pvalue_table = TRUE
      )
      
      single_filename <- file.path(output_dir, 
                                   paste0("04_GSEA_", key_gene, "_", 
                                          gsub("HALLMARK_", "", pathway_id), ".png"))
      ggsave(single_filename, p_single, width = 8, height = 7, dpi = 300)
    }
  }
}

summary_list <- lapply(names(all_gsea_results), function(gene) {
  result <- all_gsea_results[[gene]]$filtered_result
  if (nrow(result) > 0) {
    result$key_gene <- gene
    return(result)
  }
  return(NULL)
})

summary_df <- do.call(rbind, summary_list[!sapply(summary_list, is.null)])

if (!is.null(summary_df) && nrow(summary_df) > 0) {
  write.csv(summary_df, file.path(output_dir, "04_GSEA_all_genes_summary.csv"), row.names = FALSE)
  pathway_list <- unique(summary_df$ID)
  gene_list_names <- unique(summary_df$key_gene)
  
  nes_matrix <- matrix(0, nrow = length(pathway_list), ncol = length(gene_list_names))
  rownames(nes_matrix) <- pathway_list
  colnames(nes_matrix) <- gene_list_names
  
  for (i in seq_len(nrow(summary_df))) {
    nes_matrix[summary_df$ID[i], summary_df$key_gene[i]] <- summary_df$NES[i]
  }
  
  nes_long <- reshape2::melt(nes_matrix, varnames = c("Pathway", "Gene"), value.name = "NES")
  nes_long$Pathway <- gsub("HALLMARK_", "", nes_long$Pathway)
  nes_long$Pathway <- gsub("_", " ", nes_long$Pathway)
  
  p_heatmap <- ggplot(nes_long, aes(x = Gene, y = Pathway, fill = NES)) +
    geom_tile(color = "white", size = 0.5) +
    scale_fill_gradient2(low = "#4169E1", mid = "white", high = "#DC143C", 
                         midpoint = 0, name = "NES") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      panel.grid = element_blank()
    ) +
    labs(x = "", y = "", title = "GSEA Hallmark Pathways Enrichment Heatmap")
  
  ggsave(file.path(output_dir, "04_GSEA_heatmap.png"), p_heatmap, 
         width = max(8, length(gene_list_names) * 1.5), 
         height = max(8, length(pathway_list) * 0.4), 
         dpi = 300)
  ggsave(file.path(output_dir, "04_GSEA_heatmap.pdf"), p_heatmap,
         width = max(8, length(gene_list_names) * 1.5), 
         height = max(8, length(pathway_list) * 0.4))
  
  cat("已保存热图: 04_GSEA_heatmap.png\n")
}

for (gene in names(all_gsea_results)) {
  result <- all_gsea_results[[gene]]$filtered_result
  
  if (nrow(result) > 0) {
    df <- result %>% 
      arrange(pvalue) %>% 
      head(10)
    
    df$pathway <- gsub("HALLMARK_", "", df$ID)
    df$pathway <- gsub("_", " ", df$pathway)
    df <- df %>% arrange(NES)
    df$pathway <- factor(df$pathway, levels = df$pathway)
    df$direction <- ifelse(df$NES > 0, "Activated", "Suppressed")
    
    p_bar <- ggplot(df, aes(x = NES, y = pathway, fill = direction)) +
      geom_bar(stat = "identity", width = 0.7) +
      scale_fill_manual(values = c("Activated" = "#DC143C", "Suppressed" = "#4169E1")) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
      theme_bw() +
      theme(
        axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        legend.position = "bottom",
        panel.grid.minor = element_blank()
      ) +
      labs(x = "Normalized Enrichment Score (NES)", y = "", 
           title = paste0(gene, " - Top 10 Hallmark Gene Sets"), fill = "")
    
    ggsave(file.path(output_dir, paste0("04_GSEA_", gene, "_barplot.png")), 
           p_bar, width = 10, height = 6, dpi = 300)
  }
}

library(tidyverse)
library(tidygraph)
library(ggraph)
library(igraph)

tf_data <- read.csv("/06_downstream/01_TF_prediction_MSigDB.csv")  

edges <- tf_data %>%
  filter(Overlap_count >= 1) %>%  
  select(TF, Overlap_genes, Overlap_count) %>%
  separate_rows(Overlap_genes, sep = ", ") %>%
  rename(from = TF, to = Overlap_genes) %>%
  mutate(Interaction_Score = 1) 

nodes_tf <- data.frame(
  name = unique(edges$from),
  type = "TF"
)

nodes_target <- data.frame(
  name = unique(edges$to),
  type = "Target"
)

nodes <- rbind(nodes_tf, nodes_target)

tf_target_graph <- tbl_graph(nodes = nodes, edges = edges, directed = TRUE)

tf_target_tbl <- tf_target_graph %>%
  mutate(degree = centrality_degree(mode = "all"))

tf_target_plot <- ggraph(tf_target_tbl, layout = "fr") +
  geom_edge_link(aes(alpha = Interaction_Score, width = Interaction_Score),
                 color = "gray50",
                 arrow = arrow(length = unit(2, "mm"), type = "closed"),
                 end_cap = circle(3, "mm")) +
  geom_node_point(aes(size = degree, fill = type),
                  shape = 21, color = "white", alpha = 0.9) +
  geom_node_text(aes(label = name),
                 repel = TRUE, size = 3) +
  scale_edge_width_continuous(range = c(0.5, 1.5), name = "Interaction Score") +
  scale_edge_alpha_continuous(range = c(0.3, 0.8), name = "Interaction Score") +
  scale_size_continuous(range = c(4, 10), name = "Degree") +
  scale_fill_manual(values = c("TF" = "#E74C3C", "Target" = "#3498DB"), 
                    name = "Node Type") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  ) +
  labs(title = "TF-Target Regulatory Network")

print(tf_target_plot)

ggsave("01_TF_target_network.png", tf_target_plot, width = 10, height = 8, dpi = 300)
ggsave("01_TF_target_network.pdf", tf_target_plot, width = 10, height = 8)