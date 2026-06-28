rm(list = ls()); gc()
work_dir <- "00_graphban_input"
setwd(work_dir)

result_files <- c(
  biosnap = "IL7R_out_biosnap.csv",
  kiba = "IL7R_out_kiba.csv",
  bindingdb = "IL7R_out_bindingdb.csv"
)

output_dir <- "figures"
dir.create(output_dir, showWarnings = FALSE)

THRESHOLD_HIGH <- 0.90   
THRESHOLD_MEDIUM <- 0.80  
THRESHOLD_LOW <- 0.50     

packages <- c("dplyr", "ggplot2", "tidyr", "ggalluvial", "RColorBrewer", 
              "scales", "ggrepel", "cowplot")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
    library(pkg, character.only = TRUE)
  }
}

results_list <- list()

for (model_name in names(result_files)) {
  file_path <- result_files[model_name]
  
  if (file.exists(file_path)) {
    cat("读取", model_name, "...")
    df <- read.csv(file_path, stringsAsFactors = FALSE)
    df <- df %>% select(SMILES, pred)
    colnames(df)[2] <- model_name 
    results_list[[model_name]] <- df
    cat(" 完成 (", nrow(df), "行)\n")
  }
}

merged_df <- results_list[[1]]
for (i in 2:length(results_list)) {
  merged_df <- merge(merged_df, results_list[[i]], by = "SMILES", all = TRUE)
}


merged_df <- merged_df %>%
  rowwise() %>%
  mutate(
    mean_pred = mean(c(biosnap, kiba, bindingdb), na.rm = TRUE),
    sd_pred = sd(c(biosnap, kiba, bindingdb), na.rm = TRUE),
    min_pred = min(c(biosnap, kiba, bindingdb), na.rm = TRUE),
    max_pred = max(c(biosnap, kiba, bindingdb), na.rm = TRUE),
    n_high = sum(c(biosnap >= THRESHOLD_HIGH, kiba >= THRESHOLD_HIGH, 
                   bindingdb >= THRESHOLD_HIGH), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    ci_lower = mean_pred - 1.96 * sd_pred / sqrt(3),
    ci_upper = mean_pred + 1.96 * sd_pred / sqrt(3),
    confidence = case_when(
      mean_pred >= THRESHOLD_HIGH ~ "High confidence (P>=0.90)",
      mean_pred >= THRESHOLD_MEDIUM ~ "Medium confidence (0.80<=P<0.90)",
      mean_pred >= THRESHOLD_LOW ~ "Low confidence (0.50<=P<0.80)",
      TRUE ~ "Excluded (P<0.50)"
    ),
    
    drug_id = paste0("Drug_", row_number()),
    drug_short = substr(gsub("[^A-Za-z0-9]", "", SMILES), 1, 8)
  )

filtered_df <- merged_df %>%
  filter(mean_pred >= THRESHOLD_LOW)

cat("\n--- 筛选统计 ---\n")
cat("原始总数:", nrow(merged_df), "\n")
cat("排除低置信后:", nrow(filtered_df), "\n")
cat("高置信 (P≥0.90):", sum(filtered_df$mean_pred >= THRESHOLD_HIGH), "\n")
cat("可选 (0.80≤P<0.90):", sum(filtered_df$mean_pred >= THRESHOLD_MEDIUM & 
                               filtered_df$mean_pred < THRESHOLD_HIGH), "\n")
cat("保留 (0.50≤P<0.80):", sum(filtered_df$mean_pred >= THRESHOLD_LOW & 
                               filtered_df$mean_pred < THRESHOLD_MEDIUM), "\n")

high_conf <- filtered_df %>%
  filter(mean_pred >= THRESHOLD_HIGH, n_high >= 2) %>%
  filter(sd_pred <= 0.08) %>%
  arrange(desc(mean_pred))

if (nrow(high_conf) == 0) {
  high_conf <- filtered_df %>% arrange(desc(mean_pred)) %>% head(30)
} else if (nrow(high_conf) > 30) {
  high_conf <- high_conf %>% head(30)
}

sankey_data <- high_conf %>%
  mutate(
    Flow = row_number(),
    Drug = paste0("D", Flow, ":", drug_short),
    Gene = "IL-7R",
    Strength = mean_pred,
    Regulation = case_when(
      n_high == 3 ~ "Strong (3 models consistent)",
      n_high == 2 ~ "Moderate (2 models consistent)",
      TRUE ~ "Potential interaction"
    )
  ) %>%
  select(Flow, Drug, Gene, Strength, Regulation)

sankey_lodes <- sankey_data %>%
  pivot_longer(
    cols = c(Drug, Gene),
    names_to = "x",
    values_to = "stratum"
  ) %>%
  mutate(
    x = factor(x, levels = c("Drug", "Gene")),
    alluvium = Flow
  )

p_sankey <- ggplot(
  sankey_lodes,
  aes(x = x, stratum = stratum, alluvium = alluvium, y = Strength)
) +
  geom_flow(aes(fill = Strength),
            width = 1/10, alpha = 0.9,
            color = "white", linewidth = 0.25,
            curve_type = "sigmoid") +
  geom_stratum(width = 1/6, fill = "white", color = "gray40", linewidth = 0.5) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)),
            size = 2.8, fontface = "bold") +
  scale_x_discrete(labels = c("Drug", "Target Gene"), expand = c(0.15, 0.05)) +
  scale_fill_gradient(low = "#D9F0D3", high = "#006D2C", name = "Strength (P)") +
  labs(
    title = "Fig.1B Drug-IL7R Interaction Sankey Plot",
    subtitle = "Color = Prediction strength P (gradient)",
    y = "Connection Probability Strength (P)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom"
  )


ggsave(file.path(output_dir, "Fig1B_sankey_drug_IL7R.png"), p_sankey,
       width = 14, height = 12, dpi = 300)
ggsave(file.path(output_dir, "Fig1B_sankey_drug_IL7R.pdf"), p_sankey,
       width = 14, height = 12)

# Export data
sankey_export <- high_conf %>%
  select(drug_short, SMILES, mean_pred, sd_pred, n_high) %>%
  mutate(
    Regulation = case_when(
      n_high == 3 ~ "Strong (3 models consistent)",
      n_high == 2 ~ "Moderate (2 models consistent)",
      TRUE ~ "Potential interaction"
    )
  )

write.csv(sankey_export, file.path(output_dir, "Fig1B_sankey_data.csv"), row.names = FALSE)

cat("Done: Fig1B_sankey_drug_IL7R.png/pdf + Fig1B_sankey_data.csv\n")

plot_data <- filtered_df %>%
  filter(!is.na(biosnap) & !is.na(kiba)) %>%
  mutate(
    Predicted = kiba,
    Validated = biosnap,
    Confidence = case_when(
      mean_pred >= THRESHOLD_HIGH ~ "High confidence (P>=0.90)",
      mean_pred >= THRESHOLD_MEDIUM ~ "Medium confidence (0.80<=P<0.90)",
      mean_pred >= THRESHOLD_LOW ~ "Low confidence (0.50<=P<0.80)",
      TRUE ~ "Excluded (P<0.50)"
    )
  )

if (nrow(plot_data) > 8000) {
  set.seed(42)
  high_points <- plot_data %>% filter(mean_pred >= THRESHOLD_HIGH)
  other_points <- plot_data %>% filter(mean_pred < THRESHOLD_HIGH) %>% sample_n(min(7000, n()))
  plot_data <- bind_rows(high_points, other_points)
}

cor_val <- cor(plot_data$Predicted, plot_data$Validated, use = "complete.obs")
lm_fit <- lm(Validated ~ Predicted, data = plot_data)
r_squared <- summary(lm_fit)$r.squared

p_scatter <- ggplot(plot_data, aes(x = Predicted, y = Validated)) +
  annotate("rect", xmin = 0.9, xmax = 1, ymin = 0.9, ymax = 1, 
           fill = "#E41A1C", alpha = 0.1) +
  annotate("rect", xmin = 0.8, xmax = 0.9, ymin = 0.8, ymax = 0.9, 
           fill = "#377EB8", alpha = 0.1) +
  geom_point(aes(color = Confidence), alpha = 0.5, size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", 
              color = "red", size = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "#2166AC", 
              fill = "#92C5DE", alpha = 0.4, size = 1) +
  scale_color_manual(
    values = c(
      "High confidence (P>=0.90)" = "#E41A1C",
      "Medium confidence (0.80<=P<0.90)" = "#FF7F00",
      "Low confidence (0.50<=P<0.80)" = "#377EB8"
    ),
    name = "Confidence Level"
  ) +
  annotate("text", x = 0.15, y = 0.95, 
           label = paste0("r = ", round(cor_val, 3)), 
           size = 5, fontface = "bold", hjust = 0) +
  annotate("text", x = 0.15, y = 0.88, 
           label = paste0("R2 = ", round(r_squared, 3)), 
           size = 5, fontface = "bold", hjust = 0) +
  annotate("text", x = 0.15, y = 0.81, 
           label = paste0("n = ", nrow(plot_data)), 
           size = 4, hjust = 0, color = "gray40") +
  labs(
    title = "Fig.1C Drug Interaction Prediction Correlation",
    subtitle = "Cross-validation between KIBA and BioSNAP models",
    x = "Predicted (KIBA model probability)",
    y = "Validated (BioSNAP model probability)",
    caption = "Red dashed line: perfect agreement | Blue line: linear regression | Shading: 95% CI"
  ) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  coord_fixed(ratio = 1) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    axis.title = element_text(size = 11),
    legend.position = c(0.85, 0.25),
    legend.background = element_rect(fill = "white", color = "gray80"),
    legend.title = element_text(face = "bold", size = 10),
    plot.caption = element_text(size = 9, color = "gray50", hjust = 0.5)
  )

ggsave(file.path(output_dir, "Fig1C_correlation_scatter.png"), p_scatter,
       width = 9, height = 9, dpi = 300)
ggsave(file.path(output_dir, "Fig1C_correlation_scatter.pdf"), p_scatter,
       width = 9, height = 9)

cat("Fig.1C saved (PNG + PDF)\n")

top30 <- filtered_df %>%
  arrange(desc(mean_pred)) %>%
  head(30) %>%
  mutate(
    drug_label = paste0("D", row_number()),
    Confidence = factor(
      case_when(
        mean_pred >= THRESHOLD_HIGH ~ "High confidence (P>=0.90)",
        mean_pred >= THRESHOLD_MEDIUM ~ "Medium confidence (0.80<=P<0.90)",
        TRUE ~ "Low confidence (0.50<=P<0.80)"
      ),
      levels = c("High confidence (P>=0.90)", 
                 "Medium confidence (0.80<=P<0.90)", 
                 "Low confidence (0.50<=P<0.80)")
    )
  )

p_bar <- ggplot(top30, aes(x = reorder(drug_label, mean_pred), y = mean_pred)) +
  geom_bar(aes(fill = Confidence), stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.3, size = 0.5) +
  geom_hline(yintercept = c(0.5, 0.8, 0.9), linetype = "dashed", 
             color = c("gray60", "orange", "red"), size = 0.5) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "High confidence (P>=0.90)" = "#E41A1C",
      "Medium confidence (0.80<=P<0.90)" = "#FF7F00",
      "Low confidence (0.50<=P<0.80)" = "#377EB8"
    )
  ) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Top 30 Drug-IL7R Interaction Strength",
    subtitle = "Error bars represent 95% CI across 3 models",
    x = "Drug",
    y = "Mean Predicted Probability (P)",
    fill = "Confidence Level"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(size = 13, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "Fig1C_top30_distribution.png"), p_bar,
       width = 10, height = 10, dpi = 300)
ggsave(file.path(output_dir, "Fig1C_top30_distribution.pdf"), p_bar,
       width = 10, height = 10)

cat("Fig.1C-2 saved (PNG + PDF)\n")

high_drugs <- filtered_df %>%
  filter(mean_pred >= THRESHOLD_HIGH) %>%
  arrange(desc(mean_pred)) %>%
  select(SMILES, biosnap, kiba, bindingdb, mean_pred, sd_pred, n_high, confidence)

write.csv(high_drugs, file.path(output_dir, "high_confidence_P0.90.csv"), row.names = FALSE)
cat("高置信药物 (P≥0.90):", nrow(high_drugs), "个\n")

medium_drugs <- filtered_df %>%
  filter(mean_pred >= THRESHOLD_MEDIUM & mean_pred < THRESHOLD_HIGH) %>%
  arrange(desc(mean_pred)) %>%
  select(SMILES, biosnap, kiba, bindingdb, mean_pred, sd_pred, confidence)

write.csv(medium_drugs, file.path(output_dir, "medium_confidence_P0.80-0.90.csv"), row.names = FALSE)
cat("可选药物 (0.80≤P<0.90):", nrow(medium_drugs), "个\n")

low_drugs <- filtered_df %>%
  filter(mean_pred >= THRESHOLD_LOW & mean_pred < THRESHOLD_MEDIUM) %>%
  arrange(desc(mean_pred)) %>%
  select(SMILES, biosnap, kiba, bindingdb, mean_pred, sd_pred, confidence)

write.csv(low_drugs, file.path(output_dir, "retained_confidence_P0.50-0.80.csv"), row.names = FALSE)
cat("保留药物 (0.50≤P<0.80):", nrow(low_drugs), "个\n")
