rm(list = ls()); gc()

ORIGINAL_DIR <- ""
output_dir <- file.path(ORIGINAL_DIR, "00_gb_data")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

setwd(ORIGINAL_DIR)

library(httr)
library(jsonlite)
library(data.table)
library(readr)
library(stringr)
library(dplyr)

csv_file <- "/00_gb_data/gb/250k_rndm_zinc_drugs_clean_3.csv"

# 输出目录
output_dir <- "graphban_input"

# IL-7R蛋白序列 (P16871, 459 aa)
IL7R_SEQUENCE <- paste0(
  "MTILGTTFGMVFSLLQVVSGESGYAQNGDLEDAELDDYSFSCYSQLEVNGSQHSLTCAFE
DPDVNITNLEFEICGALVEVKCLNFRKLQEIYFIETKKFLLIGKSNICVKVGEKSLTCKK
IDLTTIVKPEAPFDLSVVYREGANDFVVTFNTSHLQKKYVKVLMHDVAYRQEKDENKWTH
VNLSSTKLTLLQRKLQPAAMYEIKVRSIPDHYFKGFWSEWSPSYYFRTPEINNSSGEMDP
ILLTISILSFFSVALLVILACVLWKKRIKPIVWPSLPDHKKTLEHLCKKPRKNLNVSFNP
ESFLDCQIHRVDDIQARDEVEGFLQDTFPQQLEESEKQRLGGDVQSPNCPSEDVVITPES
FGRDSSLTCLAGNVSACDAPILSSSRSLDCRESGKNGPHVYQDLLLSLGTTNSTLPPPFS
LQSGILTLNPVAQGQPILTSLGSNQEEAYVTMSSFYQNQ"
)

if (!file.exists(csv_file)) {
  stop("文件不存在: ", csv_file, "\n请先从Kaggle下载数据集")
}

df <- read.csv(csv_file, stringsAsFactors = FALSE)
cat("读取到", nrow(df), "行数据\n")
cat("列名:", paste(colnames(df), collapse = ", "), "\n")

smiles_col <- NULL
for (col in c("smiles", "SMILES", "Smiles", "smi")) {
  if (col %in% colnames(df)) {
    smiles_col <- col
    break
  }
}

if (is.null(smiles_col)) {
  stop("未找到SMILES列！")
}

smiles_vec <- df[[smiles_col]]
cat("原始SMILES数量:", length(smiles_vec), "\n")

smiles_vec <- smiles_vec[!is.na(smiles_vec) & smiles_vec != ""]
cat("去除空值后:", length(smiles_vec), "\n")

smiles_vec <- unique(smiles_vec)
cat("去重后:", length(smiles_vec), "\n")

n <- length(smiles_vec)
cat("化合物数量:", n, "\n")
cat("蛋白序列长度:", nchar(IL7R_SEQUENCE), "aa\n")

graphban_df <- data.frame(
  SMILES = smiles_vec,
  Protein = rep(IL7R_SEQUENCE, n),
  Y = rep(0, n),
  stringsAsFactors = FALSE
)

main_file <- file.path(output_dir, "graphban_input_IL7R_ZINC250K.csv")
write.csv(graphban_df, main_file, row.names = FALSE, quote = TRUE)

set.seed(42)

test100 <- graphban_df[sample(1:n, 100), ]
test100_file <- file.path(output_dir, "graphban_input_IL7R_test100.csv")
write.csv(test100, test100_file, row.names = FALSE, quote = TRUE)

test1000 <- graphban_df[sample(1:n, 1000), ]
test1000_file <- file.path(output_dir, "graphban_input_IL7R_test1000.csv")
write.csv(test1000, test1000_file, row.names = FALSE, quote = TRUE)


fasta_file <- file.path(output_dir, "IL7R_P16871.fasta")
writeLines(c(
  ">sp|P16871|IL7RA_HUMAN Interleukin-7 receptor subunit alpha",
  IL7R_SEQUENCE
), fasta_file)
cat("蛋白序列已保存:", fasta_file, "\n")

for (f in list.files(output_dir)) {
  size <- round(file.size(file.path(output_dir, f))/1024, 1)
  cat("  -", f, "(", size, "KB)\n")
}
