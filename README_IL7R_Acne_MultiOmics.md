# IL7R-Acne-Multiomics-DrugScreen

An R-based bioinformatics workflow for investigating the role of **IL7R / IL-7R** in acne-related inflammation using bulk transcriptomics, single-cell RNA-seq, machine learning, functional enrichment, cell-cell communication analysis, and computational drug-target interaction screening.

## Project Overview

This project integrates public transcriptomic and single-cell datasets to explore IL7R-associated molecular mechanisms in acne lesions. The workflow includes:

- Bulk expression analysis of IL7R in lesional and non-lesional samples
- IL7R-associated correlation analysis and GSEA
- Differential expression analysis between disease and control groups
- Single-cell RNA-seq preprocessing, clustering, annotation, and IL7R expression profiling
- In-silico IL7R perturbation using scTenifoldKnk
- Machine-learning-based key gene prioritization
- Downstream regulatory network, miRNA, pathway, and enrichment analyses
- Cell-cell communication analysis using CellChat
- Pseudotime trajectory analysis using Monocle3
- Transcription factor activity, metabolism, cell cycle, and Reactome pathway analysis
- Drug-target interaction screening for IL7R using GraphBAN prediction outputs

## Suggested Repository Name

**IL7R-Acne-Multiomics-DrugScreen**

Alternative names:

- `IL7R-Acne-Transcriptomics`
- `IL7R-Acne-SingleCell-Analysis`
- `IL7R-MultiOmics-Acne`
- `IL7R-Inflammatory-Skin-Disease-Analysis`
- `Acne-IL7R-Bioinformatics-Pipeline`

## Repository Structure

```text
.
├── r.00_gb_data.R              # Prepare IL7R protein sequence and ZINC compound input for GraphBAN
├── r.01_graghban.R             # Summarize GraphBAN drug-target prediction results
├── r.01_IL7R.R                 # IL7R expression, correlation, GSEA, and ROC analysis in bulk data
├── r.02_single_cell.R          # scRNA-seq data loading, QC, normalization, clustering, and UMAP
├── r.03_single_annotated.R     # Cell type annotation, IL7R expression analysis, and scTenifoldKnk perturbation
├── r.04_DEG.R                  # Bulk DEG analysis and IL7R high/low comparison
├── r.05_ML.R                   # Machine learning feature selection and key gene prioritization
├── r.06_downstream.R           # TF, miRNA, enrichment, GSEA, and downstream network analyses
├── r.07_ab.R                   # CellChat-based cell-cell communication analysis
├── r.07_c.R                    # Monocle3 pseudotime trajectory analysis
├── r.07_dg.R                   # Transcription factor activity and metabolism analysis
├── r.07_f.R                    # T-cell metabolic pathway analysis
└── r.07_hk.R                   # Cell cycle and Reactome pathway analysis
```

## Data Sources

The workflow is designed for public GEO datasets and external compound libraries:

- **GSE108110**: bulk transcriptomic dataset used for IL7R expression, DEG, ROC, and pathway analysis
- **GSE175817**: single-cell RNA-seq dataset used for cell-level acne lesion analysis
- **ZINC250K**: compound library used to prepare GraphBAN drug-target screening input
- **GraphBAN prediction outputs**: BioSNAP, KIBA, and BindingDB model outputs used for IL7R drug-target interaction prioritization

> Large raw data files and generated intermediate results are not included in this repository. Please download the required datasets separately and place them under the expected local directory structure before running the scripts.

## Main Analysis Modules

### 1. IL7R-centered bulk transcriptomic analysis

Script: `r.01_IL7R.R`

This script performs IL7R expression extraction, correlation analysis, GSEA, group comparison, and ROC analysis using bulk transcriptomic data.

Main outputs include:

- IL7R expression plots
- ROC curve for IL7R
- IL7R-associated correlation results
- Hallmark GSEA results

### 2. Single-cell RNA-seq processing and annotation

Scripts: `r.02_single_cell.R`, `r.03_single_annotated.R`

These scripts process GSE175817 single-cell data, perform QC, normalization, dimensionality reduction, clustering, cell type annotation, and IL7R expression profiling across cell types and disease conditions.

Main outputs include:

- QC plots
- UMAP clustering plots
- Cell type annotation results
- Marker gene dot plots
- IL7R expression statistics by cell type and condition
- scTenifoldKnk-based IL7R perturbation results

### 3. Differential expression and machine learning

Scripts: `r.04_DEG.R`, `r.05_ML.R`

These scripts identify differentially expressed genes and prioritize candidate genes using machine learning methods such as logistic regression, random forest, SVM-RFE, XGBoost, Boruta, and related feature-selection approaches.

Main outputs include:

- DEG result tables
- Volcano plots
- Heatmaps
- Feature importance rankings
- Candidate key gene lists
- Machine learning performance summaries

### 4. Functional downstream analysis

Script: `r.06_downstream.R`

This script performs regulatory and functional interpretation of candidate genes, including transcription factor prediction, mRNA-miRNA network construction, enrichment analysis, and GSEA-based pathway exploration.

Main outputs include:

- TF-target networks
- miRNA-mRNA interaction tables
- Enrichment plots
- GSEA summaries
- Functional pathway figures

### 5. Cell-cell communication and trajectory analysis

Scripts: `r.07_ab.R`, `r.07_c.R`

These scripts investigate intercellular signaling and potential cellular state transitions using CellChat and Monocle3.

Main outputs include:

- CellChat interaction networks
- Ligand-receptor communication plots
- Pseudotime trajectory plots
- Gene dynamics along pseudotime

### 6. TF activity, metabolism, cell cycle, and pathway activity

Scripts: `r.07_dg.R`, `r.07_f.R`, `r.07_hk.R`

These scripts evaluate transcription factor activity, metabolic pathway activity, cell cycle status, and Reactome pathway-level changes in selected cell populations.

Main outputs include:

- TF activity UMAP plots
- TF specificity bar plots and heatmaps
- Metabolism heatmaps and boxplots
- Cell cycle proportion plots
- Reactome pathway activity heatmaps

### 7. Drug-target interaction screening

Scripts: `r.00_gb_data.R`, `r.01_graghban.R`

These scripts prepare IL7R-ZINC compound inputs and summarize GraphBAN prediction results from multiple pretrained sources.

Main outputs include:

- IL7R FASTA file
- GraphBAN input CSV files
- High-confidence IL7R-compound prediction tables
- Sankey plot of drug-IL7R interactions
- Cross-model prediction correlation plots

## Requirements

This project was developed mainly in R. Key packages include:

```r
GEOquery
limma
clusterProfiler
org.Hs.eg.db
msigdbr
enrichplot
Seurat
SingleR
celldex
scTenifoldKnk
CellChat
monocle3
dorothea
decoupleR
scMetabolism
ReactomeGSA
scran
caret
randomForest
xgboost
glmnet
e1071
Boruta
pROC
ggplot2
dplyr
tidyr
pheatmap
patchwork
cowplot
```

Some packages are from Bioconductor or GitHub and may require manual installation.

Example installation commands:

```r
install.packages(c(
  "ggplot2", "dplyr", "tidyr", "pheatmap", "patchwork", "cowplot",
  "caret", "randomForest", "xgboost", "glmnet", "e1071", "Boruta",
  "pROC", "data.table", "readr", "stringr"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "GEOquery", "limma", "clusterProfiler", "org.Hs.eg.db", "enrichplot",
  "SingleR", "celldex", "SingleCellExperiment", "scran", "ReactomeGSA"
))
```

## How to Run

1. Clone this repository:

```bash
git clone https://github.com/YOUR_USERNAME/IL7R-Acne-Multiomics-DrugScreen.git
cd IL7R-Acne-Multiomics-DrugScreen
```

2. Create the expected data folders:

```text
00_rawdata/
00_rawdata/GSE108110/
00_rawdata/GSE175817/
00_graphban_input/
```

3. Download or prepare the required input files:

- `GSE108110_series_matrix.txt.gz`
- `GPL570.soft.gz` if required by the DEG script
- `GSE175817_RAW.tar`
- ZINC250K compound CSV file
- GraphBAN prediction output files:
  - `IL7R_out_biosnap.csv`
  - `IL7R_out_kiba.csv`
  - `IL7R_out_bindingdb.csv`

4. Set the project root path in each script:

```r
ORIGINAL_DIR <- "path/to/your/project/root"
```

5. Run scripts in numerical order:

```text
r.00_gb_data.R
r.01_IL7R.R
r.01_graghban.R
r.02_single_cell.R
r.03_single_annotated.R
r.04_DEG.R
r.05_ML.R
r.06_downstream.R
r.07_ab.R
r.07_c.R
r.07_dg.R
r.07_f.R
r.07_hk.R
```

Some modules are independent, but later scripts may require `.rds` or `.csv` outputs generated by earlier scripts.

## Notes

- The scripts use local paths and may need path adjustment before running on another computer.
- Large raw datasets, RDS objects, and generated figures should not be pushed to GitHub unless necessary.
- Consider adding `00_rawdata/`, large `.rds` files, and generated result folders to `.gitignore`.
- Results from computational drug screening are prediction-based and require experimental validation.
- This repository is intended for reproducible bioinformatics research and academic demonstration only.

## Recommended `.gitignore`

```gitignore
# Raw data
00_rawdata/
*.tar
*.gz
*.zip

# Large R objects
*.rds
*.RData
*.Rhistory

# Generated outputs
01_IL7R/
02_single_cell/
03_single_annotated/
04_DEG/
05_ML/
06_downstream/
07_*/
figures/
graphban_input/
00_graphban_input/

# Temporary files
.DS_Store
.Rproj.user/
```

## Citation

If you use this project or adapt the workflow, please cite the original public datasets, software packages, and relevant methods used in your analysis.

## License

This repository is currently for academic and research demonstration purposes. Please add a license file before public release if you intend others to reuse or redistribute the code.
