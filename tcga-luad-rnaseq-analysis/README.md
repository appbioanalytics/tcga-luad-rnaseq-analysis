# TCGA-LUAD RNA-seq Differential Expression & Pathway Analysis

**Applied Biological Analytics LLC**  
Author: Nolan Palma

## Overview
This project presents a reproducible bulk RNA-seq analysis of lung adenocarcinoma (LUAD) tumor and normal-adjacent tissue samples from The Cancer Genome Atlas (TCGA).

The workflow demonstrates an end-to-end transcriptomic analysis pipeline, including:
- data acquisition from TCGA,
- quality control,
- differential gene expression analysis,
- pathway-level interpretation using gene set enrichment analysis (GSEA),
- and publication-quality visualizations.

This repository is intended both as a biological analysis and as a portfolio-quality example of reproducible RNA-seq workflows.

---

## Data
- **Source:** TCGA-LUAD (The Cancer Genome Atlas)
- **Data type:** Bulk RNA-seq gene-level counts
- **Workflow:** STAR – Counts
- **Access method:** `TCGAbiolinks`
- **Samples:** Primary tumor vs solid tissue normal (adjacent tissue)

> TCGA “normal” samples represent normal-adjacent tissue rather than healthy donor tissue. Differences in cellular composition should be considered when interpreting results.

---

## Methods

### 1. Project Setup
- Standardized project structure and relative paths
- Reproducible environment setup
- Automatic creation of output directories

### 2. Data Acquisition & QC
- RNA-seq count data downloaded from TCGA using `TCGAbiolinks`
- Raw data stored as reusable RDS objects
- Basic quality control metrics computed:
  - library size
  - number of detected genes per sample

### 3. Differential Expression Analysis
- Differential expression performed using `DESeq2`
- Tumor vs normal comparison explicitly defined from TCGA metadata
- Low-information genes filtered prior to modeling
- Wald test used for statistical inference
- Multiple testing correction via Benjamini–Hochberg FDR
- Results saved as both RDS (reproducible) and CSV (human-readable)

### 4. Pathway Enrichment Analysis
- Genes ranked by DESeq2 Wald statistic
- Pre-ranked GSEA performed using `fgsea`
- MSigDB Hallmark gene sets used for pathway definitions
- Normalized Enrichment Scores (NES) used to assess direction and magnitude
- Leading-edge genes retained for interpretability

### 5. Visualization
- PCA on variance-stabilized expression data to assess global structure
- Volcano plot summarizing differential expression
- Hallmark GSEA dot plot summarizing pathway-level changes
- All figures generated exclusively from saved result tables

---

## Key Results

### Global Expression Patterns
- Unsupervised PCA shows clear separation between LUAD tumors and normal-adjacent tissue, indicating broad transcriptional reprogramming associated with tumor status.

### Differential Expression
- Thousands of genes are differentially expressed between tumor and normal samples.
- Tumor-enriched genes are dominated by cell-cycle and proliferation-related programs.
- Normal-adjacent tissue shows enrichment of metabolic and differentiated tissue signatures.

### Pathway-Level Insights
Hallmark GSEA revealed:
- **Tumor-enriched pathways**
  - E2F Targets
  - G2M Checkpoint
- **Normal-enriched pathways**
  - Metabolic and tissue differentiation programs

---

## Repository Structure

analysis/
00_setup.R
01_download_qc.R
02_deseq2.R
03_fgsea_hallmark.R
04_figures.R

results/
tables/
se_tcga_luad_raw.rds
dds_tcga_luad_raw.rds
dds_tcga_luad_deseq.rds
deseq2_luad_tumor_vs_normal.csv
deseq2_luad_tumor_vs_normal.rds
fgsea_hallmark_tcga_luad.csv
fgsea_hallmark_tcga_luad.rds
qc_summary_tcga_luad.csv
figures/
volcano_tcga_luad_tumor_vs_normal.png
hallmark_fgsea_tcga_luad_dotplot.png
pca_tcga_luad.png

README.md

---

## Reproducibility Notes
- All computationally intensive steps save intermediate objects to disk.
- Figures are generated exclusively from saved results.
- Scripts can be re-run without re-downloading TCGA data.

---

## License
This project is released under the MIT License. See the `LICENSE` file for details.