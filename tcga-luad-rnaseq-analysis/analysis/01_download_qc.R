# analysis/01_download_qc.R
# This step is the Data acquisition and QC step
source("analysis/00_setup.R")

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

# NOTE: This script downloads TCGA data; may take time and require internet.
# Query: LUAD RNA-seq counts for Primary Tumor (TP) and Solid Tissue Normal (NT)

query <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = c("Primary Tumor", "Solid Tissue Normal")
)

if (!file.exists("results/tables/se_tcga_luad_raw.rds")) {
  gdc_dir <- "C:/gdc"
  dir.create(gdc_dir, recursive = TRUE, showWarnings = FALSE)
  
  GDCdownload(
    query,
    directory = gdc_dir,
    method = "api",
    files.per.chunk = 20
  )
  se <- GDCprepare(query, directory = gdc_dir)
  
  saveRDS(se, "results/tables/se_tcga_luad_raw.rds")
  
} else {
  
  se <- readRDS("results/tables/se_tcga_luad_raw.rds")
  
}

# Convert to DESeq2 object (counts + metadata)
dds <- DESeqDataSet(se, design = ~ 1)

# Save raw-ish starting point for downstream scripts
saveRDS(dds, "results/tables/dds_tcga_luad_raw.rds")

# Minimal QC summaries (optional to save as tables)
counts <- assay(se)
qc <- tibble(
  sample = colnames(counts),
  library_size = colSums(counts),
  detected_genes = colSums(counts > 0)
)
readr::write_csv(qc, "results/tables/qc_summary_tcga_luad.csv")
