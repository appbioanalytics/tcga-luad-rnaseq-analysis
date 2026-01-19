# analysis/02_deseq2.R
# This step is the statistics, filtering data, differential expression calculated for each gene 
source("analysis/00_setup.R")

# Load starting dds (either from 01_download_qc.R or your existing object)
# If you already have a final dds saved somewhere, point to it here.
dds <- readRDS("results/tables/dds_tcga_luad_raw.rds")
print(colnames(colData(dds)))
# Create Tumor vs Normal condition from sample_type
colData(dds)$condition <- factor(
  ifelse(colData(dds)$sample_type == "Solid Tissue Normal", "Normal", "Tumor"),
  levels = c("Normal", "Tumor")
)

# Set condition (you may already have this in colData; adjust accordingly)
# Example assumes colData has a column named "shortLetterCode" or similar.
# Replace this with your actual metadata field names.
# colData(dds)$condition <- factor(..., levels = c("Normal", "Tumor"))

# Filtering
keep <- rowSums(counts(dds) >= 10) >= 5
dds <- dds[keep, ]

# Design + DE
design(dds) <- ~ condition
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Tumor", "Normal"))
res_df <- as.data.frame(res) |> tibble::rownames_to_column("gene_id")

# Save (LUAD-specific filenames)
saveRDS(res, "results/tables/deseq2_luad_tumor_vs_normal.rds")
readr::write_csv(res_df, "results/tables/deseq2_luad_tumor_vs_normal.csv")

# Save dds used for DE
saveRDS(dds, "results/tables/dds_tcga_luad_deseq.rds")
