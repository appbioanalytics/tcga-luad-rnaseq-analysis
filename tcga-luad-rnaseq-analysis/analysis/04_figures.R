# analysis/04_figures.R
# This step creates all figures from saved tables
source("analysis/00_setup.R")
library(ggplot2)

de <- readr::read_csv(
  "results/tables/deseq2_luad_tumor_vs_normal.csv",
  show_col_types = FALSE
)

fg <- readr::read_csv(
  "results/tables/fgsea_hallmark_tcga_luad.csv",
  show_col_types = FALSE
) |>
  
  arrange(padj) |>
  mutate(direction = ifelse(NES > 0, "Tumor", "Normal"))

# Volcano
p_volcano <- de |>
  mutate(sig = !is.na(padj) & padj < 0.05) |>
  mutate(padj_plot = pmax(padj, 1e-300, na.rm = TRUE)) |>
  ggplot(aes(x = log2FoldChange, y = -log10(padj_plot))) +
  geom_point(aes(color = sig), size = 1, alpha = 0.6) +
  scale_color_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "TCGA-LUAD Tumor vs Normal: Differential Expression",
    x = "log2 Fold Change (Tumor / Normal)",
    y = "-log10 adjusted p-value"
  ) +
  theme_classic()

ggsave("results/figures/volcano_tcga_luad_tumor_vs_normal.png", p_volcano, width = 8, height = 6, dpi = 300)

# Hallmark dotplot
p_fgsea <- fg |>
  slice_head(n = 15) |>
  mutate(pathway = forcats::fct_reorder(pathway, NES)) |>
  ggplot(aes(x = NES, y = pathway)) +
  geom_point(aes(size = size, color = direction), alpha = 0.9) +
  labs(
    title = "TCGA-LUAD Hallmark GSEA (Tumor vs Normal)",
    x = "Normalized Enrichment Score (NES)",
    y = NULL,
    size = "Gene set size"
  ) +
  theme_classic()

ggsave("results/figures/hallmark_fgsea_tcga_luad_dotplot.png", p_fgsea, width = 9, height = 6, dpi = 300)

# PCA (VST) plot

library(DESeq2)

dds_pca <- readRDS("results/tables/dds_tcga_luad_deseq.rds")

vsd <- vst(dds_pca, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(
    title = "TCGA-LUAD PCA (VST-normalized expression)",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  ) +
  theme_classic()

ggsave(
  "results/figures/pca_tcga_luad.png",
  p_pca,
  width = 7,
  height = 6,
  dpi = 300
)
