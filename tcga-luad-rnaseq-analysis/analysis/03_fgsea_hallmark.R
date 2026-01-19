# analysis/03_fgsea_hallmark.R
# This step takes the DE results and generates ranks of each in terms of expression, runs 'fgsea', and exports a CSV
source("analysis/00_setup.R")

suppressPackageStartupMessages({
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

res <- readRDS("results/tables/deseq2_luad_tumor_vs_normal.rds")
res_tbl <- as.data.frame(res) |> tibble::rownames_to_column("ensembl")

# Build ranks from Wald stat
ranks <- res_tbl |>
  mutate(ensembl = sub("\\..*", "", ensembl)) |>
  filter(!is.na(stat)) |>
  dplyr::select(ensembl, stat) |>
  deframe()
ranks <- sort(ranks, decreasing = TRUE)

# Map Ensembl -> Entrez for MSigDB Hallmark
map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = names(ranks),
  keytype = "ENSEMBL",
  columns = c("ENTREZID")
) |>
  filter(!is.na(ENTREZID)) |>
  distinct(ENSEMBL, ENTREZID)

ranks_entrez <- ranks[map$ENSEMBL]
names(ranks_entrez) <- map$ENTREZID

# Deduplicate Entrez IDs by keeping the max absolute statistic per Entrez gene
ranks_entrez <- tapply(ranks_entrez, names(ranks_entrez), function(x) x[which.max(abs(x))])
ranks_entrez <- sort(ranks_entrez, decreasing = TRUE)


# Hallmark pathways
hallmark <- msigdbr(species = "Homo sapiens", category = "H") |>
  distinct(gs_name, entrez_gene) |>
  group_by(gs_name) |>
  summarise(genes = list(as.character(entrez_gene)), .groups = "drop")

pathways <- hallmark$genes
names(pathways) <- hallmark$gs_name

fg <- fgsea(
  pathways = pathways,
  stats = ranks_entrez,
  minSize = 15,
  maxSize = 500,
  nperm = 10000
) |>
  as_tibble() |>
  arrange(padj)

write_csv(fg, "results/tables/fgsea_hallmark_tcga_luad.csv")
saveRDS(fg, "results/tables/fgsea_hallmark_tcga_luad.rds")
