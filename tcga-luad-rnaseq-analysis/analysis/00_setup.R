# analysis/00_setup.R
options(stringsAsFactors = FALSE)
set.seed(1)

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(fgsea)
})

# Project directories
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Helper: safe read/write
read_rds <- function(path) readRDS(path)
write_rds <- function(obj, path) saveRDS(obj, path)