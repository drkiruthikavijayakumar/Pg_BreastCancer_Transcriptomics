# ==============================================================================
# 05_all_rnaseq_deseq2.R — Complete RNA-Seq Pipeline (GSE192887 & GSE297378)
# ==============================================================================

source("scripts/00_pipeline_functions.R")
library(GEOquery)
library(Biobase)
library(data.table)
library(readxl)

# --- 1. GSE192887 (HOEC: Control vs P. gingivalis; exclude Supernatant) -------
raw_192887  <- fread("data_raw/GSE192887/GSE192887_raw_counts.tsv.gz", data.table = FALSE)
meta_192887 <- pData(getGEO(filename = "data_raw/GSE192887_series_matrix.txt.gz"))

keep_192887 <- grepl("Control|P\\. gingivalis", meta_192887$title)
meta_192887 <- meta_192887[keep_192887, ]

colData_192887 <- data.frame(
  row.names = meta_192887$geo_accession,
  group = factor(ifelse(grepl("Control", meta_192887$title), "Control", "Infected"),
                 levels = c("Control", "Infected"))
)

rownames(raw_192887) <- as.character(raw_192887$GeneID)
counts_192887 <- round(as.matrix(raw_192887[, rownames(colData_192887)]))

res_192887 <- run_deseq2_pipeline(
  counts_mat = counts_192887,
  colData    = colData_192887,
  keytype    = "ENTREZID",
  dataset_id = "GSE192887",
  title_text = "GSE192887: P. gingivalis vs. Control (HOEC)"
)

# --- 2. GSE297378 (HOK-16B: NC1-3 vs Pg1-3; exclude ACh & PA) -----------------
raw_297378 <- as.data.frame(read_excel("data_raw/GSE297378/GSE297378_counts_all.xlsx"))
rownames(raw_297378) <- raw_297378$gene_id

keep_cols_297378 <- c("NC1", "NC2", "NC3", "Pg1", "Pg2", "Pg3")
counts_297378 <- round(as.matrix(raw_297378[, keep_cols_297378]))

colData_297378 <- data.frame(
  row.names = keep_cols_297378,
  group = factor(c("Control", "Control", "Control", "Infected", "Infected", "Infected"),
                 levels = c("Control", "Infected"))
)

res_297378 <- run_deseq2_pipeline(
  counts_mat = counts_297378,
  colData    = colData_297378,
  keytype    = "ENSEMBL",
  dataset_id = "GSE297378",
  title_text = "GSE297378: P. gingivalis vs. Control (HOK-16B)"
)