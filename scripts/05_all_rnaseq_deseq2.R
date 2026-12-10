# ==============================================================================
# 05_all_rnaseq_deseq2.R — Complete RNA-Seq Pipeline (GSE192887 & GSE297378)
# ==============================================================================

source("scripts/00_pipeline_functions.R")
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(data.table)
  library(readxl)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

get_geo_meta <- function(filepath) {
  if ("returnType" %in% names(formals(GEOquery::getGEO))) {
    obj <- getGEO(filename = filepath, destdir = "data_raw", returnType = "ExpressionSet")
  } else {
    obj <- getGEO(filename = filepath, destdir = "data_raw")
  }
  if (is.list(obj)) obj <- obj[[1]]
  if (inherits(obj, "SummarizedExperiment")) {
    return(as.data.frame(SummarizedExperiment::colData(obj), check.names = FALSE))
  }
  return(pData(obj))
}

# ==============================================================================
# --- 1. GSE192887 (HOEC: Control vs P. gingivalis; exclude Supernatant) -------
# ==============================================================================
raw_192887  <- fread("data_raw/GSE192887/GSE192887_raw_counts.tsv.gz", data.table = FALSE)
meta_192887 <- get_geo_meta("data_raw/GSE192887_series_matrix.txt.gz")

# Explicitly exclude any Supernatant samples even if their title mentions P. gingivalis
keep_192887 <- grepl("Control|P\\. gingivalis", meta_192887$title, ignore.case = TRUE) &
  !grepl("supernatant", meta_192887$title, ignore.case = TRUE)
meta_192887 <- meta_192887[keep_192887, ]

print(meta_192887[, c("geo_accession", "title")])

colData_192887 <- data.frame(
  row.names = meta_192887$geo_accession,
  group = factor(ifelse(grepl("Control", meta_192887$title, ignore.case = TRUE),
                        "Control", "Infected"),
                 levels = c("Control", "Infected"))
)
stopifnot(sum(colData_192887$group == "Control") == 3,
          sum(colData_192887$group == "Infected") == 3,
          all(rownames(colData_192887) %in% colnames(raw_192887)))

rownames(raw_192887) <- as.character(raw_192887$GeneID)
counts_192887 <- as.matrix(raw_192887[, rownames(colData_192887)])
storage.mode(counts_192887) <- "numeric"
counts_192887 <- round(counts_192887)

res_192887 <- run_deseq2_pipeline(
  counts_mat = counts_192887,
  colData    = colData_192887,
  keytype    = "ENTREZID",
  dataset_id = "GSE192887",
  title_text = "GSE192887: P. gingivalis vs. Control (HOEC)"
)

# ==============================================================================
# --- 2. GSE297378 (HOK-16B: NC1-3 vs Pg1-3; exclude ACh & PA) -----------------
# ==============================================================================
meta_297378 <- get_geo_meta("data_raw/GSE297378_series_matrix.txt.gz")
print(meta_297378[, c("geo_accession", "title")])

raw_297378 <- as.data.frame(read_excel("data_raw/GSE297378/GSE297378_counts_all.xlsx"))
cat("GSE297378 columns:", paste(colnames(raw_297378), collapse = ", "), "\n")
cat("First 5 gene_id values:", paste(head(raw_297378$gene_id, 5), collapse = ", "), "\n")

keep_cols_297378 <- c("NC1", "NC2", "NC3", "Pg1", "Pg2", "Pg3")
stopifnot("gene_id" %in% colnames(raw_297378),
          all(keep_cols_297378 %in% colnames(raw_297378)))

# Strip Ensembl version suffix (e.g. ENSG00000123456.12 -> ENSG00000123456) if unique
clean_ens <- sub("\\.\\d+$", "", as.character(raw_297378$gene_id))
if (!anyDuplicated(clean_ens)) {
  rownames(raw_297378) <- clean_ens
} else {
  rownames(raw_297378) <- make.unique(clean_ens)
}

counts_297378 <- as.matrix(raw_297378[, keep_cols_297378])
storage.mode(counts_297378) <- "numeric"
counts_297378 <- round(counts_297378)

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

# --- Summary & Quick Sanity Check ---------------------------------------------
cat("\n=== RNA-SEQ DEG SUMMARY ===\n")
for (nm in c("GSE192887", "GSE297378")) {
  r <- if (nm == "GSE192887") res_192887 else res_297378
  cat("\n", nm, ":\n", sep = "")
  if ("Direction" %in% colnames(r)) print(table(r$Direction))
  print(head(r[r$Direction == "Up", ], 5))
}