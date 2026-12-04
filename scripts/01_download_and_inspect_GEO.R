# ==============================================================================
# 01_download_and_inspect_GEO.R — Download & inspect all 8 GEO cohorts
# Project: Identification of P. gingivalis-Induced Prognostic Gene Signatures
# ==============================================================================

library(GEOquery)
library(Biobase)
library(data.table)

# Give R 10 minutes per download so large GEO files don't time out
options(timeout = 600)

# --- A. Download Microarray Series Matrix Files (6 datasets) ------------------
microarray_ids <- c("GSE9723", "GSE12121", "GSE87539",   # Arm A (P. gingivalis)
                    "GSE42568", "GSE45827", "GSE10810")  # Arm B (Breast Cancer)

for (id in microarray_ids) {
  cat("Downloading microarray:", id, "\n")
  getGEO(id, destdir = "data_raw", GSEMatrix = TRUE)
}

getGEOSuppFiles("GSE87539", baseDir = "data_raw")

# For GSE87539 (GPL22516): Download sister platform GPL23178 for gene symbols
gpl23178 <- getGEO("GPL23178", destdir = "data_raw")


# --- B. Download Bulk RNA-Seq Raw Count Files (2 datasets) --------------------
# 1. GSE192887: Download NCBI pre-computed raw integer counts + metadata
dir.create("data_raw/GSE192887", recursive = TRUE, showWarnings = FALSE)
url_192887 <- "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE192887&format=file&file=GSE192887_raw_counts_GRCh38.p13_NCBI.tsv.gz"
download.file(url_192887,
              destfile = "data_raw/GSE192887/GSE192887_raw_counts.tsv.gz",
              mode = "wb")
getGEO("GSE192887", destdir = "data_raw", GSEMatrix = TRUE)

# 2. GSE297378: Download supplementary Excel raw count matrix + metadata
getGEOSuppFiles("GSE297378", baseDir = "data_raw")
getGEO("GSE297378", destdir = "data_raw", GSEMatrix = TRUE)


# --- C. Verify All Downloaded Files -------------------------------------------
list.files("data_raw", recursive = TRUE)


# --- D. Example Metadata Inspection ("Who is Who?") ---------------------------
gse_bc1 <- getGEO(filename = "data_raw/GSE42568_series_matrix.txt.gz")
meta_bc1 <- pData(gse_bc1)
View(meta_bc1[, c("geo_accession", "title", "source_name_ch1")])