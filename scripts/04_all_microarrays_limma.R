# ==============================================================================
# 04_all_microarrays_limma.R — Complete Microarray Pipeline (Arm A + Arm B)
# ==============================================================================

source("scripts/00_pipeline_functions.R")
library(GEOquery)
library(Biobase)
library(data.table)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

load_gse_matrix <- function(filepath, destdir = "data_raw") {
  if ("returnType" %in% names(formals(GEOquery::getGEO))) {
    obj <- getGEO(filename = filepath, destdir = destdir, returnType = "ExpressionSet")
  } else {
    obj <- getGEO(filename = filepath, destdir = destdir)
  }
  if (is.list(obj)) obj <- obj[[1]]
  
  # Safety fallback in case GEOquery ever returns a SummarizedExperiment
  if (inherits(obj, "SummarizedExperiment")) {
    pd <- as.data.frame(SummarizedExperiment::colData(obj), check.names = FALSE)
    fd <- as.data.frame(SummarizedExperiment::rowData(obj), check.names = FALSE)
    if (length(SummarizedExperiment::assays(obj)) > 0 && nrow(obj) > 0) {
      mat <- as.matrix(SummarizedExperiment::assay(obj))
      rownames(pd) <- colnames(mat)
      rownames(fd) <- rownames(mat)
      obj <- Biobase::ExpressionSet(
        assayData   = mat,
        phenoData   = Biobase::AnnotatedDataFrame(pd),
        featureData = Biobase::AnnotatedDataFrame(fd)
      )
    } else {
      mat <- matrix(numeric(0), nrow = 0, ncol = nrow(pd),
                    dimnames = list(NULL, rownames(pd)))
      obj <- Biobase::ExpressionSet(
        assayData = mat,
        phenoData = Biobase::AnnotatedDataFrame(pd)
      )
    }
  }
  return(obj)
}

# ==============================================================================
# ARM B: PRIMARY BREAST CANCER COHORTS (GPL570)
# ==============================================================================

# --- 1. GSE42568 (17 Normal vs 104 Tumor) -------------------------------------
g42 <- load_gse_matrix("data_raw/GSE42568_series_matrix.txt.gz")
m42 <- pData(g42)
grp42 <- factor(ifelse(grepl("normal", paste(m42$title, m42$source_name_ch1), ignore.case = TRUE),
                       "Normal", "Tumor"),
                levels = c("Normal", "Tumor"))
stopifnot(sum(grp42 == "Normal") == 17, sum(grp42 == "Tumor") == 104)

expr42 <- prepare_microarray(exprs(g42), fData(g42)$`Gene Symbol`)
res_42568 <- run_limma_pipeline(expr42, grp42, "GSE42568",
                                "GSE42568: Primary Breast Cancer vs. Normal")

# --- 2. GSE45827 (11 Normal vs 130 Tumor; EXCLUDE 14 Human CellLine) ----------
g45 <- load_gse_matrix("data_raw/GSE45827_series_matrix.txt.gz")
m45 <- pData(g45)
keep45 <- m45$source_name_ch1 != "Human CellLine"
m45 <- m45[keep45, ]
grp45 <- factor(ifelse(m45$source_name_ch1 == "Human Normal", "Normal", "Tumor"),
                levels = c("Normal", "Tumor"))
stopifnot(sum(grp45 == "Normal") == 11, sum(grp45 == "Tumor") == 130)

expr45 <- prepare_microarray(exprs(g45)[, keep45], fData(g45)$`Gene Symbol`)
res_45827 <- run_limma_pipeline(expr45, grp45, "GSE45827",
                                "GSE45827: Primary Breast Cancer vs. Normal")

# --- 3. GSE10810 (27 Normal vs 31 Tumor) --------------------------------------
g10 <- load_gse_matrix("data_raw/GSE10810_series_matrix.txt.gz")
m10 <- pData(g10)
grp10 <- factor(ifelse(grepl("^Control", m10$title, ignore.case = TRUE), "Normal", "Tumor"),
                levels = c("Normal", "Tumor"))
stopifnot(sum(grp10 == "Normal") == 27, sum(grp10 == "Tumor") == 31)

expr10 <- prepare_microarray(exprs(g10), fData(g10)$`Gene Symbol`)
res_10810 <- run_limma_pipeline(expr10, grp10, "GSE10810",
                                "GSE10810: Invasive Breast Carcinoma vs. Normal")

# ==============================================================================
# ARM A: P. GINGIVALIS-INFECTED ORAL EPITHELIAL COHORTS
# ==============================================================================

# --- 4. GSE9723 (4 Sham vs 4 P. gingivalis; EXCLUDE A. actinomycetemcomitans) -
g97 <- load_gse_matrix("data_raw/GSE9723_series_matrix.txt.gz")
m97 <- pData(g97)
keep97 <- grepl("Sham infected|Porphyromonas gingivalis", m97$title, ignore.case = TRUE) &
  !grepl("actinomycetemcomitans", m97$title, ignore.case = TRUE)
m97 <- m97[keep97, ]
grp97 <- factor(ifelse(grepl("Sham", m97$title, ignore.case = TRUE), "Control", "Infected"),
                levels = c("Control", "Infected"))
stopifnot(sum(grp97 == "Control") == 4, sum(grp97 == "Infected") == 4)

expr97 <- prepare_microarray(exprs(g97)[, keep97], fData(g97)$`Gene Symbol`)
res_9723 <- run_limma_pipeline(expr97, grp97, "GSE9723",
                               "GSE9723: P. gingivalis vs. Sham (HIGK)")

# --- 5. GSE12121 (4 Sham vs 4 P. gingivalis; EXCLUDE S. gordonii) -------------
g12 <- load_gse_matrix("data_raw/GSE12121_series_matrix.txt.gz")
m12 <- pData(g12)
keep12 <- grepl("Sham infected|Porphyromonas gingivalis", m12$title, ignore.case = TRUE) &
  !grepl("gordonii|mixed", m12$title, ignore.case = TRUE)
m12 <- m12[keep12, ]
grp12 <- factor(ifelse(grepl("Sham", m12$title, ignore.case = TRUE), "Control", "Infected"),
                levels = c("Control", "Infected"))
stopifnot(sum(grp12 == "Control") == 4, sum(grp12 == "Infected") == 4)

expr12 <- prepare_microarray(exprs(g12)[, keep12], fData(g12)$`Gene Symbol`)
res_12121 <- run_limma_pipeline(expr12, grp12, "GSE12121",
                                "GSE12121: P. gingivalis vs. Sham (HIGK)")

# --- 6. GSE87539 (HIOEC 15-week P. gingivalis vs Control; GPL23178 mapping) ---
con87 <- gzfile("data_raw/GSE87539/GSE87539_Gene_Level-Normalized.SST-RMA-GENE-FULL.TXT.gz", "rt")
g87 <- read.delim(con87, comment.char = "#", check.names = FALSE)
close(con87)

t23178 <- GEOquery::Table(getGEO(filename = "data_raw/GPL23178.soft.gz"))

# Extract clean Gene Symbol (2nd field in "//") while dropping lnc- & NONHSA*
extract_gpl23178_symbol <- function(ga_vec) {
  vapply(strsplit(as.character(ga_vec), " /// ", fixed = TRUE), function(chunks) {
    if (length(chunks) == 0 || all(chunks == "" | is.na(chunks))) return("")
    parts <- strsplit(chunks, " // ", fixed = TRUE)
    syms <- vapply(parts, function(p) if (length(p) >= 2) trimws(p[2]) else "", character(1))
    syms <- unique(syms[syms != "" & syms != "---" &
                          !grepl("^lnc-|^NONHSA", syms, ignore.case = TRUE)])
    if (length(syms) == 1) return(syms)
    if (length(syms) > 1)  return(paste(syms, collapse = " /// ")) # Ambiguous -> removed
    return("")
  }, character(1))
}

t23178$CleanSymbol <- extract_gpl23178_symbol(t23178$gene_assignment)

# Match GSE87539 transcript_cluster_id to GPL23178 ID
idx87 <- match(g87$transcript_cluster_id, t23178$ID)
sym87 <- t23178$CleanSymbol[idx87]

# Print GSE87539 metadata & column names to confirm RNA1 = Control, RNA2 = Infected
g87_meta <- pData(load_gse_matrix("data_raw/GSE87539-GPL22516_series_matrix.txt.gz"))
print(g87_meta[, c("geo_accession", "title", "source_name_ch1")])

# Select the 6 signal columns (RNA1 = Control, RNA2 = 15-week P. gingivalis)
sig_cols87 <- grep("sst-rma-gene-full-Signal", colnames(g87), value = TRUE)
print(sig_cols87)

grp87 <- factor(ifelse(grepl("^RNA1", sig_cols87), "Control", "Infected"),
                levels = c("Control", "Infected"))
stopifnot(sum(grp87 == "Control") == 3, sum(grp87 == "Infected") == 3)

expr87 <- prepare_microarray(as.matrix(g87[, sig_cols87]), sym87)
res_87539 <- run_limma_pipeline(expr87, grp87, "GSE87539",
                                "GSE87539: 15-week P. gingivalis vs. Control (HIOEC)")

# --- Summary across all 6 cohorts ---------------------------------------------
all_res <- list(GSE42568 = res_42568, GSE45827 = res_45827, GSE10810 = res_10810,
                GSE9723  = res_9723,  GSE12121 = res_12121, GSE87539 = res_87539)
cat("\n=== DEG SUMMARY ===\n")
for (nm in names(all_res)) {
  cat(nm, ":\n")
  if ("Direction" %in% colnames(all_res[[nm]])) print(table(all_res[[nm]]$Direction))
}