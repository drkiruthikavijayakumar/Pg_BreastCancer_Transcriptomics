# ==============================================================================
# 02_limma_microarray_template.R — Standard limma DEG + Volcano Plot
# ==============================================================================

library(GEOquery)
library(Biobase)
library(SummarizedExperiment)
library(limma)
library(ggplot2)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# 1. LOAD DATASET (Change filename here for each microarray dataset)
gse <- getGEO(filename = "data_raw/GSE42568_series_matrix.txt.gz",
              destdir = "data_raw")
if (is.list(gse)) gse <- gse[[1]]

# Handle both SummarizedExperiment (newer GEOquery) and ExpressionSet (older GEOquery)
if (inherits(gse, "SummarizedExperiment")) {
  expr  <- as.matrix(SummarizedExperiment::assay(gse))
  meta  <- as.data.frame(SummarizedExperiment::colData(gse), optional = TRUE)
  annot <- as.data.frame(SummarizedExperiment::rowData(gse), optional = TRUE)
} else {
  expr  <- Biobase::exprs(gse)   # Numeric matrix: probes x samples
  meta  <- Biobase::pData(gse)   # Sample info table
  annot <- Biobase::fData(gse)   # Probe-to-Gene dictionary
}

# 2. VERIFY / APPLY LOG2 SCALE (Standard GEO2R check)
qx <- as.numeric(quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
needs_log2 <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
if (needs_log2) {
  expr[expr <= 0] <- NA
  expr <- log2(expr)
  cat("Applied log2 transformation!\n")
} else {
  cat("Already on log2 scale.\n")
}

# 3. DEFINE SAMPLE GROUPS (Inspect meta$title / characteristics_ch1 first!)
# In GSE42568: check which column says "normal" vs "breast cancer"
group_text <- paste(meta$title, meta$source_name_ch1)
keep_samples <- grepl("normal|breast cancer|tumor|carcinoma", group_text, ignore.case = TRUE)

# Subset both matrix & metadata to keep only target samples
expr <- expr[, keep_samples, drop = FALSE]
meta <- meta[keep_samples, ]
group_text <- group_text[keep_samples]

# Create Factor with Control/Normal FIRST!
group <- ifelse(grepl("normal", group_text, ignore.case = TRUE), "Normal", "Tumor")
group <- factor(group, levels = c("Normal", "Tumor"))
print(table(group)) # Verify counts: should show Normal = 17, Tumor = 104!

# 4. CLEAN PROBES & MAP TO GENE SYMBOLS
# Check exact symbol column name in annot (usually "Gene Symbol" on GPL96/GPL570)
print(colnames(annot))
sym_col <- intersect(c("Gene Symbol", "Gene.Symbol"), colnames(annot))[1]
if (is.na(sym_col)) stop("Could not find 'Gene Symbol' column in feature annotation!")
gene_symbols <- as.character(annot[[sym_col]])

# Filter out blanks, NA, ambiguous "///", and "lnc-" entries
valid_probe <- !is.na(gene_symbols) &
  gene_symbols != "" &
  !grepl("///", gene_symbols) &
  !grepl("^lnc-", gene_symbols, ignore.case = TRUE)

expr_clean <- expr[valid_probe, , drop = FALSE]
symbols_clean <- gene_symbols[valid_probe]

# Collapse duplicate probes mapping to the same gene using avereps()
expr_gene <- avereps(expr_clean, ID = symbols_clean)

# 5. RUN LIMMA LINEAR MODEL + eBayes + BH FDR
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

fit <- lmFit(expr_gene, design)
contrast_mat <- makeContrasts(Tumor - Normal, levels = design) # Case - Control!
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)

res <- topTable(fit2, number = Inf, adjust.method = "BH")
res$Gene <- rownames(res)

# 6. APPLY MANUSCRIPT DEG CUTOFFS (FDR < 0.05 & |logFC| > 0.585)
res$Direction <- "Not Sig"
res$Direction[res$adj.P.Val < 0.05 & res$logFC >  0.585] <- "Up"
res$Direction[res$adj.P.Val < 0.05 & res$logFC < -0.585] <- "Down"
print(table(res$Direction))

# Save full table & significant DEGs only
write.csv(res, "results/GSE42568_all_genes.csv", row.names = FALSE)
sig_degs <- res[res$Direction != "Not Sig", ]
write.csv(sig_degs, "results/GSE42568_sig_DEGs.csv", row.names = FALSE)

# 7. GENERATE 300-DPI VOLCANO PLOT
volcano <- ggplot(res, aes(x = logFC, y = -log10(adj.P.Val), color = Direction)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Down" = "#2b5c8f", "Not Sig" = "grey70", "Up" = "#c0392b")) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_classic(base_size = 12) +
  labs(title = "GSE42568: Primary Breast Cancer vs. Normal",
       x = expression(log[2]*" Fold Change"),
       y = expression(-log[10]*"(FDR)"))

print(volcano)
ggsave("results/figures/Volcano_GSE42568.png", plot = volcano, width = 7, height = 6, dpi = 300)
