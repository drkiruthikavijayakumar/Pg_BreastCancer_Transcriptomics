# ==============================================================================
# 03_GSE192887_deseq2.R — Bulk RNA-Seq DESeq2 + Entrez->Symbol + Volcano Plot
# ==============================================================================

library(GEOquery)
library(Biobase)
library(SummarizedExperiment)
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(data.table)
library(ggplot2)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# 1. LOAD RAW INTEGER COUNTS & SAMPLE METADATA
raw <- fread("data_raw/GSE192887/GSE192887_raw_counts.tsv.gz", data.table = FALSE)
gse <- getGEO(filename = "data_raw/GSE192887_series_matrix.txt.gz")
if (is.list(gse)) gse <- gse[[1]]

# Handle both SummarizedExperiment (newer GEOquery) and ExpressionSet (older GEOquery)
meta <- if (inherits(gse, "SummarizedExperiment")) {
  as.data.frame(SummarizedExperiment::colData(gse))
} else {
  Biobase::pData(gse)
}

# 2. EXCLUDE SUPERNATANT SAMPLES (Keep only Control & P. gingivalis)
keep_samples <- grepl("Control|P\\. gingivalis", meta$title)
meta_sub <- meta[keep_samples, ]

# Build group factor with "Control" FIRST!
group <- ifelse(grepl("Control", meta_sub$title), "Control", "Infected")
colData <- data.frame(
  row.names = meta_sub$geo_accession,
  group = factor(group, levels = c("Control", "Infected"))
)
print(table(colData$group)) # Must show Control = 3, Infected = 3!
stopifnot(sum(colData$group == "Control") == 3,
          sum(colData$group == "Infected") == 3)

# 3. ALIGN COUNT MATRIX TO METADATA & PRE-FILTER
rownames(raw) <- as.character(raw$GeneID)
counts_mat <- round(as.matrix(raw[, rownames(colData)]))

# Safety check: Sample columns MUST match metadata row order!
stopifnot(all(colnames(counts_mat) == rownames(colData)))

# Manuscript filter: >= 10 counts in at least 3 samples
keep_genes <- rowSums(counts_mat >= 10) >= 3
counts_filtered <- counts_mat[keep_genes, ]
cat("Genes kept after filtering:", nrow(counts_filtered), "\n")

# 4. RUN DESEQ2
dds <- DESeqDataSetFromMatrix(countData = counts_filtered,
                              colData   = colData,
                              design    = ~ group)
dds <- DESeq(dds)

# Extract Infected vs Control (Control is baseline!)
res <- results(dds, contrast = c("group", "Infected", "Control"))
res_df <- as.data.frame(res)
res_df$EntrezID <- rownames(res_df)

# 5. MAP NCBI ENTREZ IDs TO OFFICIAL HGNC GENE SYMBOLS
res_df$Gene <- mapIds(org.Hs.eg.db,
                      keys      = res_df$EntrezID,
                      column    = "SYMBOL",
                      keytype   = "ENTREZID",
                      multiVals = "first")

# Remove unmapped genes & NA padj, then keep unique Gene Symbols (lowest padj)
res_df <- res_df[!is.na(res_df$Gene) & !is.na(res_df$padj), ]
res_df <- res_df[order(res_df$padj), ]
res_df <- res_df[!duplicated(res_df$Gene), ]

# 6. APPLY MANUSCRIPT CUTOFFS (padj < 0.05 & |log2FoldChange| > 0.585)
res_df$Direction <- "Not Sig"
res_df$Direction[res_df$padj < 0.05 & res_df$log2FoldChange >  0.585] <- "Up"
res_df$Direction[res_df$padj < 0.05 & res_df$log2FoldChange < -0.585] <- "Down"
print(table(res_df$Direction))

# Biological Sanity Check: Classic P. gingivalis inflammatory markers should be UP!
print(res_df[res_df$Gene %in% c("IL6", "CXCL8", "TNF", "PTGS2", "NFKBIA"),
             c("Gene", "log2FoldChange", "padj", "Direction")])

# Save CSVs
write.csv(res_df, "results/GSE192887_all_genes.csv", row.names = FALSE)
write.csv(res_df[res_df$Direction != "Not Sig", ],
          "results/GSE192887_sig_DEGs.csv", row.names = FALSE)

# 7. GENERATE 300-DPI VOLCANO PLOT
volcano_192887 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = Direction)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Down" = "#2b5c8f", "Not Sig" = "grey70", "Up" = "#c0392b")) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_classic(base_size = 12) +
  labs(title = "GSE192887: P. gingivalis vs. Control (HOEC)",
       x = expression(log[2]*" Fold Change"),
       y = expression(-log[10]*"(FDR)"))

print(volcano_192887)
ggsave("results/figures/Volcano_GSE192887.png", plot = volcano_192887, width = 7, height = 6, dpi = 300)