# ==============================================================================
# 00_pipeline_functions.R — Reusable limma (lowest adj.P.Val) & DESeq2 Functions
# ==============================================================================

library(limma)
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)

# --- FUNCTION 1: Clean Microarray Matrix (log2 check + remove /// & lnc-) ---
prepare_microarray <- function(expr, gene_symbols) {
  # 1. Auto-check & apply log2 if raw intensities
  qx <- as.numeric(quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
  if ((qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
    expr[expr <= 0] <- NA
    expr <- log2(expr)
    cat("  -> Applied log2 transformation.\n")
  } else {
    cat("  -> Already on log2 scale.\n")
  }
  
  # 2. Keep only clean protein-coding symbols (no NA, blank, ///, or lnc-)
  gene_symbols <- trimws(as.character(gene_symbols))
  valid <- !is.na(gene_symbols) &
    gene_symbols != "" &
    !grepl("///", gene_symbols) &
    !grepl("^lnc-", gene_symbols, ignore.case = TRUE)
  
  expr_clean <- expr[valid, , drop = FALSE]
  sym_clean  <- gene_symbols[valid]
  
  # 3. Assign unique probe IDs & attach gene symbols for lowest-adj.P.Val selection
  rownames(expr_clean) <- paste0("P_", seq_len(nrow(expr_clean)))
  names(sym_clean) <- rownames(expr_clean)
  attr(expr_clean, "gene_symbols") <- sym_clean
  return(expr_clean)
}

# --- FUNCTION 2: Run limma + Keep Lowest adj.P.Val Probe + Volcano Plot ---
run_limma_pipeline <- function(expr_gene, group, dataset_id, title_text) {
  lvls <- levels(group)
  stopifnot(length(lvls) == 2)
  sym_map <- attr(expr_gene, "gene_symbols")
  
  design <- model.matrix(~ 0 + group)
  colnames(design) <- lvls
  
  fit <- lmFit(expr_gene, design)
  contrast_str <- paste0(lvls[2], "-", lvls[1])  # Case - Control
  contrast_mat <- makeContrasts(contrasts = contrast_str, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contrast_mat))
  
  res <- topTable(fit2, number = Inf, adjust.method = "BH")
  
  if (!is.null(sym_map)) {
    res$Gene <- sym_map[rownames(res)]
    res <- res[!is.na(res$adj.P.Val) & !is.na(res$Gene), ]
    res <- res[order(res$adj.P.Val), ]
    res <- res[!duplicated(res$Gene), ]   # Keep probe with lowest adj.P.Val!
  } else {
    res$Gene <- rownames(res)
    res <- res[!is.na(res$adj.P.Val), ]
  }
  
  res$Direction <- "Not Sig"
  res$Direction[res$adj.P.Val < 0.05 & res$logFC >  0.585] <- "Up"
  res$Direction[res$adj.P.Val < 0.05 & res$logFC < -0.585] <- "Down"
  
  cat("\n===", dataset_id, "(limma - lowest adj.P.Val) ===", "\n")
  print(table(group))
  print(table(res$Direction))
  
  write.csv(res, paste0("results/", dataset_id, "_all_genes.csv"), row.names = FALSE)
  write.csv(res[res$Direction != "Not Sig", ],
            paste0("results/", dataset_id, "_sig_DEGs.csv"), row.names = FALSE)
  
  p <- ggplot(res, aes(x = logFC, y = -log10(pmax(adj.P.Val, 1e-300)), color = Direction)) +
    geom_point(alpha = 0.6, size = 1.4) +
    scale_color_manual(values = c("Down" = "#2b5c8f", "Not Sig" = "grey70", "Up" = "#c0392b")) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    theme_classic(base_size = 12) +
    labs(title = title_text,
         x = expression(log[2]*" Fold Change"),
         y = expression(-log[10]*"(FDR)"))
  
  ggsave(paste0("results/figures/Volcano_", dataset_id, ".png"),
         plot = p, width = 7, height = 6, dpi = 300)
  return(res)
}

# --- FUNCTION 3: Run DESeq2 + Map IDs + Save CSVs + 300-DPI Volcano Plot ---
run_deseq2_pipeline <- function(counts_mat, colData, keytype, dataset_id, title_text) {
  stopifnot(all(colnames(counts_mat) == rownames(colData)))
  
  keep_genes <- rowSums(counts_mat >= 10) >= 3
  counts_filt <- counts_mat[keep_genes, ]
  
  dds <- DESeqDataSetFromMatrix(countData = counts_filt,
                                colData   = colData,
                                design    = ~ group)
  dds <- DESeq(dds)
  
  lvls <- levels(colData$group)
  res <- results(dds, contrast = c("group", lvls[2], lvls[1]))
  res_df <- as.data.frame(res)
  
  clean_ids <- gsub("\\..*", "", rownames(res_df))
  res_df$Gene <- mapIds(org.Hs.eg.db,
                        keys      = clean_ids,
                        column    = "SYMBOL",
                        keytype   = keytype,
                        multiVals = "first")
  
  res_df <- res_df[!is.na(res_df$Gene) & !is.na(res_df$padj), ]
  res_df <- res_df[order(res_df$padj), ]
  res_df <- res_df[!duplicated(res_df$Gene), ]
  
  res_df$Direction <- "Not Sig"
  res_df$Direction[res_df$padj < 0.05 & res_df$log2FoldChange >  0.585] <- "Up"
  res_df$Direction[res_df$padj < 0.05 & res_df$log2FoldChange < -0.585] <- "Down"
  
  cat("\n===", dataset_id, "(DESeq2) ===", "\n")
  print(table(colData$group))
  print(table(res_df$Direction))
  
  write.csv(res_df, paste0("results/", dataset_id, "_all_genes.csv"), row.names = FALSE)
  write.csv(res_df[res_df$Direction != "Not Sig", ],
            paste0("results/", dataset_id, "_sig_DEGs.csv"), row.names = FALSE)
  
  p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pmax(padj, 1e-300)), color = Direction)) +
    geom_point(alpha = 0.6, size = 1.4) +
    scale_color_manual(values = c("Down" = "#2b5c8f", "Not Sig" = "grey70", "Up" = "#c0392b")) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    theme_classic(base_size = 12) +
    labs(title = title_text,
         x = expression(log[2]*" Fold Change"),
         y = expression(-log[10]*"(FDR)"))
  
  ggsave(paste0("results/figures/Volcano_", dataset_id, ".png"),
         plot = p, width = 7, height = 6, dpi = 300)
  return(res_df)
}