# ==============================================================================
# 07_enrichment_analysis.R — Stage 4: GO, KEGG, WikiPathways & MSigDB Hallmarks
# ==============================================================================

# 1. Install enrichment packages once if missing
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
bioc_enrich <- c("clusterProfiler", "enrichplot")
miss_e <- setdiff(bioc_enrich, rownames(installed.packages()))
if (length(miss_e) > 0) BiocManager::install(miss_e, ask = FALSE, update = FALSE)

library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(msigdbr)
library(ggplot2)

# 2. Load your 73 shared genes & convert Symbols -> Entrez IDs (for KEGG/WP)
shared_df <- read.csv("results/Shared_Pg_BC_Master.csv")
genes_sym <- unique(as.character(shared_df$Gene))
cat("Loaded shared signature genes:", length(genes_sym), "\n")

genes_entrez <- na.omit(mapIds(org.Hs.eg.db,
                               keys      = genes_sym,
                               column    = "ENTREZID",
                               keytype   = "SYMBOL",
                               multiVals = "first"))

# Helper to save CSV + 300-DPI Bubble Plot cleanly
save_enrich <- function(obj, name, title_txt, n_show = 15) {
  df <- as.data.frame(obj)
  if (nrow(df) == 0) {
    cat("  ->", name, ": 0 significant terms at FDR <= 0.05\n")
    return(invisible(NULL))
  }
  cat("  ->", name, ":", nrow(df), "significant terms\n")
  write.csv(df, paste0("results/Enrich_", name, ".csv"), row.names = FALSE)
  
  p <- dotplot(obj, showCategory = min(n_show, nrow(df))) +
    ggtitle(title_txt) +
    theme_classic(base_size = 11)
  print(p)
  ggsave(paste0("results/figures/Enrich_", name, ".png"),
         plot = p, width = 8, height = 6, dpi = 300, bg = "white")
}

# 3. GENE ONTOLOGY (BP, CC, MF) — Local via org.Hs.eg.db
ego_bp <- enrichGO(gene = genes_sym, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                   ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
ego_cc <- enrichGO(gene = genes_sym, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                   ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
ego_mf <- enrichGO(gene = genes_sym, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                   ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)

save_enrich(ego_bp, "GO_BP", "GO Biological Process (Shared 73 Genes)")
save_enrich(ego_cc, "GO_CC", "GO Cellular Component (Shared 73 Genes)")
save_enrich(ego_mf, "GO_MF", "GO Molecular Function (Shared 73 Genes)")

# 4. KEGG & WIKIPATHWAYS (Needs internet connection)
ekegg <- enrichKEGG(gene = genes_entrez, organism = "hsa",
                    pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
save_enrich(ekegg, "KEGG", "KEGG Pathways (Shared 73 Genes)")

ewp <- enrichWP(gene = genes_entrez, organism = "Homo sapiens",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
save_enrich(ewp, "WikiPathways", "WikiPathways (Shared 73 Genes)")

# 5. MSigDB HALLMARK GENE SETS (Handles newer msigdbr 'collection' vs older 'category')
if (packageVersion("msigdbr") >= "10.0.0") {
  h_df <- msigdbr(species = "Homo sapiens", collection = "H")
} else {
  h_df <- msigdbr(species = "Homo sapiens", category = "H")
}
h_t2g <- h_df[, c("gs_name", "gene_symbol")]

ehall <- enricher(gene = genes_sym, TERM2GENE = h_t2g,
                  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
save_enrich(ehall, "MSigDB_Hallmarks", "MSigDB Hallmark Gene Sets (Shared 73 Genes)")