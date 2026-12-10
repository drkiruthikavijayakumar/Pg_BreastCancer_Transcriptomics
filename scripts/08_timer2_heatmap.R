# ==============================================================================
# 08_timer2_heatmap.R — Stage 7B: Purity-Adjusted Immune Correlation Heatmap
# ==============================================================================

library(ggplot2)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# 1. LOCATE THE 4 DOWNLOADED TIMER2 CSV FILES IN Timer_results/
grhl2_path <- if (file.exists("Timer_results/GRHL2_gene_table.csv")) {
  "Timer_results/GRHL2_gene_table.csv"
} else {
  "Timer_results/GRHL2gene_table.csv"
}

files <- c(
  GRHL2 = grhl2_path,
  FOXA1 = "Timer_results/FOXA1_gene_table.csv",
  EGR1  = "Timer_results/EGR1_gene_table.csv",
  CEBPA = "Timer_results/CEBPA_gene_table.csv"
)

# Safety check: make sure all 4 files exist in Timer_results/
stopifnot(all(file.exists(files)))

# 2. DEFINE EXACT CONSISTENT TME COLUMNS (TIMER for immune, EPIC for CAFs)
target_infiltrates <- c(
  "T cell CD8+_TIMER",
  "Macrophage_TIMER",
  "Neutrophil_TIMER",
  "Cancer associated fibroblast_EPIC"
)

clean_labels <- c(
  "T cell CD8+_TIMER"                 = "CD8+ T cells\n(TIMER)",
  "Macrophage_TIMER"                  = "Macrophages\n(TIMER)",
  "Neutrophil_TIMER"                  = "Neutrophils\n(TIMER)",
  "Cancer associated fibroblast_EPIC" = "CAFs\n(EPIC)"
)

# 3. EXTRACT BRCA (n=1086) ROWS FROM EACH FILE
extract_timer <- function(gene_name, filepath) {
  df <- read.csv(filepath)
  sub <- df[df$cancer == "BRCA (n=1086)" & df$infiltrates %in% target_infiltrates, ]
  sub$Gene <- gene_name
  return(sub)
}

plot_df <- do.call(rbind, mapply(extract_timer, names(files), files, SIMPLIFY = FALSE))
rownames(plot_df) <- NULL

# Add significance stars & clean labels
plot_df$Sig <- ifelse(plot_df$p < 0.001, "***",
                      ifelse(plot_df$p < 0.01,  "**",
                             ifelse(plot_df$p < 0.05,  "*", "ns")))

plot_df$Label <- sprintf("%+.2f\n(%s)", plot_df$rho, plot_df$Sig)
plot_df$CellType <- factor(clean_labels[plot_df$infiltrates],
                           levels = unname(clean_labels[target_infiltrates]))
plot_df$Gene <- factor(plot_df$Gene, levels = c("CEBPA", "EGR1", "FOXA1", "GRHL2"))

# Save clean summary table
write.csv(plot_df[, c("Gene", "CellType", "rho", "p", "adj.p", "Sig")],
          "results/TIMER2_BRCA_Summary.csv", row.names = FALSE)

# 4. PLOT 300-DPI CORRELATION HEATMAP (Figure 6B)
p_heat <- ggplot(plot_df, aes(x = CellType, y = Gene, fill = rho)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = Label), size = 4, fontface = "bold", color = "black") +
  scale_fill_gradient2(
    low = "#4a7ebb", mid = "#f7f7f7", high = "#d9534f",
    midpoint = 0, limits = c(-0.35, 0.35),
    name = expression("Spearman "*rho)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(face = "bold", size = 11),
    axis.text.y = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey30")
  ) +
  labs(
    title = "Purity-Adjusted Immune & Stromal Correlations in BRCA (n = 1,086)",
    subtitle = "* p < 0.05, ** p < 0.01, *** p < 0.001, ns = not significant"
  )

print(p_heat)
ggsave("results/figures/TIMER2_Immune_Heatmap.png",
       plot = p_heat, width = 7.5, height = 5, dpi = 300, bg = "white")