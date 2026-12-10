# ==============================================================================
# 11_figure4_ppi_hubs.R — Combine STRING PPI (A) & Cytoscape Top 10 MCC (B)
# ==============================================================================

for (pkg in c("ggplot2", "magick", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(magick)
library(patchwork)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Helper: Read image, auto-trim excess white margin, wrap as ggplot panel
img_to_panel <- function(path, title_txt = NULL) {
  stopifnot(file.exists(path))
  im <- image_trim(image_read(path))
  ggplot() +
    annotation_raster(as.raster(im), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_fixed(ratio = image_info(im)$height / image_info(im)$width) +
    theme_void() +
    ggtitle(title_txt) +
    theme(
      plot.title  = element_text(face = "bold", size = 12, hjust = 0.5,
                                 margin = margin(b = 6)),
      plot.margin = margin(8, 12, 8, 12)
    )
}

# Updated paths matching results/STRING and results/Cytoscape
p4A <- img_to_panel(
  "results/STRING/string_evidence_network_hires_71_nodes.png",
  "STRING PPI Network (71 nodes, 53 edges, p = 3.09e-12)" # verify edges/p-val for 71 nodes
)

p4B <- img_to_panel(
  "results/Cytoscape/string_interactions_short_71_nodes.tsv_MCC_top10.png",
  "Top 10 Hub Genes (cytoHubba MCC)"
)

fig4 <- (p4A | p4B) +
  plot_layout(widths = c(1.35, 1.0)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 15, face = "bold"))
  )

ggsave("results/figures/Figure4_Combined.png",
       plot = fig4, width = 14, height = 7, dpi = 300, bg = "white")
ggsave("results/figures/Figure4_Combined.pdf",
       plot = fig4, width = 14, height = 7, bg = "white")

cat("\nSaved Figure4_Combined.png (300 DPI) and Figure4_Combined.pdf in results/figures/\n")

# Open at full 14x7 size when interactive so RStudio's Plots pane doesn't squish text
if (interactive()) {
  opened_ext <- tryCatch({
    dev.new(width = 14, height = 7, noRStudioGD = TRUE)
    TRUE
  }, error = function(e) FALSE)
  
  if (opened_ext) {
    print(fig4)
  } else {
    print(fig4)
  }
}