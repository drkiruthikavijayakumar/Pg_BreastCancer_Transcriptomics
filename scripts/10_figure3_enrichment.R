# ==============================================================================
# 10_figure3_enrichment.R — Assemble Figure 3 From 4 ShinyGO Lollipop Plots
# ==============================================================================

for (pkg in c("ggplot2", "magick", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(magick)
library(patchwork)

img_panel <- function(path, title_txt) {
  stopifnot(file.exists(path))
  im <- image_trim(image_read(path))
  ggplot() +
    annotation_raster(as.raster(im), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_fixed(ratio = image_info(im)$height / image_info(im)$width) +
    theme_void() +
    ggtitle(title_txt) +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          plot.margin = margin(6, 10, 6, 10))
}

p3A <- img_panel("results/figures/ShinyGO_Hallmarks.png", "MSigDB Hallmark Gene Sets")
p3B <- img_panel("results/figures/ShinyGO_GO_BP.png",     "GO Biological Process")
p3C <- img_panel("results/figures/ShinyGO_GO_CC.png",     "GO Cellular Component")
p3D <- img_panel("results/figures/ShinyGO_GO_MF.png",     "GO Molecular Function")

fig3 <- ((p3A | p3B) / (p3C | p3D)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 14, face = "bold")))

print(fig3)
ggsave("results/figures/Figure3_Combined.png", plot = fig3, width = 14, height = 10.5, dpi = 300, bg = "white")
ggsave("results/figures/Figure3_Combined.pdf", plot = fig3, width = 14, height = 10.5, bg = "white")