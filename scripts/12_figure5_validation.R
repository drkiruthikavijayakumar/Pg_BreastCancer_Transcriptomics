# ==============================================================================
# 12_figure5_validation.R — Assemble Figure 5 (GEPIA2, UALCAN, HPA IHC)
# ==============================================================================

for (pkg in c("ggplot2", "magick", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(magick)
library(patchwork)

# Helper: find .png, .jpg, or .jpeg automatically & wrap cleanly
find_img <- function(base_path) {
  candidates <- paste0(base_path, c(".png", ".jpg", ".jpeg"))
  hit <- candidates[file.exists(candidates)][1]
  if (is.na(hit)) stop("Missing image file (png/jpg): ", base_path)
  hit
}

img_panel <- function(base_path, title_txt) {
  im <- image_trim(image_read(find_img(base_path)))
  ggplot() +
    annotation_raster(as.raster(im), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_fixed(ratio = image_info(im)$height / image_info(im)$width) +
    theme_void() +
    ggtitle(title_txt) +
    theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
          plot.margin = margin(3, 5, 3, 5))
}

# --- PANEL A: GEPIA2 (6 Validated Hub Genes) ----------------------------------
gepia_genes <- c("EGR1", "CEBPA", "FOXA1", "GRHL2", "IRF6", "KRT18")
gepia_plots <- lapply(gepia_genes, function(g) {
  img_panel(paste0("results/validation_images/GEPIA2/", g), paste0(g, " (TCGA+GTEx)"))
})
panel_5A <- wrap_plots(gepia_plots, ncol = 6)

# --- PANEL B: UALCAN (5 UALCAN-Confirmed Hubs: Stage & Subtype) ---------------
ualcan_genes <- c("EGR1", "CEBPA", "FOXA1", "GRHL2", "KRT18")
ualcan_plots <- unlist(lapply(ualcan_genes, function(g) {
  list(
    img_panel(paste0("results/validation_images/UALCAN/", g, "_stage"),   paste0(g, " (Stage)")),
    img_panel(paste0("results/validation_images/UALCAN/", g, "_subtype"), paste0(g, " (Subtype)"))
  )
}), recursive = FALSE)
panel_5B <- wrap_plots(ualcan_plots, ncol = 5)

# --- PANEL C: HPA IHC (Normal Breast vs Breast Carcinoma) ---------------------
hpa_genes <- c("FOXA1", "GRHL2", "KRT18", "EGR1", "CEBPA")
hpa_plots <- unlist(lapply(hpa_genes, function(g) {
  list(
    img_panel(paste0("results/validation_images/HPA/", g, "_normal"), paste0(g, " (Normal)")),
    img_panel(paste0("results/validation_images/HPA/", g, "_tumor"),  paste0(g, " (Tumor)"))
  )
}), recursive = FALSE)
panel_5C <- wrap_plots(hpa_plots, ncol = 5)

# --- COMBINE A / B / C --------------------------------------------------------
fig5 <- (wrap_elements(full = panel_5A) /
           wrap_elements(full = panel_5B) /
           wrap_elements(full = panel_5C)) +
  plot_layout(heights = c(1.0, 1.8, 1.8)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 15, face = "bold")))

ggsave("results/figures/Figure5_Combined.png", plot = fig5, width = 16, height = 17, dpi = 300, bg = "white")
ggsave("results/figures/Figure5_Combined.pdf", plot = fig5, width = 16, height = 17, bg = "white")