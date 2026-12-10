# ==============================================================================
# 13_figure6_prognosis_immune.R — Figure 6 (KM Plotter RFS + TIMER2.0 Heatmap)
# ==============================================================================

for (pkg in c("ggplot2", "magick", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(magick)
library(patchwork)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# --- PANEL A: 4 BONFERRONI-SIGNIFICANT KAPLAN-MEIER RFS CURVES ----------------
# Automatically crops out the built-in top title on the KM PNG, leaving only
# the ggplot title generated below. (Set top_crop_pct = 0.08 etc. to override.)
km_panel <- function(path, title_txt, top_crop_pct = NULL) {
  stopifnot(file.exists(path))
  im <- image_read(path)
  im <- image_trim(image_flatten(image_background(im, "white")))
  info <- image_info(im)
  w <- info$width
  h <- info$height
  
  if (is.null(top_crop_pct)) {
    # Scan top 20% for the horizontal white gap separating the built-in title
    # from the KM plot frame / y-axis
    search_h  <- max(10L, round(h * 0.20))
    top_slice <- image_crop(im, geometry_area(width = w, height = search_h, x_off = 0, y_off = 0))
    gray_rast <- as.matrix(as.raster(image_convert(top_slice, colorspace = "gray")))
    pix_vals  <- matrix(strtoi(substr(gray_rast, 2, 3), 16L), nrow = nrow(gray_rast))
    row_white <- apply(pix_vals, 1, function(row) min(row, na.rm = TRUE) >= 245L)
    
    runs   <- rle(row_white)
    ends   <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L
    
    gap_idx <- which(runs$values & starts > 1L & runs$lengths >= 4L)
    if (length(gap_idx) > 0L) {
      best  <- gap_idx[which.max(runs$lengths[gap_idx])]
      cut_y <- ends[best]
    } else {
      # Fallback if no clean horizontal gap is found
      cut_y <- round(h * 0.08)
    }
  } else {
    cut_y <- round(h * top_crop_pct)
  }
  
  if (cut_y > 0L && cut_y < h) {
    im <- image_crop(im, geometry_area(width = w, height = h - cut_y, x_off = 0, y_off = cut_y))
    im <- image_trim(im)
  }
  
  ggplot() +
    annotation_raster(as.raster(im), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_fixed(
      ratio  = image_info(im)$height / image_info(im)$width,
      xlim   = c(0, 1),
      ylim   = c(0, 1),
      expand = FALSE
    ) +
    theme_void() +
    ggtitle(title_txt) +
    theme(
      plot.title.position = "panel",
      plot.title = element_text(
        face   = "bold",
        size   = 11,
        hjust  = 0.5,
        # l = 28 offsets the left y-axis label/ticks so title centers over the KM box
        margin = margin(b = 4, l = 28)
      ),
      plot.margin = margin(4, 6, 4, 6)
    )
}

km_plots <- list(
  km_panel("results/km_images/GRHL2_RFS.png", "GRHL2 (219388_at) — RFS"),
  km_panel("results/km_images/EGR1_RFS.png",  "EGR1 (201694_s_at) — RFS"),
  km_panel("results/km_images/CEBPA_RFS.png", "CEBPA (204039_at) — RFS"),
  km_panel("results/km_images/FOXA1_RFS.png", "FOXA1 (204667_at) — RFS")
)
panel_6A <- wrap_plots(km_plots, ncol = 4)

# --- PANEL B: LIVE VECTOR-SHARP TIMER2.0 HEATMAP ------------------------------
heatmap_script <- if (file.exists("scripts/08_timer2_heatmap.R")) {
  "scripts/08_timer2_heatmap.R"
} else if (file.exists("08_timer2_heatmap.R")) {
  "08_timer2_heatmap.R"
} else {
  stop("Could not find scripts/08_timer2_heatmap.R or 08_timer2_heatmap.R")
}

source(heatmap_script) # Rebuilds clean ggplot2 object `p_heat`!
panel_6B <- p_heat +
  labs(title = "Purity-Adjusted TME Correlations in TCGA-BRCA (n = 1,086)") +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

# --- COMBINE A / B ------------------------------------------------------------
fig6 <- (wrap_elements(panel = panel_6A) / panel_6B) +
  plot_layout(heights = c(1.15, 1.0)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag    = element_text(size = 15, face = "bold"),
      plot.margin = margin(8, 10, 8, 10)
    )
  )

ggsave("results/figures/Figure6_Combined.png",
       plot = fig6, width = 15, height = 10.5, dpi = 300, bg = "white")
ggsave("results/figures/Figure6_Combined.pdf",
       plot = fig6, width = 15, height = 10.5, bg = "white")

cat("\nSaved Figure6_Combined.png (300 DPI) and Figure6_Combined.pdf in results/figures/\n")

# Display inside RStudio Plots pane
print(fig6)