# ==============================================================================
# 09_figure2_panel.R — Publication-Ready Multi-Panel Figure 2 (300 DPI + PDF)
# Panel A: 8 Standardized Volcano Plots (Arm A + Arm B)
# Panels B–C: Direction-Matched Venn Diagrams (Pg_Up ∩ BC_Up & Pg_Down ∩ BC_Down)
# ==============================================================================

for (pkg in c("ggplot2", "ggvenn", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(ggvenn)
library(patchwork)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# --- 1. DEFINE ALL 8 COHORTS IN EXACT ORDER -----------------------------------
# Two-line titles prevent horizontal text collision across the 4 columns
cohort_titles <- c(
  GSE9723   = "GSE9723\n(Arm A: HIGK)",
  GSE12121  = "GSE12121\n(Arm A: HIGK)",
  GSE87539  = "GSE87539\n(Arm A: HIOEC 15w)",
  GSE192887 = "GSE192887\n(Arm A: HOEC)",
  GSE297378 = "GSE297378\n(Arm A: HOK-16B)",
  GSE42568  = "GSE42568\n(Arm B: Breast)",
  GSE45827  = "GSE45827\n(Arm B: Breast)",
  GSE10810  = "GSE10810\n(Arm B: Breast)"
)

# Safety check: verify all required CSVs exist
req_all <- paste0("results/", names(cohort_titles), "_all_genes.csv")
req_sig <- paste0("results/", names(cohort_titles), "_sig_DEGs.csv")
stopifnot(all(file.exists(req_all)), all(file.exists(req_sig)))

# --- 2. BUILD 8 CLEAN VOLCANO PLOTS (PANEL A) ---------------------------------
make_volcano <- function(id, title_txt, show_x = TRUE, show_y = TRUE) {
  df <- read.csv(paste0("results/", id, "_all_genes.csv"))
  fc_col  <- if ("logFC" %in% colnames(df)) "logFC" else "log2FoldChange"
  fdr_col <- if ("adj.P.Val" %in% colnames(df)) "adj.P.Val" else "padj"
  
  plot_df <- data.frame(
    logFC = df[[fc_col]],
    FDR   = pmax(df[[fdr_col]], 1e-300),
    Direction = factor(df$Direction, levels = c("Down", "Not Sig", "Up"))
  )
  
  ggplot(plot_df, aes(x = logFC, y = -log10(FDR), color = Direction)) +
    geom_point(alpha = 0.55, size = 0.75) +
    scale_color_manual(
      values = c("Down" = "#2b5c8f", "Not Sig" = "grey75", "Up" = "#c0392b"),
      drop = FALSE
    ) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    theme_classic(base_size = 10) +
    theme(
      plot.title  = element_text(size = 9.5, face = "bold", hjust = 0.5,
                                 lineheight = 1.05, margin = margin(b = 4)),
      axis.title  = element_text(size = 9),
      axis.text   = element_text(size = 8),
      legend.text = element_text(size = 10),
      plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    ) +
    labs(
      title = title_txt,
      x     = if (show_x) expression(log[2] * " Fold Change") else NULL,
      y     = if (show_y) expression(-log[10] * "(FDR)") else NULL
    )
}

ids <- names(cohort_titles)
volcano_list <- lapply(seq_along(ids), function(i) {
  make_volcano(
    id        = ids[i],
    title_txt = cohort_titles[i],
    show_x    = i > 4,          # x-axis title on bottom row only
    show_y    = (i %% 4 == 1)   # y-axis title on left column only
  )
})

# Arrange 8 plots in 2 rows x 4 cols with ONE shared bottom legend
panel_A_grid <- wrap_plots(volcano_list, ncol = 4, guides = "collect") &
  theme(
    legend.position   = "bottom",
    legend.title      = element_text(face = "bold"),
    legend.box.margin = margin(t = 2, b = 6)
  ) &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

# --- 3. BUILD DIRECTION-MATCHED VENN DIAGRAMS (PANELS B & C) ------------------
get_up_down <- function(id) {
  df <- read.csv(paste0("results/", id, "_sig_DEGs.csv"))
  list(
    up   = unique(as.character(df$Gene[df$Direction == "Up"])),
    down = unique(as.character(df$Gene[df$Direction == "Down"]))
  )
}

armA_list <- lapply(c("GSE9723", "GSE12121", "GSE87539", "GSE192887", "GSE297378"), get_up_down)
armB_list <- lapply(c("GSE42568", "GSE45827", "GSE10810"), get_up_down)

pg_up   <- unique(unlist(lapply(armA_list, `[[`, "up")))
pg_down <- unique(unlist(lapply(armA_list, `[[`, "down")))
bc_up   <- Reduce(intersect, lapply(armB_list, `[[`, "up"))
bc_down <- Reduce(intersect, lapply(armB_list, `[[`, "down"))

make_venn_panel <- function(venn_data, fill_colors, title_txt) {
  ggvenn(
    venn_data,
    fill_color    = fill_colors,
    stroke_size   = 0.6,
    set_name_size = 3.8,
    text_size     = 3.6
  ) +
    # Expand coordinate bounds and disable clipping so labels never hit title/edges
    suppressMessages(
      coord_fixed(clip = "off", xlim = c(-2.1, 2.1), ylim = c(-1.45, 1.75))
    ) +
    ggtitle(title_txt) +
    theme(
      plot.title  = element_text(hjust = 0.5, size = 11, face = "bold",
                                 margin = margin(t = 4, b = 8)),
      plot.margin = margin(t = 10, r = 16, b = 8, l = 16)
    )
}

panel_B <- make_venn_panel(
  list(`Pg\nUpregulated` = pg_up, `BC\nUpregulated` = bc_up),
  fill_colors = c("#e74c3c", "#f39c12"),
  title_txt   = "Concordant Upregulated (Pg_Up ∩ BC_Up)"
)

panel_C <- make_venn_panel(
  list(`Pg\nDownregulated` = pg_down, `BC\nDownregulated` = bc_down),
  fill_colors = c("#2b5c8f", "#2ecc71"),
  title_txt   = "Concordant Downregulated (Pg_Down ∩ BC_Down)"
)

# --- 4. COMBINE A + (B | C) & SAVE AT 300 DPI + VECTOR PDF --------------------
# Use panel = ... (not full = ...) so tag "A" stays outside the volcano titles/axes
fig2_combined <- (wrap_elements(panel = panel_A_grid) / (panel_B | panel_C)) +
  plot_layout(heights = c(2.1, 1.2)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag    = element_text(size = 15, face = "bold"),
      plot.margin = margin(10, 12, 10, 12)
    )
  )

out_png <- "results/figures/Figure2_Combined.png"
out_pdf <- "results/figures/Figure2_Combined.pdf"

ggsave(out_png, plot = fig2_combined, width = 16, height = 12, dpi = 300, bg = "white")
ggsave(out_pdf, plot = fig2_combined, width = 16, height = 12, bg = "white")

cat("\nSaved Figure2_Combined.png (300 DPI) and Figure2_Combined.pdf in results/figures/\n")

# --- 5. VIEW AT FULL SIZE WITHOUT TEXT OVERWRITING ----------------------------
# Printing a 16x12 figure into RStudio's small Plots pane causes text overlap.
# Open a full-size external window if available; otherwise view the saved file.
if (interactive()) {
  opened_ext <- tryCatch({
    dev.new(width = 16, height = 12, noRStudioGD = TRUE)
    TRUE
  }, error = function(e) FALSE)
  
  if (opened_ext) {
    print(fig2_combined)
  } else {
    message("View the saved full-resolution file directly to avoid Plots-pane crowding: ", out_png)
    tryCatch(browseURL(normalizePath(out_png)), error = function(e) NULL)
  }
}
