# ==============================================================================
# 06_integration_74_genes.R — Stage 3: Direction-Matched Multi-Cohort Integration
# ==============================================================================

if (!requireNamespace("ggvenn", quietly = TRUE)) install.packages("ggvenn")
library(ggvenn)
library(ggplot2)

# Helper: Read Up & Down gene symbols from each dataset's _sig_DEGs.csv
get_up_down <- function(id) {
  df <- read.csv(paste0("results/", id, "_sig_DEGs.csv"))
  list(
    up   = unique(as.character(df$Gene[df$Direction == "Up"])),
    down = unique(as.character(df$Gene[df$Direction == "Down"]))
  )
}

# --- 1. ARM A: P. gingivalis (5 Datasets -> UNION by direction) ---------------
armA_ids  <- c("GSE9723", "GSE12121", "GSE87539", "GSE192887", "GSE297378")
armA_list <- lapply(armA_ids, get_up_down)
names(armA_list) <- armA_ids


pg_up   <- unique(unlist(lapply(armA_list, `[[`, "up")))
pg_down <- unique(unlist(lapply(armA_list, `[[`, "down")))

cat("\n=== ARM A (P. gingivalis Union across 5 studies) ===\n")
cat("Collective Pg-Upregulated:  ", length(pg_up), "\n")
cat("Collective Pg-Downregulated:", length(pg_down), "\n")

# Save ArmA_Pg_DEGs_Master.csv with recurrence counts across the 5 studies
all_pg_genes <- sort(unique(c(pg_up, pg_down)))
armA_master <- data.frame(
  Gene       = all_pg_genes,
  Up_Count   = rowSums(sapply(armA_list, function(x) all_pg_genes %in% x$up)),
  Down_Count = rowSums(sapply(armA_list, function(x) all_pg_genes %in% x$down))
)
write.csv(armA_master, "results/ArmA_Pg_DEGs_Master.csv", row.names = FALSE)

# --- 2. ARM B: Breast Cancer (3 GPL570 Datasets -> 3-WAY INTERSECTION) --------
armB_ids  <- c("GSE42568", "GSE45827", "GSE10810")
armB_list <- lapply(armB_ids, get_up_down)
names(armB_list) <- armB_ids

bc_up   <- Reduce(intersect, lapply(armB_list, `[[`, "up"))
bc_down <- Reduce(intersect, lapply(armB_list, `[[`, "down"))

cat("\n=== ARM B (Breast Cancer 3-Cohort Intersection) ===\n")
cat("Common BC-Upregulated:  ", length(bc_up), "\n")
cat("Common BC-Downregulated:", length(bc_down), "\n")

# --- 3. DIRECTION-MATCHED SHARED SIGNATURE (Pg_Up ∩ BC_Up & Pg_Down ∩ BC_Down)-
shared_up   <- sort(intersect(pg_up, bc_up))
shared_down <- sort(intersect(pg_down, bc_down))

cat("\n=== FINAL SHARED P. GINGIVALIS - BREAST CANCER SIGNATURE ===\n")
cat("Concordant UP   (Pg_Up ∩ BC_Up):    ", length(shared_up), "\n")
cat("Concordant DOWN (Pg_Down ∩ BC_Down):", length(shared_down), "\n")
cat("TOTAL SHARED SIGNATURE GENES:       ", length(shared_up) + length(shared_down), "\n\n")

shared_master <- rbind(
  data.frame(Gene = shared_up,   Direction = "Concordant_Up"),
  data.frame(Gene = shared_down, Direction = "Concordant_Down")
)
# Add study recurrence info from Arm A
shared_master <- merge(shared_master, armA_master, by = "Gene", all.x = TRUE)
shared_master <- shared_master[order(shared_master$Direction, shared_master$Gene), ]
write.csv(shared_master, "results/Shared_Pg_BC_Master.csv", row.names = FALSE)

print(shared_master)

# --- 4. GENERATE 300-DPI VENN DIAGRAMS (Figure 2) -----------------------------
venn_up <- ggvenn(
  list(`Pg Upregulated` = pg_up, `BC Upregulated` = bc_up),
  fill_color = c("#e74c3c", "#f39c12"),
  stroke_size = 0.6, set_name_size = 4.5, text_size = 4.5
) + ggtitle("Direction-Matched Upregulated Overlap (Pg_Up ∩ BC_Up)")

venn_down <- ggvenn(
  list(`Pg Downregulated` = pg_down, `BC Downregulated` = bc_down),
  fill_color = c("#2b5c8f", "#2ecc71"),
  stroke_size = 0.6, set_name_size = 4.5, text_size = 4.5
) + ggtitle("Direction-Matched Downregulated Overlap (Pg_Down ∩ BC_Down)")

print(venn_up)
ggsave("results/figures/Venn_Pg_BC_Up.png",   plot = venn_up,   width = 6.5, height = 5.5, dpi = 300, bg = "white")
ggsave("results/figures/Venn_Pg_BC_Down.png", plot = venn_down, width = 6.5, height = 5.5, dpi = 300, bg = "white")