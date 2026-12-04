# ==============================================================================
# 00_setup_folders_packages.R — Run ONCE to create folders & install packages
# ==============================================================================

# 1. Create clean project folders
dir.create("scripts", showWarnings = FALSE)
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("results/figures", showWarnings = FALSE)

# 2. Install CRAN packages (if not already installed)
cran_pkgs <- c("ggplot2", "dplyr", "data.table", "BiocManager")
install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

# 3. Install Bioconductor packages (if not already installed)
bioc_pkgs <- c("GEOquery", "limma", "DESeq2", "org.Hs.eg.db", "AnnotationDbi")
missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}
