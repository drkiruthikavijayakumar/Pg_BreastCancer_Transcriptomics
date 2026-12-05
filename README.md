# Pg_BreastCancer_Transcriptomics

Integrative transcriptomic analysis identifying *Porphyromonas gingivalis*-induced prognostic gene signatures in human breast cancer using NCBI GEO microarray and bulk RNA-Seq cohorts.

## How to Run (Reproducibility Guide)
1. Clone or download this repository and open **`Pg_BreastCancer_Transcriptomics.Rproj`** in RStudio.
2. Run scripts **in this exact order**:
   - `scripts/00_setup_folders_packages.R` *(creates `data_raw/` and `results/` folders + installs packages; also install `readxl` and `ggvenn` if prompted)*
   - `scripts/01_download_and_inspect_GEO.R` *(downloads all 8 GEO cohorts into `data_raw/`)*
   - `scripts/04_all_microarrays_limma.R` *(runs `limma` + 300-DPI volcano plots for 6 microarray cohorts)*
   - `scripts/05_all_rnaseq_deseq2.R` *(runs `DESeq2` + 300-DPI volcano plots for 2 RNA-Seq cohorts)*
   - `scripts/06_integration_74_genes.R` *(performs direction-matched Arm A union ∩ Arm B intersection + Venn diagrams)*
