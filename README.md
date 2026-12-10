# Identification of *Porphyromonas gingivalis*-Associated Prognostic Gene Signatures in Breast Cancer

Integrative multi-cohort transcriptomic analysis bridging *Porphyromonas gingivalis*-induced human oral epithelial reprogramming (Arm A: 5 NCBI GEO cohorts) with conserved transcriptional alterations across primary human breast carcinomas (Arm B: 3 GPL570 cohorts).

## Repository Contents
Only reproducible R scripts and project configuration are tracked in this repository (`data_raw/`, `results/`, and `Timer_results/` are excluded via `.gitignore`).

### Pipeline Execution Order
Open **`Pg_BreastCancer_Transcriptomics.Rproj`** in RStudio and run the scripts sequentially:

1. `scripts/00_setup_folders_packages.R` — Creates `data_raw/`, `results/`, and `results/figures/` directories and installs required CRAN/Bioconductor packages.
2. `scripts/00_pipeline_functions.R` — Reusable `limma` (lowest `adj.P.Val` probe selection) and `DESeq2` differential expression functions.
3. `scripts/01_download_and_inspect_GEO.R` — Downloads and inspects metadata for all 8 NCBI GEO datasets (`GSE9723`, `GSE12121`, `GSE87539`, `GSE192887`, `GSE297378`, `GSE42568`, `GSE45827`, `GSE10810`) plus `GPL23178`.
4. `scripts/04_all_microarrays_limma.R` — Differential expression (`limma`, FDR < 0.05, |log2FC| > 0.585) and 300-DPI volcano plots for the 6 microarray cohorts. *(Cross-compatible with Bioconductor 3.22 and 3.24+.)*
5. `scripts/05_all_rnaseq_deseq2.R` — Differential expression (`DESeq2` + `org.Hs.eg.db`) and 300-DPI volcano plots for the 2 bulk RNA-Seq cohorts (`GSE192887`, `GSE297378`).
6. `scripts/06_integration_genes.R` — Direction-matched integration (Arm A union $\cap$ Arm B 3-way intersection) and 300-DPI Venn diagrams.
7. `scripts/07_enrichment_analysis.R` — GO (BP/CC/MF), KEGG, WikiPathways, and MSigDB Hallmark enrichment (`clusterProfiler`, `msigdbr`).
8. `scripts/08_timer2_heatmap.R` — Generates the purity-adjusted TIMER2.0 BRCA immune/CAF correlation summary table and 300-DPI heatmap from exported TIMER2.0 CSV files placed in `Timer_results/`.

*(Note: `02_GSE42568_limma.R` and `03_GSE192887_deseq2.R` are single-cohort template scripts for teaching/reference.)*

## Reproducibility Note
Analyses were originally developed under **R v4.5.1 / Bioconductor v3.22** (`limma v3.66.0`, `DESeq2 v1.50.2`, `org.Hs.eg.db v3.22.0`), yielding 73 direction-matched genes (72 protein-coding nodes mapped in STRING/ShinyGO). Independent execution under newer Bioconductor releases (e.g., **v3.24**, `limma v4.0.0`, `DESeq2 v1.54.0`) may differ by $\pm 1$ borderline gene due to updated `org.Hs.eg.db` annotations and `eBayes` numerical precision.