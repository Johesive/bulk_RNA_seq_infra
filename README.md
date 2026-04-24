# Bulk RNA-seq Analysis Infrastructure

A modular, config-driven R pipeline for reproducible bulk RNA-seq differential
expression analysis. Supports multiple DE methods, automatic sample-to-metadata
alignment, multi-strategy gene ID mapping, and comprehensive QC reporting.

---

## Features

- **Config-driven**: All parameters (dataset, grouping, DE method, thresholds)
  defined in a single YAML file -- no code changes needed between datasets
- **Multi-method DE**: Supports edgeR QLF, edgeR LRT, and DESeq2 through a
  unified interface
- **Smart sample alignment**: Automatically matches count matrix columns to
  GEO pData rows via exact match, substring match, or SRA relation lookup
- **Flexible gene ID mapping**: ENSEMBL to SYMBOL/ENTREZID conversion with
  version stripping, deduplication (keep highest expression), and multi-species
  support via configurable org.db
- **QC module**: Library size distribution, PCA with outlier detection
  (configurable SD threshold), and sample-to-sample correlation heatmap
- **Structured logging**: Every step logged with timestamps to logs/
- **Dual export**: Results saved in both .csv and .rda formats

---

## Project Structure

    bulk_RNA_seq_infra/
    ├── R/
    │   ├── 0_init.R        # Config loading, dependency check, directory setup
    │   ├── 1_fetch.R       # GEO data download + sample alignment
    │   ├── 2_assign.R      # Group label extraction (auto + manual fallback)
    │   ├── 3_gene_id.R     # Gene ID standardization & mapping
    │   ├── 4_qc.R          # QC plots: library size, PCA, correlation
    │   ├── 5_de.R          # DE analysis (edgeR QLF/LRT, DESeq2)
    │   ├── 6_export.R      # Result export (csv + rda)
    │   └── main.R          # Pipeline orchestrator
    ├── config.yaml             # Active config (user-specific, gitignored)
    ├── config_example.yaml     # Example config (committed)
    ├── data/                   # Downloaded raw data (auto-populated)
    ├── figures/                # QC & analysis plots
    │   ├── qc_library_sizes.pdf
    │   ├── qc_pca.pdf
    │   └── qc_sample_correlation.pdf
    ├── results/                # DE results & expression matrices
    │   ├── {GEO_ID}_de_all.csv
    │   ├── {GEO_ID}_de_up.csv
    │   ├── {GEO_ID}_de_down.csv
    │   ├── {GEO_ID}_de_up_top1000.csv
    │   ├── {GEO_ID}_expr_matrix.csv
    │   └── {GEO_ID}_gene_id_map.csv
    └── logs/                   # Timestamped pipeline logs

---

## Quick Start

### 1. Install dependencies

    install.packages(c("yaml", "dplyr", "ggplot2", "ggrepel"))

    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(c(
      "edgeR", "DESeq2", "GEOquery", "AnnotationDbi",
      "org.Hs.eg.db", "limma"
    ))

### 2. Configure

    cp config_example.yaml config.yaml
    # Edit config.yaml for your dataset

Key fields in config.yaml:

| Field | Description | Example |
|-------|-------------|---------|
| geo_id | GEO accession | GSE64810 |
| count_file | Count matrix filename | GSE64810_mlhd_DESeq2_norm_counts_adjust.txt |
| group_field | pData column for grouping (supports regex) | characteristics_ch1.1 |
| label_map | Raw label to clean group name mapping | "diagnosis: Huntington's Disease": "HD" |
| de.method | DE method | edgeR_QLF / edgeR_LRT / DESeq2 |
| de.contrast | Comparison formula | HD - Control |

### 3. Run

    source("R/main.R")

All outputs are written to figures/, results/, and logs/ automatically.

---

## Pipeline

    config.yaml
        |
        v
    0_init.R ---- Load config, check packages, create directories
        |
        v
    1_fetch.R --- Download from GEO, align samples to metadata
        |          (3 strategies: exact, substring, SRA)
        v
    2_assign.R -- Extract group labels from pData
        |          (auto-parse with regex + label_map, manual fallback)
        v
    3_gene_id.R - Standardize gene IDs
        |          (strip ENSEMBL version, deduplicate, map via AnnotationDbi)
        v
    4_qc.R ----- Quality control
        |          (library size, PCA + outlier flagging, correlation heatmap)
        v
    5_de.R ----- Differential expression
        |          (edgeR QLF/LRT or DESeq2, TMM normalization, filterByExpr)
        v
    6_export.R -- Export results
                   (all/up/down DEGs, top-1000, expression matrix, gene ID map)

---

## Tested Datasets

| GEO ID | Disease | Contrast | Species |
|--------|---------|----------|---------|
| GSE64810 | Huntington's Disease | HD vs Control | Human |
| GSE159699 | Alzheimer's Disease | AD vs Control | Human |

---

## Configuration Reference

Full config_example.yaml:

    # ---- Dataset ----
    geo_id: "GSE64810"
    count_file: "GSE64810_mlhd_DESeq2_norm_counts_adjust.txt"
    series_matrix: "GSE64810_series_matrix.txt"

    # ---- Grouping ----
    group_field: "characteristics_ch1.1"
    label_map:
      "diagnosis: Neurologically normal": "Control"
      "diagnosis: Huntington's Disease": "HD"
    group_manual: NULL

    # ---- Gene ID ----
    input_id_type: "ENSEMBL"
    target_id_types: "SYMBOL"
    org_db: "org.Hs.eg.db"
    strip_ensembl_version: true

    # ---- QC ----
    qc:
      enabled: true
      min_lib_size: NULL
      max_lib_size: NULL
      outlier_sd_threshold: 3
      correlation_method: "spearman"

    # ---- DE Analysis ----
    de:
      method: "edgeR_QLF"
      contrast: "HD - Control"
      filter_method: "filterByExpr"
      norm_method: "TMM"
      pvalue_cutoff: 0.05
      fdr_cutoff: 0.05
      logfc_cutoff: 0
      top_n: 1000
      prior_count: 1

    # ---- Output ----
    output:
      formats: ["rda", "csv"]
      prefix: NULL

    # ---- Reproducibility ----
    seed: 42

---

## Tech Stack

**Language:** R

**Core:** edgeR, DESeq2, limma, GEOquery, AnnotationDbi

**Visualization:** ggplot2, ggrepel

**Config:** yaml
