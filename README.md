# MOFA2 Multi-Omics Integration: Transcriptomics + Microbiome

A multi-omics integration analysis using **MOFA2** (Multi-Omics Factor Analysis v2) to identify shared latent factors between RNA-seq gene expression data and microbiome abundance profiles.

---

## Biological Question

Do gene expression patterns and microbiome composition share common axes of variation across samples? If so, which genes and microbial taxa are co-regulated by the same latent factors?

This question is directly relevant to cancer and infection research, where host transcriptome–microbiome crosstalk is increasingly recognised as a key disease mechanism.

---

## What is MOFA2?

MOFA2 is an unsupervised multi-omics framework that learns a low-dimensional latent factor representation jointly across multiple data types. Each latent factor captures a source of variation that may be shared between views (e.g. both RNA and microbiome) or specific to one.

```
Transcriptomics (genes × samples)  ──┐
                                      ├──► MOFA2 ──► Latent Factors (K=10)
Microbiome (taxa × samples)        ──┘
```

---

## Project Structure

```
mofa-multiomics/
│
├── MOFA2_analysis.R          # Main analysis script
│
├── data/                     # Input data (not tracked by git)
│   ├── mRNA_data_dummy.csv
│   ├── microbiome_data_dummy.csv
│   └── meta_data_dummy.csv
│
├── output/                   # Generated outputs (not tracked by git)
│   ├── model.hdf5
│   ├── mofa_object.rds
│   └── plots/
│       ├── 01_factor_scatter.png
│       ├── 02_variance_explained.png
│       ├── 03_heatmap_RNA.png
│       └── 04_heatmap_microbiome.png
│
└── README.md
```

---

## Analysis Workflow

| Step | Description |
|------|-------------|
| 1 | Load RNA-seq and microbiome matrices |
| 2 | Align samples across both views and metadata |
| 3 | Create and configure the MOFA2 object |
| 4 | Train the model (10 latent factors) |
| 5 | Visualise factor structure and variance explained |
| 6 | Identify top driving features per factor per view |

---

## Key Output Plots

**Factor scatter** — samples projected onto Factor 1 vs Factor 2, coloured by metadata (e.g. infection status). Reveals whether the main axes of variation correspond to biological groups.

**Variance explained** — heatmap showing how much variance each factor captures in each view. Factors that explain variance in both views represent shared biology.

**Feature heatmaps** — top genes and microbial taxa driving each factor, clustered by expression pattern. These are the candidates for downstream functional analysis.

---

## Requirements

```r
# Bioconductor
BiocManager::install("MOFA2")

# CRAN
install.packages(c("ggplot2", "tidyverse", "pheatmap", "data.table"))
```

R version ≥ 4.1.0 recommended.

For GPU-accelerated training, install `mofapy2` via conda and set `use_basilisk = TRUE` in `run_mofa()`.

---

## How to Run

```r
# 1. Clone the repo
# 2. Place your CSV files in data/
# 3. Open MOFA2_analysis.R in RStudio
# 4. Update the data_dir path if needed
# 5. Source the script
source("MOFA2_analysis.R")
```

---

## Next Steps

- [ ] Downstream enrichment analysis on top factor genes (GO, KEGG)
- [ ] Correlate factor scores with clinical metadata
- [ ] Integrate a third omics layer (proteomics or metabolomics)
- [ ] Apply to real patient cohort data (GEO / TCGA)

---

## Author

**Islam Atef Hamed**
Bioinformatics Diploma Student | Cancer Research & Multi-omics Integration
[GitHub](https://github.com/Islam-Atef-Hamed)

---

## References

- Argelaguet R et al. (2020). MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biology*. [DOI](https://doi.org/10.1186/s13059-020-02015-1)
- MOFA2 documentation: https://biofam.github.io/MOFA2/
