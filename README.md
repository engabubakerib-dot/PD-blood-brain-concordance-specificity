# Blood–Brain Transcriptomic Concordance and Diagnostic Specificity in Parkinson's Disease

## Overview
This repository contains the complete, reproducible R bioinformatics and machine learning pipeline for evaluating **blood–brain transcriptional concordance**, **translational plasma biomarker prioritization**, and **disease specificity** in Parkinson's disease (PD).

Across **13 public Gene Expression Omnibus (GEO) cohorts** (n = 2,135 samples spanning substantia nigra, whole blood, Alzheimer's disease, and ischemic stroke), we demonstrate a critical methodological contrast:

1. **Substantial Blood–Brain Directional Concordance:** Among transcripts nominally altered (p < 0.05) in both blood and substantia nigra meta-analyses, **78.1%** (75/96; binomial p = 3.1 × 10⁻⁸) change in the same direction, following Braak neuropathological staging across independent brain cohorts (p = 6.9 × 10⁻⁵).
2. **Plasma-Measurable Translational Candidates:** Integrating UniProt, STRING protein–protein interaction networks (p = 0.0003), and the Human Protein Atlas (HPA) identifies **32 blood–brain concordant proteins** detectable in human plasma, led by **`PTGDS`**, **`HSPA6`**, **`PILRA`**, and **`FH`**, which remain significant after adjusting for peripheral leukocyte composition.
3. **Lack of Diagnostic Specificity in Blood ML Classifiers:** Despite achieving strong cross-validated discrimination on discovery cohorts, a regularized blood gene panel generalizes near chance on an independent unseen blood test cohort (**TEST AUC = 0.535**; empirical permutation p = 0.612 vs. 200 random gene sets) and cross-reacts with **Alzheimer's disease** and **ischemic stroke**, driven largely by shared pan-neurodegenerative shifts in peripheral leukocyte proportions (elevated neutrophil-to-lymphocyte ratio, NLR).

---

## Repository Structure
```text
PD-blood-brain-concordance-specificity/
├── R/
│   └── 00_utils.R                  # Shared helper functions, meta-analysis, & QC utilities
├── 01_fetch_and_qc.R               # Automated GEO retrieval, sex-check QC, & normalization
├── 02_meta_and_concordance.R       # Random-effects meta-analysis, RRHO2, & Braak validation
├── 03_protein_and_hpa.R            # UniProt mapping, STRING PPI hubs, & HPA plasma filtering
├── 04_blood_ml_and_specificity.R   # Elastic-net classifier, external test AUC, & cross-disease specificity
├── 05_cell_deconvolution.R         # Leukocyte marker-gene deconvolution, NLR, & cell-adjusted DE
├── 06_publication_figures.R        # Generates 300-DPI publication figures (Figures 1–5) & Tables
├── run_all.R                       # Master script to reproduce the entire pipeline end-to-end
├── results/
│   └── figures/
│       ├── Table1_cohorts.csv      # Summary of all 13 GEO cohorts, platforms, & sample sizes
│       └── Table2_key_results.csv  # Consolidated statistical metrics across all analytical stages
├── CITATION.cff                    # Machine-readable citation metadata
├── .zenodo.json                    # Zenodo DOI archiving metadata
├── sessionInfo.txt                 # Exact R version and package versions used
└── LICENSE                         # MIT License
```

---

## Cohorts Analyzed

| Tissue / Condition | GEO Accessions | Total Samples (n) | Role in Pipeline |
| :--- | :--- | :--- | :--- |
| **PD Substantia Nigra** | `GSE7621`, `GSE20141`, `GSE20292`, `GSE49036` | 115 | Brain meta-analysis & Braak staging |
| **PD Whole Blood (Discovery)** | `GSE6613`, `GSE72267`, `GSE99039` | 735 | Blood meta-analysis & ML training |
| **PD Whole Blood (Validation)** | `GSE57475` | 142 | Independent unseen blood test set |
| **PD Drug-Naïve Blood** | `GSE18838` | 28 | Medication-confounding sensitivity check |
| **Alzheimer's Disease (Blood)** | `GSE63060`, `GSE63061` | 674 | Cross-neurodegenerative specificity |
| **Ischemic Stroke (Blood)** | `GSE16561`, `GSE58294` | 154 | Acute neurovascular specificity |

---

## Reproducibility & Usage
### Prerequisites
* **R (>= 4.3.0)** with standard CRAN and Bioconductor packages (`GEOquery`, `limma`, `metafor`, `glmnet`, `pROC`, `ggplot2`, `ggrepel`, `igraph`, `httr`, `jsonlite`, `data.table`).
* At least **8 GB RAM** (each script executes independently and clears memory between stages).

### Running the Pipeline
Clone the repository and run the master script in R:

```bash
git clone https://github.com
cd PD-blood-brain-concordance-specificity
Rscript run_all.R
```

Alternatively, execute the modular scripts sequentially (`01` through `06`):

```r
source("01_fetch_and_qc.R")
source("02_meta_and_concordance.R")
source("03_protein_and_hpa.R")
source("04_blood_ml_and_specificity.R")
source("05_cell_deconvolution.R")
source("06_publication_figures.R")
```

All raw GEO series matrices are downloaded automatically into `data/raw/` (excluded from version control via `.gitignore`), and all processed tables and 300-DPI figures are saved under `results/`.

---

## Citation
If you use this code or data pipeline in your research, please cite:

> **Izz, A.** (2026). *Blood–Brain Transcriptomic Concordance and Diagnostic Specificity in Parkinson's Disease* (Version 1.0.0) [Software]. GitHub / Zenodo. https://github.com

*(Please update with the Zenodo DOI upon release).*

---

## License
This project is licensed under the **MIT License** — see the `LICENSE` file for details.
