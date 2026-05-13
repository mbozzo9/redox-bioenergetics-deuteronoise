# DeuteroNoise — Redox and Bioenergetics Analysis

This repository contains the data and analysis code for the biochemical analysis of the DeuteroNoise study, investigating the effects of anthropogenic noise on oxidative stress and bioenergetic endpoints in marine invertebrates.

> **Paper:** manuscript in preparation.
> This repository will be updated with the full citation and DOI upon publication.

---

## Experiment overview

Five non-vertebrate chordate species were exposed to two acoustic treatments — DB-S and MSFD-S — for 1h. Nine biochemical assays were measured across redox (NADPHOX, CAT, GR, MDA, Nitrotyrosine, 8-OHdG) and bioenergetic (OCR, OxPhos efficiency, ATP synthesis) endpoints at two time points (1h and 24h).

---

## Repository contents

| File | Description |
|---|---|
| `redox_bioenergetics_analysis.R` | Main R analysis script |
| `README.md` | This file |

### Generated outputs (not versioned)

Running the script produces the following files in the working directory:

| File | Description |
|---|---|
| `01_data_technical_replicates_averaged.csv` | Technical replicates averaged per biological sample |
| `02_data_normalized_log2FC_biological_means.csv` | Normalized fold changes — biological level |
| `02b_data_normalized_log2FC_technical_points.csv` | Normalized fold changes — technical level (for plotting) |
| `03_control_reference_audit.csv` | Audit of control references used for normalization |
| `04_stats_treatment_vs_control_NO_adjustment.csv` | Statistical results |
| `06_sessionInfo.txt` | R session information |
| `figures_all/` | All figures in PDF and PNG format |

---

## Requirements

- **R** ≥ 4.4.1
- Packages: `tidyverse`, `readxl`, `ggplot2`, `emmeans`, `broom`

Packages are installed automatically if missing when the script is run.

---

## How to run

1. Clone or download this repository
2. Open `redox_bioenergetics_analysis.R` in R or RStudio
3. Set your working directory to the folder containing the input Excel file:
   ```r
   setwd("/path/to/your/folder")
   ```
4. Run the script. All outputs and figures will be saved in the working directory.

---

## Input data format

The input file is `redox_bioenergetics_template.xlsx`, sheet `DataEntry`. Each row is one measurement (technical replicate level). Required columns:

| Column | Description |
|---|---|
| `sample_id` | Unique identifier for each biological sample (animal) |
| `species` | Species code (see script for mapping to full names) |
| `treatment` | One of: `Control`, `DB-S`, `MSFD-S` |
| `time_h` | Time point: `1` or `24` |
| `assay` | Assay name |
| `value` | Numeric measurement |
| `unit` | Unit of measurement |
| `replicate_id` | Technical replicate identifier |
| `batch` | Analytical batch identifier |

---

## Statistical approach

Technical replicates were averaged within each biological sample prior to statistical analysis to avoid pseudoreplication. Fold changes were computed relative to the mean of control samples in the same analytical batch, species, assay, and time point. Statistical comparisons (DB-S and MSFD-S vs Control) were performed using two-sample t-tests on log2-transformed fold changes via the `emmeans` package. Each species–assay–time point combination was treated as an independent biological question; no correction for multiple comparisons was applied.


---

## Contact

MATTEO BOZZO
matteo.bozzo@unige.it
Università di Genova, Genoa, Italy
