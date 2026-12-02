# Plasma proteomic signature of metabolic burden adds modest prognostic value across diseases


Analysis code accompanying the manuscript:

> **Plasma proteomic signature of metabolic burden adds modest prognostic value across diseases**  
> *Nature Communications* 

---

## Overview

This repository contains the complete analysis pipeline for the study. Starting from the
UK Biobank (UKB) baseline assessment, the code:

1. builds the analysis cohort and a five-component **metabolic burden score (MBS)**;
2. performs phenome-wide Cox regression (**PheWAS**) for 1,100 incident PheCode outcomes,
   including a 1-year landmark and proportional-hazards diagnostics;
3. derives a plasma **proteomic metabolic-burden score (PMBS)** from Olink Explore data using
   bootstrap Elastic-Net stability selection and Ridge regression, with frozen preprocessing
   and a temporal (early/late recruitment) derivation–validation split;
4. evaluates incremental prognostic value (ΔC-index, calibration slope, continuous NRI,
   competing risks);
5. characterises the proteomic signature (protein–component associations, metabolic axes,
   enrichment, attenuation, "supercore" ranking);
6. generates all main and supplementary figures and tables.

The entire pipeline is contained in a single script (`Analysis_code.R`, 22 sequential steps).

## Repository contents

| File | Description |
|---|---|
| `Analysis_code.R` | Complete analysis pipeline (all 22 steps, single file) |
| `helpers_riskset.R` | Helper functions `build_riskset()` (disease-specific risk sets) and `prep_base()` |

## Software requirements

- **R 4.5.2** (development and validation environment; `x86_64-w64-mingw32`)
- Operating system: tested on Windows 11; the code is otherwise platform independent
- Suggested hardware: >= 16 CPU cores and >= 32 GB RAM 
- R packages (versions used to produce the results):

| Package | Version | | Package | Version |
|---|---|---|---|---|
| data.table | 1.18.2.1 | | patchwork | 1.3.2 |
| survival | 3.8-6 | | cowplot | 1.2.0 |
| dplyr | 1.2.0 | | tableone | 0.13.2 |
| lubridate | 1.9.5 | | smd | 0.8.0 |
| glmnet | 4.1.10 | | flextable | 0.9.11 |
| caret | 7.0.1 | | officer | 0.7.5 |
| pROC | 1.19.0.1 | | openxlsx | 4.2.8.1 |
| ggplot2 | 4.0.2 | | clusterProfiler | 4.18.4 |
| org.Hs.eg.db | 3.22.0 | | GO.db | 3.22.0 |

PDF output requires a Cairo-capable graphics device (bundled with R on Windows/macOS).

## Input data. 
Individual-level UK Biobank data cannot be redistributed and are not included. 
The pipeline expects the UKB extract, Olink proteomics, the PheCode mapping file, 
the medication-coding table and the primary-care files under the folder layout 
described at the top of Analysis_code.R. Access: https://www.ukbiobank.ac.uk/.

