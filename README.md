# Longitudinal Multi-Omics Integration in Inflammatory Bowel Disease (MOFA2 & LMM)

## Overview
This repository contains an R pipeline integrating longitudinal metabolomics (`MBX`), metagenomics (`MGX`), and metatranscriptomics (`MTX`) data from the Human Microbiome Project 2 (HMP2 / IBDMDB). Using **Multi-Omics Factor Analysis (MOFA2)** and **Linear Mixed-Effects Models (LMMs)**, the workflow identifies shared multi-omic signatures that differentiate Crohn’s Disease (CD), Ulcerative Colitis (UC), and non-IBD controls across follow-up weeks.

## Dataset
All data comes from the Inflammatory Bowel Disease Multi'omics Database (IBDMDB / HMP2 Data Portal), originally published by Lloyd-Price et al. (*Nature*, 2019).

* **Metadata:** `hmp2_metadata_2018-08-20.csv` (longitudinal stool samples across CD, UC, and non-IBD participants)
* **Metabolomics (MBX):** Untargeted LC-MS (`HMP2_metabolomics_w_metadata.biom.gz`)
* **Metagenomics (MGX):** HUMAnN 3 functional pathway abundances (`pathabundances_3.tsv.gz`)
* **Metatranscriptomics (MTX):** HUMAnN 3 functional pathway abundances (`pathabundances_3.tsv.gz`)

## Pipeline Workflow
1. **Preprocessing & Filtering (`01-Data-preprocessing.R`)**
   * Extracts `pathabundance` columns from MGX and MTX tables, dropping `UNMAPPED`, `UNINTEGRATED`, and `UNCLASSIFIED` rows.
   * Retains MGX/MTX pathways present in ≥20% of samples, imputes zeros with `zCompositions::cmultRepl`, and applies a Centered Log-Ratio (CLR) transformation.
   * Filters MBX features with ≤50% missing/zero values, applies a `log2(x + 1)` transformation, and median-centers each sample.
   * Removes sample outliers per omics layer based on Euclidean distance (`> Q3 + 1.5 × IQR`) and keeps the top 1,000 most variable features (ranked by IQR) per layer.

2. **Batch Correction & MOFA2 Integration (`02-MOFA2-analysis.R`)**
   * Adjusts for technical batch effects from sample receipt dates (`date_of_receipt`) using `limma::removeBatchEffect` while preserving clinical group differences (`~ diagnosis`).
   * Aligns unpaired longitudinal samples across the three layers into an `NA`-padded union matrix and trains a 20-factor MOFA2 model.

3. **Longitudinal Modeling (`03-Exploratory-analysis-lmm.R`)**
   * Fits random-intercept LMMs (`Factor ~ week_num * diagnosis + (1 | subject_ID)`) using `lmerTest` on variance-backed factors.
   * Applies Benjamini-Hochberg (`BH-FDR`) correction across Type III ANOVA terms and runs post-hoc slope (`emtrends`) and mean (`emmeans`) comparisons.

## Key Results
MOFA2 inferred 20 latent factors, with metagenomics explaining >80% of total variance and metatranscriptomics and metabolomics each explaining ~40–60%. Five factors (`Factors 4, 5, 6, 10, and 11`) showed significant associations with clinical diagnosis (`BH-FDR < 0.01`):

* **Factor 4 (UC-Specific Decline):** Driven primarily by *Bacteroides fragilis* nucleotide and amino acid biosynthesis pathways, Factor 4 declines steadily over follow-up weeks in UC patients (`slope = -0.0103/wk`; Tukey-adjusted `CD vs. UC p = 0.0138`, `Interaction FDR = 0.0338`) while remaining flat in CD and non-IBD groups.
* **Factor 10 (CD-Specific Rise):** Driven by *Bacteroides thetaiotaomicron* de novo purine, amino acid, and anaerobic fatty acid synthesis pathways, Factor 10 increases over time specifically in CD patients (`slope = +0.0101/wk`; `CD vs. nonIBD p = 0.0023`; `CD vs. UC p = 0.0170`, `Interaction FDR = 0.0053`).

| Factor 4 Trend (UC-Specific Decline) | Factor 10 Trend (CD-Specific Rise) |
| :---: | :---: |
| ![Factor 4 Trend](03-results/lmm_plots/factor4_trend.png) | ![Factor 10 Trend](03-results/lmm_plots/factor10_trend.png) |

Full LMM ANOVA statistics are saved in `03-results/lmm_anova_fdr_results.csv`:

| Factor | Significant Terms (`BH-FDR < 0.05`) | Longitudinal Pattern |
| :--- | :--- | :--- |
| **Factor 4** | `diagnosis` (`0.0008`), `week_num:diagnosis` (**`0.0338`**) | UC-specific downward trend |
| **Factor 10** | `diagnosis` (`0.0052`), `week_num:diagnosis` (**`0.0053`**) | CD-specific upward trend |
| **Factor 11** | `diagnosis` (`0.0005`), `week_num` (`0.0015`) | Parallel decline across groups |
| **Factor 6** | `diagnosis` (`0.0008`), `week_num` (`0.0115`) | Consistent shift across groups |
| **Factor 5** | `diagnosis` (`0.0008`) | Stable group separation across time |

![Factor 10 Metagenomics Drivers](03-results/lmm_plots/factor10_weights_metagenomics.png)

## Repository Structure
```text
multiomics-lmm/
├── .gitignore
├── multiomics-lmm.Rproj
├── README.md
├── 01-data/
├── 02-scripts/
│   ├── 01-Data-preprocessing.R
│   ├── 02-MOFA2-analysis.R
│   └── 03-Exploratory-analysis-lmm.R
└── 03-results/
    ├── qc_plots/
    ├── lmm_plots/
    ├── lmm_anova_fdr_results.csv
    └── significant_factors_top_features.csv
```

## Reproducibility
1. Clone the repository and open `multiomics-lmm.Rproj` in RStudio.
2. Download the raw HMP2 metabolomics, HUMAnN 3 pathway abundance (`MGX`/`MTX`), and metadata files into `01-data/` (ignored by Git).
3. Run the scripts in `02-scripts/` in order (`01` -> `02` -> `03`).

*Note: Before running the R scripts, a bash command using `biom-format` was used to convert `HMP2_metabolomics_w_metadata.biom.gz` to `.tsv` and extract metabolite metadata. You can also handle this directly in R with the `biomformat` package.*

### Software & Packages
Analyses were run in **R (v4.6.1)** using:

* `tidyverse` (v2.0.0) / `ggplot2` (v4.0.3)
* `zCompositions` (v1.6.2)
* `limma` (v3.68.5)
* `MOFA2` (v1.22.1)
* `lme4` (v2.0-6) & `lmerTest` (v3.2-1)
* `emmeans` (v2.0.5)

## References
* Lloyd-Price, J., Arze, C., Ananthakrishnan, A. N., Schirmer, M., Avila-Pacheco, J., Poon, T. W., ... & Huttenhower, C. (2019). Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*, 569(7758), 655–662.
* Argelaguet, R., Arnol, D., Bredikhin, D., Deloro, Y., Velten, B., Marioni, J. C., & Stegle, O. (2020). MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biology*, 21(1), 111.
