# MR-meniscus-immune-inflammation

Analytical R code for the manuscript:

> **Causal Effects of 731 Immune Cell Phenotypes and 91 Inflammatory Proteins on Meniscus Injury: A Comprehensive Mendelian Randomization Study with Replication in FinnGen R12**
>
> Shiyou Ren, Dan Li, Ya Ding, Xilong Cui, Haiyang Yu  
> *Submitted to: Journal of Translational Medicine, 2026*

---

## Overview

This repository contains the five core R scripts used to perform a comprehensive two-sample Mendelian randomization (MR) study evaluating the causal effects of 731 immune cell phenotypes and 91 circulating inflammatory proteins on meniscus injury, with independent replication in FinnGen Release 12.

The analytical pipeline follows five sequential steps:

| Step | Script | Purpose |
|------|--------|---------|
| 1 | `01_forward_MR_pipeline.R`   | Forward MR for all 731 immune phenotypes and 91 inflammatory proteins against meniscus injury (FinnGen R5) |
| 2 | `02_sensitivity_analyses.R`  | Four-tier sensitivity validation (Reverse MR, Steiger filtering, MR-PRESSO, heterogeneity & pleiotropy) |
| 3 | `03_mediation_MR.R`          | Two-step mediation MR across 264 immune-protein-meniscus pathways |
| 4 | `04_colocalization.R`        | Bayesian colocalization analysis (coloc.abf) for the 8 robust inflammatory proteins |
| 5 | `05_R12_replication.R`       | Independent replication in FinnGen R12 (31,840 cases / 315,115 controls) |

---

## Data Sources

All input data are publicly available GWAS summary statistics:

| Data | Source | Accession |
|------|--------|-----------|
| 731 immune cell phenotypes | Orru et al. *Nat Genet* 2020 (n = 3,757, SardiNIA) | GCST90001391-GCST90002121 |
| 91 inflammatory proteins   | Zhao et al. *Nat Immunol* 2023 (n = 14,824) | GCST90274758-GCST90274848 |
| Meniscus injury (R5)       | FinnGen Release 5 (n = 13,568 cases / 147,221 controls) | finn-b-M13_MENISCUSDERANGEMENTS |
| Meniscus injury (R12)      | FinnGen Release 12 (n = 31,840 cases / 315,115 controls) | gs://finngen-public-data-r12/ |

---

## Software Requirements

- **R**: version 4.6.0 or later
- **R packages**:
  - `TwoSampleMR` (v0.7.4)
  - `ieugwasr` (v1.1.0)
  - `MendelianRandomization` (v0.10.0)
  - `MRPRESSO` (v1.0)
  - `coloc` (v5.2.3)
  - `data.table`, `dplyr`, `boot`

Install with:

```r
# Bioconductor packages
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("coloc")

# CRAN packages
install.packages(c("TwoSampleMR", "ieugwasr", "MendelianRandomization", 
                   "data.table", "dplyr", "boot"))

# GitHub-only packages
remotes::install_github("rondolab/MR-PRESSO")
```

---

## Directory Structure

```
MR-meniscus-immune-inflammation/
├── README.md
├── scripts/
│   ├── 01_forward_MR_pipeline.R
│   ├── 02_sensitivity_analyses.R
│   ├── 03_mediation_MR.R
│   ├── 04_colocalization.R
│   └── 05_R12_replication.R
└── MR_results/                          # Output directory (created by scripts)
    ├── all_results_immune.rds
    ├── all_results_inflammatory.rds
    ├── PAPER_TableS1_immune_33.csv
    ├── PAPER_TableS2_inflammatory_8.csv
    ├── mediation_full_table.csv
    ├── coloc_protein_meniscus.csv
    ├── Table5A_immune_R5_vs_R12.csv
    └── Table5B_inflammatory_R5_vs_R12.csv
```

---

## Reproducibility Notes

### Random seed
All scripts use `set.seed(20260101)` to ensure reproducibility of bootstrap and MR-PRESSO simulations.

### IV selection thresholds
- **Immune phenotypes**: P < 1e-5 (consistent with prior MR studies of this dataset)
- **Inflammatory proteins**: P < 5e-6 (given the modest sample size of the source GWAS)
- **LD clumping**: r² < 0.001, kb = 10,000 (1000 Genomes Project EUR reference)

### Significance thresholds
- Forward MR (immune): nominal P < 0.05 (Bonferroni and FDR-corrected results also reported)
- Forward MR (inflammatory proteins): exploratory P < 0.20 for downstream pathway analysis (see Methods 2.4.2)
- Reverse MR exclusion: P < 0.05
- Bootstrap mediation: 95% CI based on 1,000 iterations

### Path configuration
Each script begins with a `WORK_DIR` and data path variables that **must be modified** to match your local environment. Specifically:
- `INFL_PROTEIN_DIR`: path to the 91 inflammatory protein GWAS .tsv.gz files
- `R12_FILE`: path to the FinnGen R12 meniscus injury GWAS file

---

## How to Run

Scripts should be executed in numerical order:

```bash
Rscript scripts/01_forward_MR_pipeline.R
Rscript scripts/02_sensitivity_analyses.R
Rscript scripts/03_mediation_MR.R
Rscript scripts/04_colocalization.R
Rscript scripts/05_R12_replication.R
```

**Estimated runtime** (Windows, 16 GB RAM, broadband connection):

| Script | Time |
|--------|------|
| 01 (forward MR) | ~6-10 hours (bottlenecked by OpenGWAS API) |
| 02 (sensitivity) | ~1-2 hours |
| 03 (mediation) | ~3-4 hours |
| 04 (colocalization) | ~30 minutes |
| 05 (R12 replication) | ~2 hours |

---

## Key Findings (summary)

Replication in FinnGen R12 confirmed strong directional concordance:

- **Immune phenotypes**: 32/33 (97.0%) directionally concordant; 10 reach nominal significance in R12
- **Inflammatory proteins**: 7/8 (87.5%) directionally concordant; 2 replicated (MMP-10, SULT1A1)
- **TNFRSF9 excluded**: direction reversed in R12 (R5 β = -0.051 vs R12 β = +0.118), classified as a false positive (see Section 3.6.2 of the manuscript)

---

## Citation

If you use this code or build upon this work, please cite:

> Ren S, Li D, Ding Y, Cui X, Yu H. Causal Effects of 731 Immune Cell Phenotypes and 91 Inflammatory Proteins on Meniscus Injury: A Comprehensive Mendelian Randomization Study with Replication in FinnGen R12. *Journal of Translational Medicine*. 2026.

---

## Contact

For questions or issues regarding this code, please contact:

- **Corresponding author**: Haiyang Yu, MD (fy.yhy@163.com)
- **Code maintainer**: Shiyou Ren

---

## License

This code is provided under the MIT License for academic and non-commercial use.

---

## Acknowledgments

We thank the FinnGen consortium, the SardiNIA project (Orru et al.), and the Olink pQTL meta-analysis consortium (Zhao et al.) for making their GWAS summary statistics publicly available.

This research was funded by the Clinical Medicine Translational Research Special Program of Anhui Provincial Department of Science and Technology (grant number 202527c10020008).
