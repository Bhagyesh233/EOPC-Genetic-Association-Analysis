# Early-Onset Pancreatic Cancer (EOPC) Genetic Association Analysis

A genome-wide association study (GWAS) pipeline in R that identifies candidate germline variants on Chromosome 18 associated with Early-Onset Pancreatic Cancer (EOPC) using logistic regression with covariate adjustment.

## Overview

This project performs a genetic association analysis by merging patient phenotype data with germline variant calls, running variant quality control, and fitting logistic regression models for each variant. Results are visualized via a Manhattan plot and the top 100 significant variants are exported.

## Dataset

| File | Description |
|---|---|
| `phenotypes.tsv` | Patient-level data: age, BMI, sex, ancestry, smoking history, principal components, cancer status |
| `candidate_EOPC_variants.allele_counts.tsv` | Germline variant allele counts across samples on Chromosome 18 |

## Pipeline

1. **Data Loading** — Phenotype and variant data loaded via `data.table` and `tidyverse`
2. **Phenotype QC** — Age and BMI: median imputation; smoking history NAs replaced with `"missing"`
3. **Variant QC** — Variants filtered by MAF ≥ 0.01 and missingness ≤ 5%
4. **Sample Matching** — Common samples identified across phenotype and variant datasets
5. **Association Analysis** — Logistic regression per variant, adjusting for age, sex, ancestry, smoking history, BMI, and 5 principal components (PC1–PC5)
6. **Results** — Variants ranked by p-value; top 100 exported to `top100_EOPC_variants.csv`
7. **Visualization** — Manhattan plot with Bonferroni-corrected significance threshold

## Key Findings

- 3 variants on Chromosome 18 exceed the Bonferroni significance threshold (p < 2.7e-5)
- Strongest signal at ~30 Mb (p ~ 1e-12)
- Signals cluster in a specific chromosomal region, suggesting a localized genetic risk locus for EOPC

## Output

| File | Description |
|---|---|
| `top100_EOPC_variants.csv` | Top 100 variants ranked by association p-value |
| `manhattan_plot.png` | Manhattan plot of all variants on Chromosome 18 |

## R Dependencies

```r
install.packages(c("data.table", "tidyverse"))
```

## Usage

1. Place `phenotypes.tsv` and `candidate_EOPC_variants.allele_counts.tsv` in the working directory
2. Open `CGL_EOPC_assessment.Rmd` in RStudio
3. Knit the document to reproduce the analysis

## Author

**Bhagyesh Vaze**
