# R Dependencies

R does not have a single universal lockfile convention as widely used as Python's `requirements.txt`, so R package dependencies are listed here instead.

## Required packages

| Package | Source | Used in |
|---|---|---|
| `limma` | Bioconductor | `02_differential_exp.r` |
| `GEOquery` | Bioconductor | `04_geo_external_data.R` |
| `data.table` | CRAN | `04_geo_external_data.R`, `05_prepare_external_validation.r` |
| `HGNChelper` | CRAN | Used historically to generate `models/gene_symbol_map.csv` (see README, Methodology section 3) — not required to run the current version of the pipeline scripts, only needed if regenerating the gene symbol mapping from scratch |

## Installation

```r
install.packages("BiocManager")
BiocManager::install(c("limma", "GEOquery"))
install.packages("data.table")
install.packages("HGNChelper")  # only needed if regenerating gene_symbol_map.csv
```

## Recording exact versions used

For full reproducibility, run this after installing and paste the output here (or in a `sessionInfo.txt` file) once finalized:

```r
sessionInfo()
```

This records exact R version, OS, and package versions used to produce the results in this repository.
