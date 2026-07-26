# R Dependencies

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
