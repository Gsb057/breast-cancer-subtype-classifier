# Breast Cancer Subtype Classifier (LumA vs. Basal)

A machine learning pipeline that classifies breast cancer patients into two PAM50 molecular subtypes — **Luminal A (LumA)** and **Basal-like** — from RNA-seq gene expression data, trained on TCGA and independently validated on an external GEO cohort.

> **Note on subtype definitions:** In this project, the Basal-like PAM50 subtype is used as a proxy for triple-negative breast cancer (TNBC). The two terms overlap substantially but are not clinically identical; see [Limitations](#limitations).

---

## Table of Contents

- [Project Summary](#project-summary)
- [Pipeline Overview](#pipeline-overview)
- [Repository Structure](#repository-structure)
- [Data Sources](#data-sources)
- [Methodology](#methodology)
- [Results](#results)
- [Installation](#installation)
- [Usage](#usage)
- [Reproducibility Check](#reproducibility-check)
- [Limitations](#limitations)
- [Future Work](#future-work)
- [References](#references)

---

## Project Summary

This project builds a supervised classifier that distinguishes LumA from Basal-like breast tumors using bulk RNA-seq gene expression. The pipeline covers the full applied bioinformatics workflow: data acquisition, cleaning, differential expression analysis (limma), machine learning model training and comparison, and independent external validation on a second, non-overlapping cohort (GEO GSE96058).

The final model — a Logistic Regression classifier trained on 3,350 differentially expressed genes — achieved perfect performance on the held-out TCGA test set and **98.45% accuracy (ROC-AUC 0.9997)** on external validation against 2,069 independent GEO samples, a dataset it had never seen during training or feature selection.

## Pipeline Overview

```
Raw TCGA data (expression + clinical)
        │
        ▼
Filter to LumA / Basal patients, clean, split 80/20 train-test
        │
        ▼
Differential expression analysis (limma) on training set only
        │
        ▼
Filter genes: adjusted p < 0.05 and |log2FC| > 1
        │
        ▼
Train & compare 4 classifiers (Logistic Regression, Balanced
Logistic Regression, Random Forest, SVM)
        │
        ▼
Select final model → Logistic Regression
        │
        ▼
Prepare independent GEO (GSE96058) validation set
using the same gene panel (HGNC symbol harmonization)
        │
        ▼
External validation on 2,069 unseen GEO samples
```

## Repository Structure

```
breast-cancer-subtype-classifier/
├── README.md
├── PROJECT_SUMMARY.md
├── LICENSE
├── requirements.txt
├── environment_r.md
├── .gitignore
├── scripts/
│   ├── 01_clean_data.py                  # Filter, clean, and split TCGA data
│   ├── 02_differential_exp.r             # limma differential expression analysis
│   ├── 03_training.py                    # Train and compare 4 ML classifiers
│   ├── 04_geo_external_data.R            # Download and filter GEO GSE96058 data
│   ├── 05_prepare_external_validation.r  # Harmonize gene panel, build validation set
│   └── 06_external_validation.py         # Run final model on external GEO data
├── models/
│   ├── logistic_regression_model.pkl     # Final trained classifier
│   ├── significant_genes.csv             # Differentially expressed genes selected by limma
│   └── gene_symbol_map.csv               # Frozen TCGA↔HGNC gene symbol lookup table
├── figures/
│   ├── pipeline_workflow.png
│   ├── confusion_matrix_tcga.png
│   ├── confusion_matrix_geo.png
│   └── roc_curve_geo.png
└── docs/
    ├── algorithm.md                      # Cleaned version of original planning notes
    └── methodology_notes.md              # Cleaned version of original understanding notes
```

Raw data (`raw_data/`) and intermediate outputs (`output/`, `data_clean/`) are intentionally excluded from version control — see the [Usage](#usage) table above for exactly what each script regenerates and where.

## Data Sources

| File | Role | Source | Place at |
|---|---|---|---|
| `HiSeqV2` | TCGA gene expression matrix (training + internal test) | [UCSC Xena — TCGA.BRCA.sampleMap/HiSeqV2](https://xenabrowser.net/datapages/?dataset=TCGA.BRCA.sampleMap%2FHiSeqV2&host=https%3A%2F%2Ftcga.xenahubs.net) | `raw_data/HiSeqV2` |
| `TCGA.BRCA.sampleMap_BRCA_clinicalMatrix` | TCGA clinical/phenotype data (PAM50 subtype labels) | [UCSC Xena — TCGA.BRCA.sampleMap/BRCA_clinicalMatrix](https://xenabrowser.net/datapages/?dataset=TCGA.BRCA.sampleMap%2FBRCA_clinicalMatrix&host=https%3A%2F%2Ftcga.xenahubs.net) | `raw_data/TCGA.BRCA.sampleMap_BRCA_clinicalMatrix` |
| `GSE96058_gene_expression_...transformed.csv.gz` | External validation expression data | [NCBI GEO — GSE96058 supplementary files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) | `raw_data/` (extract if downloaded as `.gz`; see note below) |
| GSE96058 phenotype/clinical data | External validation subtype labels | Fetched automatically via `GEOquery::getGEO("GSE96058")` inside `04_geo_external_data.R` — no manual download needed | — |

The TCGA expression data downloaded from UCSC Xena is pre-normalized and already log2(count + 1) transformed, so no additional normalization or log transformation was applied.

**Note on the GSE96058 expression file:** depending on how it's downloaded/extracted, this file may end up nested inside a folder of the same name (e.g. `.../GSE96058_..._transformed.csv/GSE96058_..._transformed.csv`) rather than directly in `raw_data/`. Check the actual path after extraction and update the `expr_path` variable at the top of `04_geo_external_data.R` to match — `fread()` reads both the compressed `.gz` and the extracted `.csv` correctly, so either form works as long as the path is correct.

## Methodology

### 1. Data Cleaning
- Patients were filtered to the LumA and Basal PAM50 subtypes only, using the `PAM50Call_RNAseq` column in the clinical matrix.
- Patient IDs were intersected between the expression file and phenotype file so only patients present in both were kept.
- Genes with more than 20% zero values across the 576-patient LumA + Basal cohort (i.e., zero in more than 115 of 576 samples) were removed.
- Data was split 80/20 into train (460 patients) and test (116 patients) sets, stratified by subtype.

### 2. Differential Expression Analysis (limma)
Differential expression was performed with **limma** rather than DESeq2, because DESeq2 expects raw RNA-seq counts and performs its own normalization internally, while the TCGA HiSeqV2 data used here is already normalized and log2-transformed — a mismatch that would violate DESeq2's assumptions. limma is designed for already-processed, continuous expression data of exactly this kind.

The analysis was run only on the training set to avoid information leakage into the test set:
- A design matrix was built with LumA set as the reference level.
- `lmFit()` estimated, for every gene, how much its expression differs between LumA and Basal.
- `eBayes()` applied empirical Bayes moderation to assess how statistically trustworthy each of those differences is, borrowing strength across genes.
- `topTable()` extracted the resulting per-gene statistics (fold change, raw p-value, adjusted p-value).
- Genes were retained if adjusted p-value < 0.05 **and** |log2 fold change| > 1 (i.e., raw fold change > 2).

### 3. Gene Symbol Harmonization (HGNC)
Because TCGA and GEO use gene identifiers from different points in time, some TCGA gene symbols are outdated relative to current HGNC nomenclature. When preparing the external validation set (`05_prepare_external_validation.r`), 234 of the 3,445 significant genes could not be matched directly to the GEO dataset's column names. `HGNChelper::checkGeneSymbols()` was run on these unmatched genes to identify current HGNC-approved equivalents; where a suggested symbol matched a GEO column name, that GEO column was renamed back to the original TCGA symbol so the two datasets would align on a common naming convention. This recovered roughly 150 additional genes, and the resulting mapping was saved as `gene_symbol_map.csv`.

`gene_symbol_map.csv` is committed to this repository as a **static, frozen lookup table** rather than regenerated by the pipeline scripts. This is intentional: `HGNChelper`'s underlying symbol database can be updated over time, so re-running the lookup later is not guaranteed to reproduce the exact same mapping. Freezing the output preserves the exact gene correspondence used to produce the results in this repository.

### 4. Machine Learning
Four classifiers were trained on the differentially expressed gene set and evaluated on the held-out TCGA test set:
- Logistic Regression
- Logistic Regression with `class_weight="balanced"` (to address the class imbalance of 87 LumA vs. 29 Basal in the test set)
- Random Forest
- Support Vector Machine (SVM)

**Logistic Regression was selected as the final model.** All four classifiers achieved identical performance on the internal test set, so model choice came down to secondary criteria: Logistic Regression is the simplest of the four, offers direct interpretability through per-gene coefficients, is computationally efficient, and supports straightforward biological interpretation of which genes drive each prediction.

### 5. External Validation
To test whether the model generalizes beyond TCGA, it was validated against **GSE96058**, an independent breast cancer cohort from GEO with its own PAM50 subtype calls.

- Of the 3,445 genes originally selected by limma, only 3,211 were directly present in the GEO dataset due to differences in gene annotation/platform.
- After HGNC symbol correction, an additional ~150 genes were recovered, and the TCGA model was **retrained on the 3,350-gene set common to both TCGA and GEO** (the harmonized `matching_train_x` / `matching_test_x` feature set), so that training, internal testing, and external validation all used an identical, directly comparable gene panel.
- The retrained Logistic Regression model was then applied to the GEO expression data (2,069 samples: 1,709 LumA, 360 Basal) and predictions were compared against GEO's own PAM50 labels.

## Results

### Internal TCGA Test Set (116 held-out patients)

All four models achieved identical, perfect performance on the internal test set:

| Model | Accuracy | Precision | Recall | F1-score |
|---|---|---|---|---|
| Logistic Regression | 1.00 | 1.00 | 1.00 | 1.00 |
| Balanced Logistic Regression | 1.00 | 1.00 | 1.00 | 1.00 |
| Random Forest | 1.00 | 1.00 | 1.00 | 1.00 |
| SVM | 1.00 | 1.00 | 1.00 | 1.00 |

<img width="828" height="678" alt="confusion_matrix_tcga" src="https://github.com/user-attachments/assets/2cc3760c-0537-4825-8a82-dc28ce304301" />


This level of performance was investigated for potential data leakage before being accepted (see [Limitations](#limitations) for the full discussion). No leakage was found: the train/test split preceded feature selection, differential expression was run using training data only, and test labels were never used until final evaluation.

### External Validation (GSE96058, 2,069 independent GEO samples)

| Metric | Value |
|---|---|
| Accuracy | 98.45% |
| ROC-AUC | 0.9997 |

**Classification report:**

| Class | Precision | Recall | F1-score | Support |
|---|---|---|---|---|
| Basal | 1.00 | 0.91 | 0.95 | 360 |
| LumA | 0.98 | 1.00 | 0.99 | 1,709 |

**Confusion matrix:**

|  | Predicted Basal | Predicted LumA |
|---|---|---|
| **Actual Basal** | 328 | 32 |
| **Actual LumA** | 0 | 1,709 |

<img width="818" height="678" alt="confusion_matrix_geo" src="https://github.com/user-attachments/assets/bc24beb8-33c0-4934-90d4-418ae68dd7b1" />
<img width="796" height="682" alt="ROC_curve_geo" src="https://github.com/user-attachments/assets/69828936-5e6c-47ff-906e-be11415b2607" />


### Interpretation

The internal TCGA performance (100% across all four models) is unusually high but was verified not to result from data leakage — the biological reason is that LumA and Basal-like tumors are two of the most molecularly distinct PAM50 subtypes, and thousands of genes are strongly differentially expressed between them, making this a comparatively easy classification task among breast cancer subtypes.

The external validation result is the more meaningful measure of real-world generalization, since GSE96058 is a fully independent cohort with its own sample collection, sequencing, and subtype-calling process. The model correctly classified all 1,709 LumA samples and 328 of 360 Basal samples, misclassifying 32 Basal samples as LumA (zero LumA samples were misclassified as Basal). This asymmetry suggests the model is more conservative about calling Basal — consistent with LumA being the majority class during training (87 vs. 29 in the internal test set, and similarly imbalanced in the training set).

## Installation

**Requirements:** Python 3.12, R (with Bioconductor).

```bash
# Python dependencies
pip install -r requirements.txt
```

R dependencies (limma, GEOquery, data.table, HGNChelper) are listed separately in [`environment_r.md`](environment_r.md), since R doesn't have a single-file install convention equivalent to `requirements.txt`.

## Usage

Scripts are numbered in pipeline order, but note that **03 (training) must run after 04 and 05**, because the final model is trained on the gene panel harmonized against GEO, not the raw limma output.

Before running the scripts, create the working folders they write to (these are gitignored and won't exist yet on a fresh clone):

```bash
mkdir raw_data output data_clean
```

Then place raw TCGA and GEO files in `raw_data/` as described in [Data Sources](#data-sources), and run:

```bash
python scripts/01_clean_data.py
Rscript scripts/02_differential_exp.r
Rscript scripts/04_geo_external_data.R
Rscript scripts/05_prepare_external_validation.r
python scripts/03_training.py
python scripts/06_external_validation.py
```

**What each script needs and produces:**

| Step | Script | Requires | Produces |
|---|---|---|---|
| 1 | `01_clean_data.py` | `raw_data/HiSeqV2`, `raw_data/TCGA.BRCA.sampleMap_BRCA_clinicalMatrix` | `output/cleaned_expression_data.csv`, `output/cleaned_phenotype_data.csv`, `output/{train_X,test_X,train_y,test_y}.csv` |
| 2 | `02_differential_exp.r` | Output of step 1, `models/gene_symbol_map.csv`* | `output/significant_genes.csv`, `output/filtered_train_x.csv`, `output/filtered_test_x.csv` |
| 3 | `04_geo_external_data.R` | `raw_data/GSE96058_..._transformed.csv(.gz)` (GEO phenotype fetched automatically) | `data_clean/GSE96058_expr_LumA_Basal.{csv,rds}`, `data_clean/GSE96058_pheno_LumA_Basal.csv`, `checkpoint.RData` |
| 4 | `05_prepare_external_validation.r` | Output of steps 2 and 3 | `output/matching_train_x.csv`, `output/matching_test_x.csv`, `data_clean/ext_test_Y.csv`, `data_clean/matching_ext_test_x.csv` |
| 5 | `03_training.py` | `output/matching_train_x.csv`, `output/matching_test_x.csv`, `output/train_y.csv`, `output/test_y.csv` | `models/logistic_regression_model.pkl` |
| 6 | `06_external_validation.py` | `models/logistic_regression_model.pkl`, `data_clean/matching_ext_test_x.csv`, `data_clean/ext_test_Y.csv` | Console metrics (accuracy, classification report, confusion matrix, ROC-AUC) + ROC curve plot |

\* *`gene_symbol_map.csv` was originally generated by an HGNC-correction step inside an earlier version of `02_differential_exp.r` (see [Methodology](#3-gene-symbol-harmonization-hgnc)). That step has since been removed from the script; the file is committed directly to `models/` as a static lookup table rather than regenerated on each run.*

## Reproducibility Check

To verify the instructions above actually work for someone who isn't me, I cloned this repository into a separate folder and followed only the documented Usage steps — no reuse of my original project's local files or working directory, and TCGA/GEO data downloaded fresh from the source links.

**Issues this caught and fixed:**

- `output/` and `data_clean/` don't exist on a fresh clone and must be created manually before running the scripts (now noted above).
- `02_differential_exp.r` was reading `gene_symbol_map.csv` from the wrong folder — fixed to read from `models/`, where the file is actually committed.
- `04_geo_external_data.R` had a hardcoded local path — replaced with a relative path.
- `04_geo_external_data.R` never saved the `.rds` version of the GEO expression matrix that `05_prepare_external_validation.r` expects — added the missing `saveRDS()` call.(now fixed)
- Scripts assume the working directory is the project root, not `scripts/` — worth knowing if a script fails on a path that looks correct.

**Result:** the full pipeline (`01 → 02 → 04 → 05 → 03 → 06`) ran end-to-end on freshly downloaded data. Internal TCGA test accuracy reproduced at 100% across all four models. External validation (GSE96058) reproduced at 98.74% accuracy, ROC-AUC 0.9997 — close to but not identical to the original run's 98.45% / 0.9997. The small difference is expected: `HGNChelper`'s symbol database can change over time, so re-running gene symbol correction selected a slightly different (3,291 vs. 3,350) but overlapping gene set, and the downstream train/test split reflects this. Core conclusions reproduced correctly; exact numbers were not expected to match precisely.

**Environment note:** Bioconductor and NCBI GEO downloads intermittently failed during testing due to network restrictions on the testing network (a college wifi connection) — not a bug in the pipeline. Retrying (and in one case, a VPN) resolved it. Institutional or firewalled networks may need to account for this.

## Limitations

- **Basal-like is used as a proxy for TNBC.** The PAM50 Basal-like intrinsic subtype and clinically-defined triple-negative breast cancer overlap substantially (most TNBC tumors are Basal-like) but are not identical categories; this is a simplification adopted for this project rather than a claim of clinical equivalence.
- **Only two of five PAM50 subtypes are modeled.** LumA and Basal-like are the two most molecularly distinct subtypes; the more clinically challenging distinctions (e.g., Luminal A vs. Luminal B, or HER2-enriched) are not addressed here and would likely be substantially harder classification problems.
- **Perfect internal test accuracy warrants caution**, even after leakage checks. It reflects genuine biological separability between these two subtypes combined with a relatively small, well-curated test set (116 patients) — not evidence that the model would perform this well on more subtle distinctions or noisier data.
- **Class imbalance** (LumA majority) is present in both TCGA and GEO cohorts, and the one systematic error pattern observed externally (Basal → LumA misclassification, never the reverse) is consistent with this imbalance.
- **Not clinically validated.** This is a research/portfolio project using public retrospective cohorts, not a validated diagnostic tool.
- **84 of the original 3,445 significant genes could not be recovered** even after HGNC correction, due to obsolete identifiers, ambiguous mappings, or genes simply absent from the GEO platform.

## Future Work

- Extend classification to additional PAM50 subtypes (Luminal B, HER2-enriched, Normal-like).
- Investigate the 32 misclassified Basal samples in GSE96058 for shared characteristics (e.g., borderline PAM50 calls, tumor purity, batch effects).
- Compare limma-selected features against alternative feature selection approaches.
- Package the trained model and prediction pipeline as a simple command-line or notebook tool for use on new expression data (as scoped in the original prediction-phase algorithm).

## References

- TCGA-BRCA data via [UCSC Xena Browser](https://xenabrowser.net/)
- GSE96058: Brueffer et al., GEO accession [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058)
- `limma`: Ritchie et al., *limma powers differential expression analyses for RNA-sequencing and microarray studies*, Nucleic Acids Research, 2015.
- `HGNChelper`: R package for correcting outdated/malformed gene symbols against current HGNC nomenclature.

---

*This project was built independently as part of a bioinformatics portfolio. See `PROJECT_SUMMARY.md` for a condensed summary suitable for CVs and applications.*
