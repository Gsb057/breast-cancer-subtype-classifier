# Methodology Notes

A deliberate explanation of the pipeline's core steps, written to consolidate my own understanding.
Note: These are my original planning and working notes. Some details — particularly the gene-symbol harmonization step and its gene counts — changed as the pipeline developed. See the README for the final pipeline.

## 1. Cleaning

**Filtering the phenotype file to Basal and LumA only:**
- Open the file using pandas.
- Read the `PAM50Call_RNAseq` column.
- Keep only the rows where the subtype is LumA or Basal.
- Write those rows to an output CSV.

**Matching patient IDs across both files:**
- Open both files using pandas.
- Get the patient ID column from each.
- The cleaned phenotype file has the correct patient IDs, so store that column in a variable.
- Check the expression file for each of those patient IDs.
- Keep the ones that match; remove the ones that don't.

## 2. Differential Expression Analysis

We want genes that determine whether a sample is Basal or LumA. Differential expression analysis is a filtering step: examine every gene and keep the ones that show a strong, statistically believable difference between LumA and Basal tumors. Those surviving genes become the features used for machine learning.

Process:
- Find the raw p-value for each gene.
- Use it to find the adjusted p-value.
- Find the fold change for each gene.
- Keep the gene if fold change > 2 and adjusted p-value < 0.05.

All of this is done using a program called **limma**, following this logic: take a gene, split samples into LumA and Basal sets, find the average expression for each set. The difference between the two averages is the fold change. Using those two sets, compute the adjusted p-value.

### Algorithm

1. Use limma to find the fold change, raw p-value, and adjusted p-value.
2. Apply the filtering criteria; only surviving genes are selected.

Notes on the implementation:
- `Train_X` has to be transposed, since limma requires that orientation. Before transposing, the first column needs to be set as row names, so the whole data frame contains only numeric values and transposing works correctly.
- **`lmFit`**: for each gene, estimates how much expression differs between LumA and Basal.

  ```
  Expression matrix
          ↓
  Take Gene1
          ↓
  Look at every patient's Gene1 expression
          ↓
  Look at every patient's subtype
          ↓
  Estimate how much Gene1 differs between LumA and Basal
          ↓
  Save that result
          ↓
  Repeat for Gene2
          ↓
  Repeat ~20,000 times
  ```

- **`eBayes`**: `lmFit` produces a per-gene difference estimate for all ~20,000 genes. `eBayes` calculates how statistically trustworthy each of those differences is.
- **`topTable`**: outputs the final statistics table (fold change, raw p-value, adjusted p-value) per gene.

## Notes

- Basal-like subtype is used as a proxy for TNBC.
- **Limma** was used instead of DESeq2 because DESeq2 is designed for raw RNA-seq count data and performs its own normalization internally. This TCGA HiSeqV2 dataset is already normalized and transformed as `log2(norm_count + 1)`, so limma is the more appropriate tool for analyzing already-processed expression data.

---

## Verification: 116/116 Logistic Regression Accuracy

The Logistic Regression model achieved 116 correct predictions out of 116, with 0 incorrect. At first this looked suspicious, since perfect accuracy can sometimes indicate data leakage. The result was investigated and verified not to be caused by obvious leakage.

**Checks performed:**

**1. Train/test data separation.** The dataset was split before any machine learning: 460 patients × 3,445 genes for training, 116 patients × 3,445 genes for testing. The test set was never used during training.

**2. Patient ID alignment check.** Verified that `exp_train.index.equals(meta_train.index)` and `exp_test.index.equals(meta_test.index)` both return `True`, confirming expression rows correctly match their subtype labels (e.g., expression row `TCGA-E2-A14Z-01` matches label row `TCGA-E2-A14Z-01 → LumA`).

**3. No label information inside gene features.** The model input (`exp_train`) contains only gene expression values. The subtype label (`PAM50Call_RNAseq`) is stored separately in `meta_train`. The classifier never received the answer during training.

**4. Feature filtering leakage check.** Differential expression filtering was performed using only the training data (`train_X + train_y → limma → significant genes → filter train_X and test_X using those genes`). Test set labels were not used during gene selection, so the test data did not influence feature selection.

**5. Test set used only after training.** Workflow: training data (expression + labels) → train Logistic Regression → learn coefficients. Then, separately: testing expression only → `model.predict()` → compare predictions with the held-out test labels. Test labels were only used for evaluation after prediction, never before.

**Conclusion:** The 116/116 accuracy is unusually high, but based on these checks there is no evidence of direct data leakage. Likely explanations:
- TCGA breast cancer subtypes have strong underlying biological expression differences.
- Differential expression filtering selected highly informative genes.
- LumA vs. Basal is a comparatively distinct classification task among PAM50 subtypes.
- The model uses thousands of biologically meaningful gene features.

Further validation was still identified as necessary: comparison against Random Forest and SVM, evaluation via confusion matrix/precision/recall/F1, and testing on an independent external dataset — all of which were subsequently completed (see README).

---

## External Validation Gene Matching

External validation data: GEO accession **GSE96058** (expression + phenotype).

The TCGA-trained classifier was built using 3,445 differentially expressed genes. During preparation of the independent GEO validation dataset, only 3,211 of these genes were directly available — the remaining 234 were absent due to platform and gene annotation differences between TCGA and GEO.

To ensure the training and external validation datasets used an identical feature set, the TCGA training and testing data were filtered to retain only the 3,211 shared genes. The full model comparison (Logistic Regression, Balanced Logistic Regression, Random Forest, SVM) was then retrained on this common gene set, and the final Logistic Regression model from this retraining was used for external validation.

Of the genes for which HGNC suggested updated names, 152 of those updated names were found to exist in the external dataset.

```
3,445 model genes
        │
        ▼
3,211 found directly
        │
        ▼
234 missing
        │
        ▼
HGNC symbol correction
        │
        ▼
150 additional genes recovered
        │
        ▼
3,361 total usable genes
84 still missing
```
