## Cancer Subtype Prediction

Note: These are my original planning and working notes. Some details — particularly the gene-symbol harmonization step and its gene counts — changed as the pipeline developed. See the README for the final pipeline.

Classifying two subtypes from the given data: **Luminal A** and **Triple Negative**.

- Clean the data
- Differential expression analysis
- Build a classifier

> **Note:** Basal-like is used as a proxy for TNBC (triple-negative breast cancer) throughout this project.

## What I Understand

- Collect breast cancer data from the source (the raw data contains all breast cancer subtypes).
- Normalize the data, since some genes have more sequencing depth than others.
- Select the genes needed to distinguish Luminal A from Triple Negative.
- Analyze which samples express those genes at high levels.
- Use this to classify how many samples are Luminal A vs. Triple Negative, and which samples belong to which group, visualized with a cluster plot.
- Normalization adjusts for the fact that every patient sample has different sequencing depth. For this dataset, the data comes pre-normalized.

### Log2 transformation

The log2 value is the power to which 2 must be raised to produce a given number:

```
log2(2)    = 1      because 2^1 = 2
log2(4)    = 2      because 2^2 = 4
log2(8)    = 3      because 2^3 = 8
log2(16)   = 4      because 2^4 = 16
log2(1024) = 10     because 2^10 = 1024
log2(1000) ≈ 9.97
```

Because `log2(0)` is undefined, 1 is added to every expression value before transforming: `log2(value + 1)`.

### P-values

The p-value tells us whether an observed difference could have happened by chance. A low p-value means the difference is unlikely to be random; a high p-value means it plausibly is. The conventional threshold is p < 0.05.

In more depth: the data includes many patients differing by age, tumor size, and other factors. Most of that variation is normal biological noise — genes affected only by that noise aren't useful for classification and should be ignored. We want genes whose average expression genuinely separates Luminal A from Triple Negative. If the difference between subtype averages for a gene is small, it's not significant and doesn't help classification. If the difference is large, it's a useful classifying feature.

### Adjusted p-value

To find the adjusted p-value, rank the genes by raw p-value from smallest to largest, then apply:

```
adjusted p-value = raw p-value × (total number of genes / gene's rank)
```

## Algorithm — Research Phase

1. Get the data: collect data from the portal, keeping only Luminal A and Triple Negative patients.
2. Clean the data.
3. Split the data into train/test sets.
4. Apply log2 transformation to gene expression values.
5. Calculate the difference between subtypes for each gene.
6. Use that difference to find the raw p-value.
7. Rank genes by raw p-value.
8. Use the ranking to find the adjusted p-value, and eliminate non-significant genes using adjusted p < 0.05 and fold change > 2.
9. The surviving significant genes become the classification features.
10. Train a model to differentiate subtypes using those significant genes.
11. Test the model on different data.
12. Visualize the results with a plot.

## Algorithm — Prediction Phase

1. Collect data from the user.
2. Clean the data.
3. Check whether log2 transformation is needed.
4. Check that all genes the model was trained on are present.
5. Select only the genes the model was trained on.
6. Feed the genes to the prediction model.
7. Output the prediction as Luminal A or Basal.

---

## Research Phase Log

### 1. Collecting the Data ✅

Used the UCSC Xena Browser to collect TCGA breast cancer data. Two files were downloaded: the gene expression file, and a phenotype file containing patient details (age, subtype, etc.). The `PAM50Call_RNAseq` column in the phenotype file gives each patient's subtype; the expression file gives each patient's gene expression values.

### 2. Cleaning the Data ✅

- Filter the phenotype file to LumA and Basal rows only ✅
- Match patient IDs across both files (remove IDs present in only one file) ✅
- Remove genes where more than 20% of patients have a zero value ✅
- Remove NaN values, or fill with the median ✅
- Remove duplicate genes, keeping the one with the highest average expression ✅
- After cleaning, split the data 80% train / 20% test ✅
- Save the cleaned file separately, without modifying the raw file ✅

### 3. Log2 Transformation ✅

- Open the data and visually inspect it ✅
- Confirm values are in the 0–20 range ✅
- Document in the README: "TCGA HiSeqV2 data from UCSC Xena is pre-normalized and log2(value+1) transformed" ✅
- Skip transformation, since it's already done ✅

### 4. Differential Expression Analysis (done using limma) ✅

1. Use temporary variables `Train_x` and `Train_y` for the differential expression step, so the original files aren't modified — there's a lot of transposing involved. ✅
2. Set the first column as row names so the data frame is transposable with `t()`. ✅
3. Transpose the expression data frame so it works with limma. ✅
4. Use limma to find fold change, raw p-value, and adjusted p-value: ✅
   - Build the design matrix ✅
   - Set LumA as the reference level, for calculating fold change ✅
   - Check that patient ID column names match the row order in the design matrix ✅
   - Use `lmFit`, `eBayes`, `topTable` to generate the results table ✅
5. Filter and keep genes where fold change > 2 (`|logFC| > 1`) and adjusted p-value < 0.05: ✅
   - Using `|logFC| > 1` (fold change > 2) rather than `|logFC| > 2` (fold change > 4), since the stricter threshold would be too restrictive and leave too few genes ✅
   - Filter the results ✅
   - Store the result as `significant_genes.csv` ✅
   - Extract the names of the significant genes ✅
   - Return to `Train_X`, keep only those genes, save as `filtered_train_x.csv` ✅
   - Filter `test_X` for the same genes, save as `filtered_test_x.csv` ✅

### 5. Machine Learning Model Training

**5.1 Load prepared datasets** ✅
- Load the filtered training and testing expression matrices.
- Load the corresponding subtype labels.
- Verify patient IDs match between expression data and labels, and that the number of features is identical between training and testing sets.

**5.2 Train a Logistic Regression classifier** ✅
- Purpose: build a simple baseline classifier that learns the relationship between gene expression patterns and subtype labels.
- Process: training expression data (patients × genes) + subtype labels (LumA/Basal) → Logistic Regression → learned gene weights (coefficients) → subtype prediction model.

**5.3 Generate predictions using Logistic Regression** ✅
- Process: testing expression data → trained model → predicted subtype.
- Evaluate initial performance using number of correct/incorrect predictions and accuracy.

**5.4 Handle class imbalance** ✅
- The dataset is imbalanced: LumA = 87, Basal = 29.
- Train a second Logistic Regression model with `class_weight="balanced"` to give more weight to the minority class, and compare against the unbalanced model.

**5.5 Interpret Logistic Regression features** ✅
- Extract learned coefficients and match them to gene names.
- Positive coefficient → higher expression shifts prediction toward LumA.
- Negative coefficient → higher expression shifts prediction toward Basal.
- Output the top Basal-associated and top LumA-associated genes, and compare feature importance between the normal and balanced models.

**5.6 Evaluate Logistic Regression performance** ✅
- Confusion matrix: actual vs. predicted subtype, to identify misclassifications.
- Precision: when the model predicts a subtype, how often is it correct.
- Recall: how many actual samples of a subtype were correctly identified.
- F1-score: combines precision and recall.
- Calculated for both the normal and balanced models.

**5.7 Train a Random Forest classifier** ✅
- Purpose: build a tree-based classifier to compare against Logistic Regression, evaluated with the same metrics.

**5.8 Train a Support Vector Machine (SVM) classifier** ✅
- Purpose: build another classifier using a different learning approach, evaluated with the same metrics.

**5.9 Compare all trained models** ✅
- Build a comparison table (Model | Accuracy | Precision | Recall | F1-score) across Logistic Regression, Balanced Logistic Regression, Random Forest, and SVM, and select the best-performing classifier.

**5.10 Save the final trained model** ✅
- Save the selected classifier and any required preprocessing information, so it can be used for future predictions.

### 6. External Testing / Validation

**Cleaning the external data** ✅

External source and script: **Prepare GSE96058 External Validation Dataset**

Goal: from a public GEO dataset, extract only the LumA and Basal samples (expression + labels) in a form small enough to load and test against the trained classifier.

Inputs:
- GEO accession: GSE96058
- Local expression file: `GSE96058_gene_expression_..._transformed.csv.gz` (genes × all samples, too large to load fully)

Outputs:
- `data_clean/GSE96058_expr_LumA_Basal.csv` — expression matrix, genes × LumA/Basal samples only
- `data_clean/GSE96058_pheno_LumA_Basal.csv` — matching phenotype table (labels), same sample order

Steps:
1. Fetch phenotype (clinical/label) data from GEO using `GEOquery::getGEO()`. GSE96058 has 2 sequencing platforms, so this returns a list of 2 tables.
2. Extract the phenotype table from each platform with `pData()`, then stack them with `rbind()` (safe, since both have identical columns).
3. Identify the label column (`pam50 subtype:ch1`) and the sample-ID column (`title`, values like F1, F2 — matches the expression file's column headers).
4. Filter the phenotype table to keep only LumA or Basal rows (`%in%` + logical row indexing).
5. Save the filtered sample IDs as a list — this is the exact set of columns to pull from the large expression file.
6. Peek at the expression file's header only (`fread(..., nrows = 0)`) to confirm the gene-ID column name and that sample IDs match, without loading any data rows.
7. Read the full expression file, selecting only the needed columns (`fread(..., select = c(gene_id_col, sample_ids))`) — this avoids ever loading the full file into RAM.
8. Save the filtered expression matrix and phenotype table to `data_clean/`, ready to reuse without repeating steps 1–7.
9. (Optional) Save `.rds` versions for faster reload later than re-parsing CSV.

Key concepts to remember:
- The expression file has genes as rows and samples as columns — opposite orientation from the phenotype table.
- The phenotype file has one row per patient, which makes it easy to filter.
- `fread(..., select=)` reads only chosen columns from a huge file, avoiding loading everything into RAM.
- Filter the phenotype table first, then use the resulting sample IDs to filter the expression file — never filter the huge file blindly.
- Always verify sample order matches between expression columns and phenotype rows, so labels line up correctly.

**Prediction / Validation** — `05_prepare_external_validation.py`:

1. Load the cleaned GEO expression file and cleaned GEO phenotype file. ✅
2. Prepare the phenotype file: keep only the sample ID and PAM50 subtype columns, rename if necessary, save as `ext_test_Y.csv`. ✅
3. Prepare the expression file:
   - Transpose the expression matrix so rows are patients and columns are genes. ✅
   - Ensure sample IDs match the phenotype file. ✅
   - Keep only samples present in both files. ✅
   - Load `significant_genes.csv`. ✅
   - Check that all genes required by the trained model are present. ❌
     - The TCGA-trained model requires 3,445 significant genes.
     - The external GSE96058 dataset uses a newer gene annotation and doesn't contain all of these genes.
     - Initial comparison: 3,211 matching genes, 234 missing genes.
   - Attempt gene symbol recovery: ✅
     1. Identify missing genes by comparing the 3,445 TCGA significant genes against the external dataset's genes; store unmatched genes as `missing_genes`.
     2. Use HGNChelper to identify current HGNC-approved symbols for outdated TCGA gene symbols, creating a mapping between old and new names.
     3. Search the external dataset for the updated HGNC symbols, rename recovered genes back to their original TCGA symbols, and recalculate the number of matching genes.
     4. Evaluate recovery: approximately 150 additional genes were recovered; final overlap increased from 3,211 to 3,361 genes; 84 genes remained unavailable due to obsolete identifiers, ambiguous mappings, or absence from the external dataset.
   - Create a common feature set: ✅
     - Apply the same HGNC mapping to update the TCGA gene symbols.
     - Identify the genes shared between TCGA and GSE96058.
     - Keep only the common genes in both datasets.
     - Retrain the classifier using the common feature set.
     - Save the updated `filtered_train_x.csv` and `filtered_test_x.csv`.
   - Prepare the final external validation matrix: ✅
     - Keep only the common genes in the external dataset.
     - Reorder gene columns to exactly match the retrained model.
     - Save as `ext_test_X.csv`.
4. Verify external validation data: ✅
   - Confirm patient IDs match between `ext_test_X` and `ext_test_Y`.
   - Confirm the number of genes matches the training data.
   - Confirm gene order is identical to the training data.
   - Check for missing values or missing required genes.

**Validation** — `06_external_validation.py`:

5. Load the saved Logistic Regression model. ✅
6. Generate predictions using `ext_test_X`. ✅
7. Compare predicted subtypes with `ext_test_Y`. ✅
8. Evaluate external validation performance: accuracy, confusion matrix, precision, recall, F1-score, ROC curve and AUC. ✅
9. Interpret the results and compare external performance with internal TCGA test performance.✅
   - Clean code✅
   - Push remaining files to git✅
   - Write a script for users to use this model✅
   - Documentation✅
