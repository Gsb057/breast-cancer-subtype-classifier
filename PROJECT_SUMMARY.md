# Project Summary

Built an end-to-end machine learning pipeline to classify breast cancer patients into two PAM50 molecular subtypes — Luminal A and Basal-like (used as a proxy for triple-negative breast cancer) — from RNA-seq gene expression data. Using TCGA-BRCA data (576 patients) from UCSC Xena, I performed data cleaning, differential expression analysis with limma to identify significant genes (adjusted p < 0.05, |log2FC| > 1), and trained and compared four classifiers (Logistic Regression, Balanced Logistic Regression, Random Forest, SVM). Logistic Regression was selected as the final model for its interpretability and computational efficiency, achieving 100% accuracy on a held-out internal test set.

To test generalization beyond TCGA, I independently validated the model on GSE96058, an external GEO cohort of 2,069 patients the model had never seen. This required harmonizing gene identifiers between datasets using HGNChelper to correct outdated TCGA gene symbols against current HGNC nomenclature, then retraining on the shared gene panel. The model achieved 98.45% accuracy and a 0.9997 ROC-AUC on external validation, correctly classifying all LumA samples and 91% of Basal samples.

This project reflects a complete applied bioinformatics workflow — from raw public genomic data through statistical feature selection, model comparison, and rigorous external validation — built and reasoned through independently.

*(228 words)*
