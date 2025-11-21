# Catalytic Activity Classifier

This project implements a simple bioinformatics pipeline for detecting whether a human protein has the molecular function **Catalytic Activity (GO:0003824)**.

## Task Description
Following the assignment instructions, the project performs:

1. **Sequence retrieval**  
   Protein sequences are obtained from UniProt (REST API or provided FASTA files).

2. **Feature extraction**  
   Protein features are generated using the **ProtLearn** library  
   (length, amino acid composition, and optional n-gram features).

3. **Classification**  
   A machine learning classifier (SVM) is trained to distinguish:
   - **1 → Catalytic Activity proteins**
   - **0 → Non-catalytic proteins**

4. **Evaluation**  
   The model is evaluated using:
   - Accuracy  
   - Confusion matrix  
   - Classification report  
   - ROC curve  

## Structure

