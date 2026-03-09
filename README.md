# Glioma Transcriptomic Data Analysis

This project performs exploratory transcriptomic analysis of glioma gene expression data using Python.  
The aim is to identify highly variable genes and explore expression patterns across different tumor types using statistical and visualization techniques.

## Dataset

Gene expression data were obtained from the NCBI Gene Expression Omnibus (GEO).

- Dataset: GSE4290  
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4290

- Platform annotation: GPL570  
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570

The dataset contains microarray gene expression profiles from glioma samples and non-tumor brain tissue.

## Objectives

- Explore transcriptomic variation in glioma samples
- Identify highly variable genes
- Investigate gene–gene correlations
- Visualize sample clustering using dimensionality reduction
- Compare gene expression patterns across tumor types

## Methods

The analysis pipeline includes:

1. Data preprocessing
   - Loading GEO expression matrix
   - Filtering numeric gene expression values

2. Feature selection
   - Variance-based selection of highly variable genes

3. Exploratory analysis
   - Gene–gene correlation heatmap

4. Dimensionality reduction
   - Principal Component Analysis (PCA)

5. Metadata integration
   - Linking gene expression with tumor type information

6. Visualization
   - Heatmaps
   - PCA scatter plots
   - Boxplots
   - Violin plots
   - Tumor distribution charts

## Tools & Libraries

- Python
- Pandas
- NumPy
- Seaborn
- Matplotlib
- Scikit-learn

## Key Outputs

The analysis generates:

- Correlation heatmap of highly variable genes
- PCA visualization of sample clustering
- Distribution plots of tumor types
- Gene expression comparisons across tumor categories

All figures are saved in the `figures/` directory.

## Project Structure
