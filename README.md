# SingleCell_Seurat_Workflow

### 🧬 Complete R Workflow for Single-Cell RNA-seq (scRNA-seq) Analysis

This repository contains a comprehensive R script that demonstrates a standard, end-to-end analysis pipeline for single-cell RNA sequencing data using the popular **Seurat** package. The workflow covers everything from data loading and quality control (QC) to normalization, dimensionality reduction, clustering, and automated cell type annotation using **SingleR**.

---

## 🔬 Analysis Steps Covered

The script `single_cell_analysis_workflow.R` executes the following major steps:

1.  **Setup and Data Loading:** Reading in 10x Genomics data and creating the initial Seurat object.
2.  **Quality Control (QC):** Calculating and visualizing metrics like **nCount\_RNA**, **nFeature\_RNA**, and **percent.mt** (mitochondrial content) to filter out low-quality cells and potential doublets.
3.  **Normalization and Scaling:** Using **SCTransform** (v2) to stabilize variance and regress out unwanted technical variation (e.g., mitochondrial percent).
4.  **Dimensionality Reduction:** Performing **PCA**, **t-SNE**, and **UMAP** to visualize cellular heterogeneity.
5.  **Clustering:** Generating a Shared Nearest Neighbor (SNN) graph and identifying cell clusters using the **FindClusters** function.
6.  **Marker Finding:** Identifying positive and negative **cluster-specific marker genes** using `FindAllMarkers`.
7.  **Cell Type Annotation:** Utilizing the **SingleR** package with the `HumanPrimaryCellAtlasData` reference to automatically assign biological labels to the identified clusters.
8.  **Visualization:** Generating key plots including **Violin Plots**, **Feature Plots** (marker expression on UMAP/t-SNE), **DimPlots** (cluster visualization), and **Heatmaps** of top markers.

---

## 🛠 Prerequisites

This script requires R and several bioinformatics packages.

### 1. R Packages

Ensure you have the following packages installed in your R environment:

```R
install.packages(c("tidyverse", "patchwork", "clustree", "dplyr"))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("Seurat", "celldex", "SingleR", "SingleCellExperiment"))

2. Data

The script is set up to read filtered feature-barcode matrices from a 10x Genomics output folder.

    Input Data Path: Modify the data_dir variable in the script to point to your data:
    R

    data_dir <- "C:/path/to/your/sample_filtered_feature_bc_matrix"
    # Data <- Read10X(data.dir = data_dir)

🚀 Usage

    1 Clone this repository:
    Bash

    git clone [https://github.com/YourUsername/SingleCell-Seurat-Workflow.git](https://github.com/YourUsername/SingleCell-Seurat-Workflow.git)

    2. Open the R script: single_cell_analysis_workflow.R.

    3. Update the paths in Section 1 to match your system.

    4. Run the script line-by-line or in its entirety in RStudio.

    5. Adjust the QC thresholds (e.g., percent.mt < 5) and Clustering resolution (e.g., resolution = 0.5) based on your specific dataset.



💡 Acknowledgments

    1. The Seurat development team (Satija Lab).

    2. The SingleR and celldex package authors.
