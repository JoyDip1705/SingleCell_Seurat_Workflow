# Single-Cell RNA Sequencing Data Analysis with Seurat
# Description: This script performs a complete single-cell RNA sequencing analysis workflow,
#              including quality control, normalization, dimensionality reduction (PCA, t-SNE, UMAP),
#              clustering, marker finding, and cell type annotation using SingleR.

# 1. Setup and Data Loading ------------------------------------------------------------------

# Load necessary libraries
library(Seurat)
library(tidyverse)
library(patchwork)
library(clustree)
library(celldex) # For SingleR reference data
library(SingleR) # For automated cell type annotation
library(dplyr)

# Note: consider setting the working directory relative to the script location
setwd("C:/Users/Joy/Desktop/SingleCell/sample_filtered_feature_bc_matrix")

# Define the data directory
data_dir <- "C:/Users/Joy/Desktop/SingleCell/sample_filtered_feature_bc_matrix"

# Read the 10x Genomics data (filtered feature-barcode matrix)
Data <- Read10X(data.dir = data_dir)

# Create the Seurat object
scRNA <- CreateSeuratObject(Data, project = "PBMC")
print(scRNA)


# 2. Quality Control (QC) and Filtering ------------------------------------------------------
# Goal: Remove low-quality cells, doublets, and empty droplets.

# Calculate the percentage of mitochondrial (MT) reads
# MT genes in human often start with "MT-". The pattern might need adjustment for other species or datasets.
scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^MT[-\\.]")

# View the metadata with the new MT column
View(scRNA@meta.data)

# Visualize QC metrics before filtering
VlnPlot(scRNA, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
# ggsave("QC_VlnPlot_Before_Filtering.png") # Uncomment to save the plot

# QC diagnostic plots: FeatureScatter helps visualize correlations and define filtering thresholds
plot1 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  geom_smooth(method = "lm") +
  ggtitle("nCount_RNA vs. percent.mt (Pre-Filtering)")
plot2 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = "lm") +
  ggtitle("nCount_RNA vs. nFeature_RNA (Pre-Filtering)")

# Visualize both the plot together
plot1 + plot2
# ggsave("QC_ScatterPlots_Before_Filtering.png") # Uncomment to save the plot

# Apply filtering
# Typical thresholds:
# nFeature_RNA > 500: Filter out potential empty droplets/very low-quality cells
# nFeature_RNA < 6000: Filter out potential doublets
# percent.mt < 5: Filter out cells with high mitochondrial content (often dying cells)
scRNA <- subset(scRNA, subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 5)


# Visualize FeatureScatter after filtering for comparison
plot3 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = "lm") +
  ggtitle("nCount_RNA vs. nFeature_RNA (Post-Filtering)")

plot2 + plot3 # Combine pre and post filtering plots for visual comparison


# 3. Normalization and Feature Selection (SCTransform) --------------------------------------
# SCTransform is a modern, variance-stabilizing transformation for scRNA-seq data.

scRNA <- SCTransform(scRNA,
                     vars.to.regress = "percent.mt", # Regress out the effect of mitochondrial reads
                     variable.features.n = 3000,     # Select top 3000 variable features
                     vst.flavor = "v2",              # Use V2 flavor (faster and recommended)
                     verbose = FALSE)

# Check the effect of normalization (optional, for quality check)
plot4 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = "lm") +
  ggtitle("nCount_RNA vs. nFeature_RNA (Post-SCT)")

# plot4 # Uncomment to view the plot


# 4. Dimensionality Reduction (PCA, t-SNE, UMAP) ---------------------------------------------

# A. Principal Component Analysis (PCA)
# Run PCA on the SCT assay (normalized and scaled data)
scRNA <- RunPCA(scRNA, assay = "SCT", verbose = FALSE)

# Look at PCA results
print(scRNA[["pca"]], dims = 1:5, nfeatures = 5) # Top genes driving the first 5 PCs
VizDimLoadings(scRNA, dims = 1:2, reduction = "pca") # Visualize loadings for PC1 and PC2

# PCA scatter plot (cells in PC space)
DimPlot(scRNA, reduction = "pca", pt.size = 0.5)

# Heatmap of genes contributing to PCs (to visually assess PC relevance)
DimHeatmap(scRNA, dims = 1:15, cells = 500, balanced = TRUE)

# Determine the number of PCs to use (Elbow Plot)
ElbowPlot(scRNA)
# Based on the elbow plot, visually choose the point where the elbow 'breaks' (e.g., dim 15)
# Use this number of dimensions (dims = 1:15) for subsequent steps.


#Non-linear dimensionality reduction using t-sne and umap
# B. t-distributed Stochastic Neighbor Embedding (t-SNE)
scRNA <- RunTSNE(scRNA, reduction = "pca", dims = 1:15)

# C. Uniform Manifold Approximation and Projection (UMAP)
scRNA <- RunUMAP(scRNA, reduction = "pca", dims = 1:15)

# Plot results
plot_tsne <- TSNEPlot(scRNA, pt.size = 0.5) + ggtitle("t-SNE Plot")
plot_umap <- UMAPPlot(scRNA, pt.size = 0.5) + ggtitle("UMAP Plot")

plot_tsne + plot_umap
# ggsave("TSNE_and_UMAP_PreClustering.png") # Uncomment to save the plot

# Identify variable features for later reference
# Finding top 20 variable genes from datasets
head(VariableFeatures(scRNA), 20)

#Visualize expression of canonical immune cell marker genes on the UMAP embedding
plot5 <- FeaturePlot(scRNA, 
                     c("CD3D","CD4","CD8A","MS4A1","NKG7","GNLY","CD14","LYZ","S100A8","S100A9","HLA-DRA","CST3","PPBP"),
                     ncol = 4,
                     reduction = "umap")

plot5

#Visualize expression of canonical immune cell marker genes on the TSNE embedding
plot6 <- FeaturePlot(scRNA, 
                     c("CD3D","CD4","CD8A","MS4A1","NKG7","GNLY","CD14","LYZ","S100A8","S100A9","HLA-DRA","CST3","PPBP"),
                     ncol = 4,
                     reduction = "tsne")

plot6

# 5. Clustering ------------------------------------------------------------------------------

# Construct a Shared Nearest Neighbor (SNN) graph
scRNA <- FindNeighbors(scRNA, dims = 1:15) # Use the same PCs as for UMAP/t-SNE

# Perform clustering at a chosen resolution
# Resolution parameter influences the number of clusters found (higher = more clusters)
scRNA <- FindClusters(scRNA, resolution = 0.1)
scRNA <- FindClusters(scRNA, resolution = 0.2)
scRNA <- FindClusters(scRNA, resolution = 0.3)
scRNA <- FindClusters(scRNA, resolution = 0.4)
scRNA <- FindClusters(scRNA, resolution = 0.5)

# Check the number of clusters found
table(scRNA$seurat_clusters)

# Visualize clusters on t-SNE/UMAP
plot7_tsne <- DimPlot(scRNA, reduction = "tsne", label = TRUE, pt.size = 0.5) + ggtitle("t-SNE with Clusters (resolution=0.5)")
plot8_umap <- DimPlot(scRNA, reduction = "umap", label = TRUE, pt.size = 0.5) + ggtitle("UMAP with Clusters (resolution=0.5)")

plot7_tsne + plot8_umap
# ggsave("TSNE_UMAP_Clustering.png") # Uncomment to save the plot

# Optional: Check cluster stability across different resolutions (requires 'clustree')
# Note: FindClusters automatically runs with several resolutions and stores them
clustree(scRNA, prefix = "SCT_snn_res.")


# 6. Cluster Marker Finding ------------------------------------------------------------------

# Find markers for all clusters (only positive log2FC for initial markers)
# min.pct = 0.25: Minimum percentage of cells in the cluster expressing the gene
# logfc.threshold = 0.25: Minimum log2 fold-change
cluster_markers <- FindAllMarkers(scRNA, only.pos = TRUE, min.pct = 0.25,
                                  logfc.threshold = 0.25)

# Display the top 5 markers per cluster
top5_markers <- cluster_markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
print(top5_markers)

# Number of markers found per cluster
table(cluster_markers$cluster)


# 7. Cluster Annotation with SingleR ---------------------------------------------------------
# Automated cell type annotation using a reference dataset (HumanPrimaryCellAtlasData)

# Load the reference dataset
ref <- HumanPrimaryCellAtlasData()

# Convert Seurat object to SingleCellExperiment (SCE) object
sce <- as.SingleCellExperiment(scRNA)

# Run SingleR prediction
# test = the SCE object, ref = the reference data, labels = main cell type labels in ref
pred <- SingleR(test = sce, ref = ref, labels = ref$label.main)

# Add SingleR predicted labels to Seurat metadata
scRNA$Annotation <- pred$labels

head(scRNA)

##Rename clustering
## show cluster levels (current identities)
levels(Idents(scRNA))

# Contingency table: cluster vs. SingleR label
table(scRNA$seurat_clusters, scRNA$Annotation)

# Find the dominant cell type annotation for each cluster
cluster_annotation <- as.data.frame(table(scRNA$seurat_clusters, scRNA$Annotation)) %>%
  group_by(Var1) %>%
  slice_max(Freq) %>%
  dplyr::select(Cluster = Var1, Annotation = Var2)

print(cluster_annotation)

# Prepare new labels vector for renaming
new_cluster_ids <- cluster_annotation$Annotation
names(new_cluster_ids) <- cluster_annotation$Cluster

# Rename Clusters in Seurat object's 'ident' slot
scRNA <- RenameIdents(scRNA, new_cluster_ids)

# Check the new cluster levels (identities)
levels(scRNA)

# Visualize the final annotated clusters on t-SNE
DimPlot(scRNA, reduction = "tsne", label = TRUE, pt.size = 0.5) +
  ggtitle("t-SNE Plot with SingleR Cell Type Annotation")
# ggsave("TSNE_Annotated.png") # Uncomment to save the plot

# Visualize the final annotated clusters on UMAP
DimPlot(scRNA, reduction = "umap", label = TRUE, pt.size = 0.5) +
  ggtitle("UMAP Plot with SingleR Cell Type Annotation")
# ggsave("UMAP_Annotated.png") # Uncomment to save the plot


# 8. Visualization of Annotated Clusters and Markers -----------------------------------------

# Find All Markers (Upregulated and Downregulated)
# Setting only.pos = FALSE to find both positive (upregulated) and negative (downregulated) markers
cluster_markers_all <- FindAllMarkers(scRNA,
                                      only.pos = FALSE,
                                      min.pct = 0.25,
                                      logfc.threshold = 0.25)

# Top upregulated genes per cluster (using the original 'cluster_markers' or filtering 'cluster_markers_all')
top_up <- cluster_markers_all %>%
  filter(avg_log2FC > 0) %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

# Top downregulated genes per cluster
top_down <- cluster_markers_all %>%
  filter(avg_log2FC < 0) %>%
  group_by(cluster) %>%
  top_n(n = -5, wt = avg_log2FC) # Use n = -5 to get the top 5 most negative (downregulated)

head(top_up)
head(top_down)

# Heatmap of top upregulated genes across clusters
DoHeatmap(scRNA, features = top_up$gene, label = TRUE) +
  ggtitle("Heatmap of Top 5 Upregulated Genes per Cluster")
# ggsave("Heatmap_Top_Upregulated_Markers.png") # Uncomment to save the plot

# Violin plots for specific genes of interest (using the 'seurat_clusters' metadata column for grouping)
# Note: Use the 'idents' slot (renamed clusters) for better visualization if desired
VlnPlot(scRNA, features = c("S100A12", "CLEC4E", "FOLR3"), group.by = "seurat_clusters")
VlnPlot(scRNA, features = c("CD4", "VCAN", "FCN1"), group.by = "seurat_clusters")

# Feature plots (spatial expression on t-SNE/UMAP) for specific genes
FeaturePlot(scRNA, features = c("CD4", "VCAN", "FCN1"), reduction = "tsne", ncol = 3)
# ggsave("FeaturePlot_Genes_TSNE.png") # Uncomment to save the plot

# Optional: Save the final Seurat object
# saveRDS(scRNA, file = "scRNA_annotated_object.rds")

# 9. Session Information ---------------------------------------------------------------------
# Print the session info for reproducibility
sessionInfo()

# End of Script