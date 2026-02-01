##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage
#
# Author: KANG CHENGWEI 
# Part 1: Data Integration, Quality Control, and Normalization
# Date: 2026-02-01
##############################################################################
# --- 1. Environment Setup ---
library(here)
library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(qs)
library(scDblFinder)
library(SingleCellExperiment)

set.seed(2025)
options(future.globals.maxSize = 100 * 1024^3) # Set memory limit to 100GB

# --- 2. Data Loading and Merging ---
# Define sample IDs
samples <- c("OA1", "OA2", "OA3", "OA4", "NC1", "NC2", "NC3", "NC4")

# Load 10X data and create Seurat objects in a batch
seu_list <- lapply(samples, function(s) {
  data <- Read10X(s)
  CreateSeuratObject(counts = data, project = s)
})

# Merge all samples
merged_seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = samples, project = "Knee_OA_8")
rm(seu_list); gc()

# --- 3. Quality Control (QC) ---
# Calculate mitochondrial, ribosomal, and hemoglobin percentages
merged_seu[["percent.mt"]]   <- PercentageFeatureSet(merged_seu, "^MT-")
merged_seu[["percent.ribo"]] <- PercentageFeatureSet(merged_seu, "^RPL|^RPS")
merged_seu[["percent.hb"]]   <- PercentageFeatureSet(merged_seu, "^HB[^(P)]")

# Subset cells based on optimized thresholds for chondrocytes
merged_filt <- subset(
  merged_seu,
  subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & 
    nCount_RNA > 800 & nCount_RNA < 40000 & 
    percent.mt < 15 & 
    percent.ribo < 35 & 
    percent.hb < 2
)

# --- 4. Doublet Detection (Per-sample Basis) ---
obj_list <- SplitObject(merged_filt, split.by = "orig.ident")
obj_list <- lapply(obj_list, function(seu) {
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce)
  seu$scDblFinder_class <- colData(sce)$scDblFinder.class
  return(seu)
})

# Filter doublets and re-merge
merged_filt <- merge(obj_list[[1]], y = obj_list[-1])
merged_filt <- subset(merged_filt, subset = scDblFinder_class == "singlet")
rm(obj_list); gc()

# --- 5. Seurat V5 Standard Workflow & Batch Correction ---
merged_filt <- NormalizeData(merged_filt)
merged_filt <- FindVariableFeatures(merged_filt, nfeatures = 2000)
merged_filt <- ScaleData(merged_filt, vars.to.regress = "percent.mt")
merged_filt <- RunPCA(merged_filt, verbose = FALSE)

# Integration using Harmony to mitigate batch effects
merged_filt <- RunHarmony(merged_filt, group.by.vars = "orig.ident", reduction.save = "harmony")

# Downstream dimensionality reduction
merged_filt <- RunUMAP(merged_filt, reduction = "harmony", dims = 1:30)
merged_filt <- FindNeighbors(merged_filt, reduction = "harmony", dims = 1:30)
merged_filt <- FindClusters(merged_filt, resolution = 1.0)
merged_filt <- JoinLayers(merged_filt)

# --- 6. Data Preservation ---
qsave(merged_filt, file.path(res_dir, "Knee_OA_Clustered_Object.qs"))