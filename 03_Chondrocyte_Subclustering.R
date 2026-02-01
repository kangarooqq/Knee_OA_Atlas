##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage
#
# Author: KANG CHENGWEI
# Part 3: Chondrocyte Subclustering, Annotation, and Compositional Analysis
# Date: 2026-02-01
##############################################################################

# --- 1. Environment Setup & Subsetting ---
library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(patchwork)
library(viridis)
library(readr)

set.seed(2025)
curr_date <- format(Sys.Date(), "%Y%m%d")

# Extract Chondrocytes for high-resolution subclustering
# Ensure 'cell_type' exists from Part 2
stopifnot("cell_type" %in% colnames(merged_filt@meta.data))
chondro_sub <- subset(merged_filt, subset = cell_type == "Chondrocytes")

# --- 2. Re-processing Chondrocyte Subset ---
DefaultAssay(chondro_sub) <- "RNA"
chondro_sub <- NormalizeData(chondro_sub)
chondro_sub <- FindVariableFeatures(chondro_sub, selection.method = "vst", nfeatures = 2000)

# Regression of mitochondrial content to refine subpopulation separation
chondro_sub <- ScaleData(chondro_sub, vars.to.regress = "percent.mt", 
                         features = VariableFeatures(chondro_sub))
chondro_sub <- RunPCA(chondro_sub, npcs = 30, verbose = FALSE)

# --- 3. Integration & Batch Correction (Harmony) ---
# Essential for large-scale knee OA cohorts to align samples while preserving biology
chondro_sub <- RunHarmony(chondro_sub, group.by.vars = "orig.ident", 
                          reduction.use = "pca", dims.use = 1:30)

# --- 4. Clustering & Dimensionality Reduction ---
dims_use <- 1:30
chondro_sub <- FindNeighbors(chondro_sub, reduction = "harmony", dims = dims_use)
# resolution 0.6 is selected based on biological interpretability
chondro_sub <- FindClusters(chondro_sub, resolution = 0.6)
chondro_sub <- RunUMAP(chondro_sub, reduction = "harmony", dims = dims_use)

# --- 5. Biological Annotation of Subclusters ---
# Mapping IDs based on canonical and study-specific markers
# References: SZC (PRG4+), HomC (COL2A1 high), CPC (HTRA1+), DegC (VCAM1/ADAMTS5+)
id_map <- c(
  "0"  = "HomC",   "1"  = "RegC",   "2"  = "CPC",    "3"  = "EC",     "4"  = "ProC",
  "5"  = "SZC",    "6"  = "PreHTC", "7"  = "DegC",   "8"  = "LncC",   "9"  = "MetC", 
  "10" = "HTC"
)

chondro_sub <- RenameIdents(chondro_sub, id_map)
chondro_sub$cell_type_sub <- Idents(chondro_sub)

# Clinical/Biological Order for Figures
sub_levels <- c("SZC", "HomC", "CPC", "EC", "RegC", "MetC", "LncC", "PreHTC", "ProC", "HTC", "DegC")
chondro_sub$cell_type_sub <- factor(chondro_sub$cell_type_sub, levels = sub_levels)
Idents(chondro_sub) <- "cell_type_sub"

# --- 6. Visualization & Compositional Analysis (Figure 3) ---

# Define professional palette for subclusters
advanced_colors <- c(
  "#3C5488FF", "#4DBBD5FF", "#00A087FF", "#3BC1FF", "#F39B7FFF", 
  "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#7E6148FF", "#B09C85FF", "#631879FF"
)

# A) Subcluster UMAP
p_umap <- DimPlot(chondro_sub, reduction = "umap", label = TRUE, 
                  repel = TRUE, cols = advanced_colors) + 
  NoAxes() + ggtitle("Chondrocyte Subpopulations")

# B) Group-wise Proportion Shift (Key OA Finding)
prop_df <- as.data.frame(prop.table(table(chondro_sub$cell_type_sub, chondro_sub$group), margin = 2))
colnames(prop_df) <- c("Subtype", "Group", "Proportion")

p_prop <- ggplot(prop_df, aes(x = Group, y = Proportion, fill = Subtype)) +
  geom_bar(stat = "identity", width = 0.6, color = "white") +
  scale_fill_manual(values = advanced_colors) +
  theme_classic() + labs(y = "Relative Proportion") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# --- 7. Differential Expression (Marker Discovery) ---
chondro_markers <- FindAllMarkers(chondro_sub, only.pos = TRUE, 
                                  min.pct = 0.25, logfc.threshold = 0.25)
write_csv(chondro_markers, paste0("Chondrocyte_Markers_All_", curr_date, ".csv"))

# --- 8. Save Subset Object ---
library(qs)
qsave(chondro_sub, file.path("results", "Chondrocyte_Subclustered_Object.qs"))