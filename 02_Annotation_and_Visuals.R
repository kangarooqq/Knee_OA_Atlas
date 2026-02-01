##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage
#
# Author: KANG CHENGWEI 
# Part 2: Cell Annotation, Proportions, and Marker Visualization
# Date: 2026-02-01
##############################################################################

# --- 1. Environment Setup ---
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(scCustomize)
library(scRNAtoolVis)
library(viridis)
library(ggsci)

# Set date for version control
curr_date <- format(Sys.Date(), "%Y%m%d")

# --- 2. Professional Cell Type Annotation ---
# Mapping cluster IDs to biological cell types based on canonical markers
# Chondrocytes: COL2A1+, SOX9+ | Fibroblasts: COL1A1+, DCN+
# Endothelial: CLDN5+, VWF+ | Macrophages: C1QA+, CD68+
new_cluster_ids <- c(
  "0" = "Chondrocytes", "1" = "Chondrocytes", "2" = "Chondrocytes", 
  "3" = "Chondrocytes", "4" = "Fibroblasts",   "5" = "Chondrocytes", 
  "6" = "Chondrocytes", "7" = "Chondrocytes", "8" = "Chondrocytes", 
  "9" = "Chondrocytes", "10" = "Endothelial Cells", "11" = "Chondrocytes", 
  "12" = "Fibroblasts", "13" = "Chondrocytes", "14" = "Chondrocytes", 
  "15" = "Chondrocytes", "16" = "Chondrocytes", "17" = "Chondrocytes", 
  "18" = "Macrophages"
)

# Apply annotation
Idents(merged_filt) <- "seurat_clusters"
merged_filt <- RenameIdents(merged_filt, new_cluster_ids)
merged_filt$cell_type <- Idents(merged_filt)

# Set biological order for visualization (Main tissue first)
merged_filt$cell_type <- factor(merged_filt$cell_type, 
                                levels = c("Chondrocytes", "Fibroblasts", "Endothelial Cells", "Macrophages"))
Idents(merged_filt) <- "cell_type"

# --- 3. Experimental Grouping ---
# Assign groups based on sample IDs (NC: Normal Control, OA: Osteoarthritis)
merged_filt$group <- ifelse(grepl("OA", merged_filt$orig.ident), "OA", "NC")
merged_filt$group <- factor(merged_filt$group, levels = c("NC", "OA"))

# --- 4. High-Resolution Visualizations (Figure 1) ---

# Define a publication-quality color palette
my_colors <- c(
  "Chondrocytes"      = "#4D94D1", # Deep Blue (Cartilage Matrix)
  "Fibroblasts"       = "#00A087FF", # Teal (Matrix Remodeling)
  "Endothelial Cells" = "#E64B35FF", # Red (Vasculature)
  "Macrophages"       = "#7E6148FF"  # Brown (Immune Infiltration)
)

# A) UMAP with Corner Axes (Scientific Style)
p1 <- DimPlot(merged_filt, group.by = "cell_type", cols = my_colors, pt.size = 0.5) + 
  NoAxes() + ggtitle("Cell Type Annotation") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# B) Cell Proportion Analysis
p2 <- cellRatioPlot(object = merged_filt, 
                    sample.name = "group", 
                    celltype.name = "cell_type", 
                    fill.col = my_colors) + 
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# --- 5. Marker Verification (DotPlot with Group Annotation) ---
DefaultAssay(merged_filt) <- "RNA"
features_to_show <- list(
  "Chondrocyte" = c("COL2A1", "ACAN", "SOX9", "PRG4"),
  "Fibroblast"  = c("COL1A1", "CDH11", "DCN"),
  "Endothelial" = c("CLDN5", "VWF", "PECAM1"),
  "Macrophage"  = c("C1QA", "C1QB", "VSIG4")
)

p_dot <- DotPlot_scCustom(merged_filt, features = unlist(features_to_show), 
                          colors_use = viridis(20), scale = TRUE) + 
  facet_grid(. ~ factor(rep(names(features_to_show), lengths(features_to_show)), 
                        levels = names(features_to_show)), scales = "free", space = "free") +
  theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey90"))

# --- 6. Clinical Score: Matrix Synthesis Potential ---
matrix_genes <- list(c("COL2A1", "ACAN", "SOX9", "COL9A1", "COL11A1"))
merged_filt <- AddModuleScore(merged_filt, features = matrix_genes, name = "Matrix_Score")

vln_score <- VlnPlot(merged_filt, features = "Matrix_Score1", group.by = "group", pt.size = 0, 
                     cols = c("#3C5488FF", "#E76D72")) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  ggtitle("Matrix Synthesis Score (NC vs OA)") +
  theme(plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))

# --- 7. Exporting Figures ---
ggsave(paste0("Annotation_Combined_", curr_date, ".pdf"), plot = (p1 | p2), width = 12, height = 5)
ggsave(paste0("Marker_DotPlot_", curr_date, ".png"), plot = p_dot, width = 10, height = 6, dpi = 600)