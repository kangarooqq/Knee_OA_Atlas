##############################################################################
# Study: Chondrocyte Evolutionary Trajectory (Pseudotime Analysis)
# 
# Author: KANG CHENGWEI 
# Part 5: Monocle3 Analysis with Batch Correction & Trend Visualization
# Features: Harmony Alignment, Mitochondrial Regression, Ridge Plots
# Date: 2026-02-01
##############################################################################

# --- 1. Environment & Data Integration ---
library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(tidyverse)
library(viridis)
library(ggridges)
library(patchwork)

set.seed(2025)
curr_date <- "20251225"

# Ensure all layers are joined for Seurat V5 objects
Chondrocytes_merged_filt <- JoinLayers(Chondrocytes_merged_filt)

# Convert Seurat to Monocle3 CellDataSet (CDS)
cds <- as.cell_data_set(Chondrocytes_merged_filt)
rowData(cds)$gene_short_name <- rownames(rowData(cds))

# --- 2. Pre-processing & Batch Correction (The Harmony Pipeline) ---
# 2.1 Initial Pre-processing
cds <- preprocess_cds(cds, num_dim = 50)

# 2.2 Alignment: Removing sample effects (orig.ident) while regressing Mito%
message("🚀 Running Harmony alignment and regressing Mitochondrial content...")
cds <- align_cds(cds, 
                 alignment_group = "orig.ident", 
                 alignment_method = "harmony",
                 residual_model_formula_str = "~percent.mt") 

# 2.3 Manifold Learning (UMAP based on Aligned dimensions)
cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "Aligned")

# --- 3. Trajectory Learning & Root Selection ---
# 3.1 Constructing the Graph
cds <- learn_graph(cds, use_partition = FALSE, 
                   learn_graph_control = list(minimal_branch_len = 25))

# 3.2 Defining the Biological Origin (SZC: Superficial Zone Chondrocytes)
# Orthopedic Logic: SZC represents the healthy starting point of the trajectory
root_cells <- colnames(cds)[colData(cds)$celltype_sub == "SZC"]
cds <- order_cells(cds, root_cells = root_cells)

# --- 4. Visualization: Pathological Evolution ---

# 4.1 Combined Trajectory Map (Subtype & Pseudotime)
p_sub <- plot_cells(cds, color_cells_by = "celltype_sub", 
                    label_cell_groups = FALSE, label_leaves = FALSE, 
                    label_branch_points = FALSE, graph_label_size = 4, 
                    cell_size = 0.5, alpha = 0.6) +
  scale_color_manual(values = advanced_colors) + 
  theme_classic() + labs(title = "Evolutionary Trajectory")

p_pt <- plot_cells(cds, color_cells_by = "pseudotime", 
                   label_cell_groups = FALSE, label_leaves = FALSE, 
                   label_branch_points = FALSE, graph_label_size = 4, 
                   cell_size = 0.5, alpha = 0.6) +
  scale_color_viridis_c(option = "magma") + 
  theme_classic() + labs(title = "Pseudotime Gradient")

combined_traj <- p_sub | p_pt
ggsave(paste0("Combined_Trajectory_", curr_date, ".png"), 
       combined_traj, width = 14, height = 6, dpi = 600)

# 4.2 Group Distribution (Density Ridge Plot: NC vs OA)
# Quantifies the "shift" of OA cells towards later stages
pt_df <- as.data.frame(colData(cds))
pt_df$pseudotime <- pseudotime(cds)

p_ridge <- ggplot(pt_df, aes(x = pseudotime, y = group, fill = group)) +
  geom_density_ridges(quantile_lines = TRUE, quantiles = 2, 
                      vline_linetype = "dashed", alpha = 0.7, scale = 1.2) +
  scale_fill_manual(values = c("NC" = "#3C5488FF", "OA" = "#E76D72")) +
  theme_classic() + labs(title = "Pathological Progression Displacement")

ggsave(paste0("Pseudotime_Ridge_", curr_date, ".png"), p_ridge, width = 6, height = 4, dpi = 600)

# --- 5. Key Driver Genes Along Pseudotime ---
# Selecting genes representing each stage of OA progression
genes_to_plot <- c("PRG4", "IRF1", "ANGPTL4", "COL10A1", "H19", "HTRA1")

p_genes <- plot_cells(cds, genes = genes_to_plot, 
                      label_cell_groups = FALSE, show_trajectory_graph = TRUE, 
                      label_roots = TRUE, cell_size = 0.8) +
  facet_wrap(~feature_label, ncol = 3) +
  scale_color_viridis_c(option = "magma") +
  theme_bw() + theme(aspect.ratio = 1)

ggsave(paste0("Pseudotime_Driver_Genes_", curr_date, ".png"), p_genes, width = 12, height = 8, dpi = 600)

# --- 6. Sync back to Seurat & Export ---
Chondrocytes_merged_filt$pseudotime <- pseudotime(cds)[Cells(Chondrocytes_merged_filt)]
qsave(Chondrocytes_merged_filt, "Chondro_Final_with_Pseudotime.qs")