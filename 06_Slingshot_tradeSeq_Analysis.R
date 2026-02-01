##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage
#
# Author: KANG CHENGWEI 
# Part 6: Slingshot Trajectory & tradeSeq Dynamic Driver Analysis
# Date: 2026-02-01
##############################################################################

# --- 1.1 Environment Setup & Object Conversion ---
library(slingshot)
library(SingleCellExperiment)
library(ggplot2)
library(ggridges)

# Convert Seurat object to SingleCellExperiment
sce <- as.SingleCellExperiment(Chondrocytes_merged_filt, assay = "RNA")
colData(sce)$celltype_sub <- factor(Chondrocytes_merged_filt$celltype_sub)

# Run Slingshot: Setting SZC (Surface Zone Chondrocytes) as the starting point
sce <- slingshot(sce, 
                 clusterLabels = 'celltype_sub', 
                 reducedDim = 'UMAP', 
                 start.clus = 'SZC')

# --- 1.2 Highlight Lineage 3 on UMAP (Figure 4A) ---
df_umap <- as.data.frame(reducedDims(sce)$UMAP)
colnames(df_umap) <- c("UMAP_1", "UMAP_2")
df_umap$Subtype <- sce$celltype_sub

curves <- slingCurves(sce)
p_traj <- ggplot(df_umap, aes(x = UMAP_1, y = UMAP_2, color = Subtype)) +
  geom_point(size = 0.1, alpha = 0.3) +
  scale_color_manual(values = my_subtype_colors) +
  theme_classic() + 
  Seurat::NoAxes() +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 1)))

# Loop through curves: Highlight Lineage 3 (Red/Bold), fade others (Grey)
for (i in seq_along(curves)) {
  curve_coords <- data.frame(curves[[i]]$s[curves[[i]]$ord, ])
  colnames(curve_coords) <- c("UMAP_1", "UMAP_2")
  
  # Note: Ensure index '3' matches your Lineage 3 output
  is_L3 <- (i == 3) 
  p_traj <- p_traj + geom_path(data = curve_coords, 
                               aes(x = UMAP_1, y = UMAP_2), 
                               color = if(is_L3) "#E64B35FF" else "grey80", 
                               linewidth = if(is_L3) 1.2 else 0.4,
                               alpha = if(is_L3) 1 else 0.4, 
                               inherit.aes = FALSE,
                               arrow = arrow(length = unit(if(is_L3) 0.25 else 0.1, "cm"), type = "closed"))
}

p_traj <- p_traj + annotate("text", 
                            x = mean(range(df_umap$UMAP_1)), 
                            y = min(df_umap$UMAP_2) - 1,
                            label = "Highlight: Lineage 3 (SZC -> RegC -> CPC -> DegC)", 
                            color = "#E64B35FF", fontface = "bold", size = 3.5)

ggsave("Slingshot_UMAP_L3_Highlighted.png", p_traj, width = 6, height = 4.5, dpi = 600)

# --- 1.3 Pseudotime Ridge Plot (Figure 4B) ---
# Define biological progression order for Y-axis
target_order <- c("SZC", "RegC", "HTC", "MetC", "PreHTC", "HomC", "ProC", "LncC", "DegC", "CPC", "EC")
meta_df <- Chondrocytes_merged_filt@meta.data %>% filter(!is.na(Slingshot_Pseudotime))
meta_df$celltype_sub <- factor(meta_df$celltype_sub, levels = rev(target_order))

p_ridges <- ggplot(meta_df, aes(x = Slingshot_Pseudotime, y = celltype_sub, fill = celltype_sub)) +
  geom_density_ridges(alpha = 0.8, scale = 1.6, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = my_subtype_colors) +
  theme_ridges() + 
  labs(title = "Chondrocyte Pathological Progression",
       x = "Slingshot Pseudotime", y = "Cell Subtypes")

ggsave("Slingshot_Ridges.png", p_ridges, width = 8, height = 9, dpi = 600)

# --- 2.1 fitGAM Model Fitting (Lineage 3 Specific) ---
library(tradeSeq)
library(BiocParallel)
BPPARAM <- MulticoreParam(workers = 7)

# Filtering: Keep only cells belonging to Lineage 3 for downstream tradeSeq
valid_cells_mask <- !is.na(slingPseudotime(sce)[cells_to_fit, 3])
final_counts <- counts[, valid_cells_mask]
final_pseudotime <- slingPseudotime(sce)[cells_to_fit, 3, drop = FALSE][valid_cells_mask, , drop = FALSE]
final_weights <- slingCurveWeights(sce)[cells_to_fit, 3, drop = FALSE][valid_cells_mask, , drop = FALSE]

sce_L3 <- fitGAM(counts = final_counts, 
                 pseudotime = final_pseudotime, 
                 cellWeights = final_weights, 
                 nknots = 6, parallel = TRUE, BPPARAM = BPPARAM)

# --- 2.2 Gene Relay Heatmap: Waterfall Effect ---
library(ComplexHeatmap)
library(circlize)

yhat_matrix <- predictSmooth(sce_L3, gene = plot_genes_final, nPoints = 100) %>%
  tidyr::pivot_wider(names_from = time, values_from = yhat) %>% 
  tibble::column_to_rownames("gene") %>% 
  as.matrix()

yhat_scaled <- t(apply(yhat_matrix, 1, scale))

# Directional Alignment: Ensure PRG4 (health marker) peaks at the start (Early Phase)
if (which.max(yhat_scaled["PRG4", ]) > 50) { 
  yhat_scaled <- yhat_scaled[, ncol(yhat_scaled):1] 
}

# Order genes by peak expression time to create the waterfall effect
peak_time <- apply(yhat_scaled, 1, which.max)
yhat_ordered <- yhat_scaled[order(peak_time), ]

pdf("Gene_Relay_Waterfall.pdf", width = 8, height = 10)
Heatmap(yhat_ordered, name = "Z-score", 
        cluster_columns = FALSE, cluster_rows = FALSE,
        col = colorRamp2(c(-2, 0, 2), c("#3C5488FF", "white", "#BD0026")),
        column_title = "Molecular Relay: Healthy (SZC) ➔ Inflammatory (RegC) ➔ Degenerative (DegC)",
        row_names_gp = gpar(fontsize = 8, fontface = "italic"))
dev.off()

# --- 2.3 Dynamic Pattern Summary: Dot Plot (Figure 4F) ---
p_dotplot <- ggplot(plot_data, aes(x = reorder(gene, waldStat), y = pattern_type)) +
  geom_point(aes(size = waldStat, color = pattern_type, alpha = neg_log10p)) +
  facet_grid(pattern_type ~ ., scales = "free", space = "free") +
  scale_color_manual(values = c("Monotonic Decrease"="#3171A5", 
                                "Pulse/Dynamic"="#F19D38", 
                                "Monotonic Increase"="#D1352B")) +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(title = "Summary of Dynamic Driver Genes (Lineage 3)",
       x = "Genes (Ordered by Wald Statistic)", y = "Expression Pattern")

ggsave("Gene_Pattern_Dotplot.png", p_dotplot, width = 10, height = 6, dpi = 600)

# --- 3.1 Cross-Correlation Lag Calculation ---
get_lag <- function(geneA, geneB, data) {
  tsA <- as.numeric(scale(data %>% filter(gene == geneA) %>% arrange(time) %>% pull(yhat)))
  tsB <- as.numeric(scale(data %>% filter(gene == geneB) %>% arrange(time) %>% pull(yhat)))
  res_ccf <- ccf(tsA, tsB, lag.max = 50, plot = FALSE)
  idx <- which.max(abs(res_ccf$acf))
  return(data.frame(from = geneA, to = geneB, lag = res_ccf$lag[idx], cor = res_ccf$acf[idx]))
}

# --- 3.2 Causal Network Visualization (Figure 5D) ---
library(ggraph)
library(tidygraph)

graph_obj <- as_tbl_graph(causal_chain_fixed)

p_causal <- ggraph(graph_obj, layout = 'linear') + 
  geom_edge_arc(aes(edge_colour = reg_type, edge_alpha = strength, edge_width = lead_time),
                strength = 0.5, 
                arrow = arrow(length = unit(3, 'mm'), type = "closed"), 
                end_cap = circle(8, 'mm')) +
  geom_node_point(size = 12, color = "#2C3E50") +
  geom_node_text(aes(label = name), nudge_y = 0.5, fontface = "bold", size = 4) +
  scale_edge_color_manual(values = c("Activation"="#3171A5", "Inhibition"="#D1352B"), 
                          name = "Regulation Mode") +
  theme_void() +
  labs(title = "Temporal Causal Cascades in Lineage 3",
       subtitle = "Arrows: Driver ➔ Responder | Red: Inhibition | Blue: Activation")

ggsave("Causal_Network.png", p_causal, width = 12, height = 6, dpi = 600)

# --- 4.1 Visual Calibration (Scaling to 95th Percentile) ---
smooth_data_scaled <- smooth_data %>%
  group_by(Gene) %>%
  mutate(
    # Get 95th percentile of raw expression to prevent curve "floating"
    ref_95 = quantile(raw_exp$RawExp[raw_exp$Gene == unique(Gene)], 0.95, na.rm = TRUE),
    # Rescale smooth curve to the raw data range
    SmoothExp_Scaled = (SmoothExp - min(SmoothExp)) / (max(SmoothExp) - min(SmoothExp)) * ref_95
  ) %>% 
  ungroup()

# --- 4.2 Multi-panel Trend Plot ---
p_trends <- ggplot() +
  # Background Raw Data
  geom_point(data = raw_exp, aes(x = L3_Pseudotime, y = RawExp, color = celltype_sub), 
             alpha = 0.1, size = 0.5) +
  # Calibrated Smooth Line
  geom_line(data = smooth_data_scaled, aes(x = Pseudotime, y = SmoothExp_Scaled), 
            color = "white", linewidth = 1.8) + 
  geom_line(data = smooth_data_scaled, aes(x = Pseudotime, y = SmoothExp_Scaled), 
            color = "#1F4E79", linewidth = 1.0) + 
  facet_wrap(~Gene, scales = "free_y", ncol = 4) +
  scale_color_manual(values = my_subtype_colors) + 
  theme_classic() +
  labs(title = "Lineage-Specific Driver Dynamics (Calibrated)",
       x = "Pathological Progression (SZC ➔ DegC)", y = "Relative Expression")

ggsave("Calibrated_Trends.png", p_trends, width = 13, height = 8, dpi = 600)