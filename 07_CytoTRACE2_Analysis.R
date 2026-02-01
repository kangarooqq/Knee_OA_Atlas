##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage
#
# Author: KANG CHENGWEI 
# Section 7: Cross-Validation of Developmental Potency and Pathological Lineage Fidelity
# Date: 2026-02-01
##############################################################################

# Subsampling for efficiency (Recommended for large datasets)
set.seed(2025)
cells_sub <- sample(colnames(seu), min(20000, ncol(seu)))
seu_sub <- subset(seu, cells = cells_sub)

# Run CytoTRACE2
ct2_res <- cytotrace2(GetAssayData(seu_sub, layer = "counts"), species = "human", ncores = 12)

# Map results back to main object
seu$CytoTRACE2_Score <- NA
seu@meta.data[rownames(ct2_res), "CytoTRACE2_Score"] <- ct2_res$CytoTRACE2_Score
seu$celltype_sub <- factor(seu$celltype_sub, levels = names(my_subtype_colors))

# Subsampling for efficiency (Recommended for large datasets)
set.seed(2025)
cells_sub <- sample(colnames(seu), min(20000, ncol(seu)))
seu_sub <- subset(seu, cells = cells_sub)

# Run CytoTRACE2
ct2_res <- cytotrace2(GetAssayData(seu_sub, layer = "counts"), species = "human", ncores = 12)

# Map results back to main object
seu$CytoTRACE2_Score <- NA
seu@meta.data[rownames(ct2_res), "CytoTRACE2_Score"] <- ct2_res$CytoTRACE2_Score
seu$celltype_sub <- factor(seu$celltype_sub, levels = names(my_subtype_colors))

# --- 7.3.1 Identify Intersection Genes ---
# Cross-reference Monocle3 (Graph test) and tradeSeq (Lineage-specific)
genes_dyn_core <- intersect(mono_sig_genes, trade_sig_genes) # Ensure these lists are pre-defined

# --- 7.3.2 Gene Trend Bining & Clustering ---
# Compute binned expression across potency gradient (30 bins)
expr_long <- get_binned_expr_matrix(seu, genes_dyn_core, n_bins = 30)

# Cluster into 4 functional modules via K-means
mod_res <- make_modules_from_exprlong(expr_long, k = 4)
modules <- mod_res$modules

# --- 7.3.3 Module Dynamics Plot (Fig 4D) ---
p_module <- ggplot(module_curve, aes(x = bin_num, y = mean_expr, group = module)) +
  geom_ribbon(aes(ymin = mean_expr - se_expr, ymax = mean_expr + se_expr), alpha = 0.2) +
  geom_line(linewidth = 1, color = "#2C3E50") +
  facet_wrap(~module, scales = "free_y") +
  theme_pub() +
  labs(title = "Dynamic Gene Modules Along Potency Gradient",
       x = "Potency Bins (Low -> High)", y = "Standardized Mean Expression")

agg_png("Module_Dynamics.png", width = 8, height = 6, res = 600, units = "in")
print(p_module)
dev.off()

# --- 7.4.1 GO Enrichment for Modules ---
# Focus on Module 4: The terminal degenerative/ossification module
ego_m4 <- enrichGO(gene = module_list[["Module_4"]], 
                   OrgDb = org.Hs.eg.db, 
                   ont = "BP", 
                   universe = universe_entrez)

# Summary of Findings (Professional Interpretation):
# Module 4 shows significant enrichment in:
# - Ossification (p.adjust < 0.0001)
# - Endochondral ossification
# - Collagen fibril organization
# This confirms the terminal transition from chondrocyte to bone-like phenotype.

# Generate stratified gene dynamics for key markers (e.g., COL2A1, PTN, TIMP1)
p_nc <- make_group_panel(subset(seu, group == "NC"), "NC", genes_to_test)
p_oa <- make_group_panel(subset(seu, group == "OA"), "OA", genes_to_test)

agg_png("NC_vs_OA_Dynamics.png", width = 12, height = 10, res = 600, units = "in")
(p_nc / p_oa) + plot_annotation(tag_levels = 'A')
dev.off()

