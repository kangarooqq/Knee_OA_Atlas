##############################################################################
# Study: Chondrocyte Evolutionary Trajectory and Functional Enrichment
#
# Author: KANG CHENGWEI
# Part 4: Integrated Cluster Visualization (Line plots + Heatmap + GO)
# Methodology: ClusterGVis (Standardized Pipeline)
# Date: 2026-02-01
##############################################################################

# --- 1. Environment Setup ---
library(tidyverse)
library(Seurat)
library(ClusterGVis)
library(org.Hs.eg.db)
library(RColorBrewer)
library(patchwork)

set.seed(2025)
curr_date <- format(Sys.Date(), "%Y%m%d")

# --- 2. Identity Assignment & Reordering ---
# Define the biological/pathological progression order
# PreHC (Progenitor-like) -> ... -> MSC (Hypertrophic/Degenerative)
celltype_order <- c("SZC", "CPC", "EC", "HomC", "RegC", "InfC", "MetC", "DegC", "PreHTC", "ProC", "HTC", "LncC")

# Safety check for metadata
stopifnot("celltype_sub" %in% colnames(chondro_sub@meta.data))
chondro_sub$celltype_sub <- factor(chondro_sub$celltype_sub, levels = celltype_order)
Idents(chondro_sub) <- "celltype_sub"

# --- 3. Marker Discovery & Data Preparation ---
# Calculate cluster-specific markers for heatmap input
markers.all <- FindAllMarkers(chondro_sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1)

# Preparation for ClusterGVis (calculates average expression per cluster)
st.data <- prepareDataFromscRNA(
  object = chondro_sub,
  diffData = markers.all,
  showAverage = TRUE
)

# --- 4. Functional Enrichment (GO-BP) ---
# Running GO enrichment for each gene cluster
enrich <- enrichCluster(
  object = st.data,
  OrgDb = "org.Hs.eg.db",
  type = "BP",
  organism = "hsa",
  pvalueCutoff = 0.05,
  topn = 5,
  seed = 2025
)

# --- 5. Marker Gene Selection (Professional Selection) ---
# Manual selection of canonical markers for left-side labeling
# Focusing on OA-relevant genes: Matrix, Inflammatory, and Degeneration
markGenes <- c(
  "PRG4", "CILP", "MSMP",          # RegC/Surface markers
  "COL2A1", "ACAN", "SOX9",        # Cartilage Matrix
  "COL1A1", "COL3A1", "THY1",      # Fibrosis/Matrix Remodeling
  "MMP13", "COL10A1", "RUNX2",     # Hypertrophy/Mineralization
  "MT3", "MT1E", "HMOX1",          # Stress/Inflammation
  "IL6", "CXCL8", "GREM1",         # ARC/Inflammatory signaling
  "CD74", "HLA-DRA"                # Antigen Presentation
)

# Keep only those genes that are present in our marker list to avoid plotting errors
markGenes <- intersect(markGenes, unique(markers.all$gene))

# --- 6. Aesthetic Configuration (Color Alignment) ---
# Subtype Colors
ct_levels <- levels(Idents(chondro_sub))
n_clusters <- length(ct_levels)
ct.cols <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(n_clusters),
  ct_levels
)

# Column Entity Colors (Ensuring 100% alignment with heatmap columns)
col_entities <- if (!is.null(st.data$sample.info)) unique(st.data$sample.info$sample) else ct_levels
sample.cols <- ct.cols[match(col_entities, names(ct.cols))]

# GO Enrichment Colors
topn_go <- 5
go.cols <- rep(unname(ct.cols), each = topn_go)

# --- 7. Final Integrated Visualization ---
# 
pdf(paste0("Integrated_Heatmap_GO_", curr_date, ".pdf"), width = 18, height = 12)
visCluster(
  object = st.data,
  plot.type = "both",
  ctAnno.col   = ct.cols,      # Subtype annotation colors
  sample.col   = sample.cols,  # Heatmap column colors
  go.col       = go.cols,      # GO bar colors
  ht.col.list  = list(
    col_range  = seq(-2, 2, length.out = 100),
    col_color  = colorRampPalette(c("#4575B4", "white", "#D73027"))(100) # Science style (Blue-Red)
  ),
  column_names_rot = 45,
  show_row_dend    = FALSE,
  add.mline        = TRUE,     # Add average expression line per cluster
  markGenes        = markGenes,
  markGenes.side   = "left",
  annoTerm.data    = enrich,
  line.side        = "left",
  cluster.order    = seq_along(ct_levels),
  add.bar          = FALSE
)
dev.off()