##############################################################################
# Study: A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape 
#        of Human Osteoarthritic Cartilage

# Author: KANG CHENGWEI 
# Section 8: Gene Regulatory Network (SCENIC) & Hierarchical Mechanisms
# Date: 2026-02-01
##############################################################################
# 8.0 Header & Global Environment

library(SCENIC)
library(Seurat)
library(tidyverse)
library(AUCell)
library(ComplexHeatmap)
library(circlize)
library(ggrepel)
library(ggraph)
library(tidygraph)
library(qs)
library(BiocParallel)

register(MulticoreParam(workers = 7))
set.seed(2025)
curr_date <- format(Sys.Date(), "%Y%m%d")

# Synchronized Subtype Colors
my_subtype_colors <- c(
  "SZC"="#4D9DE0", "HomC"="#F26D5E", "CPC"="#9E7BB5", "EC"="#F7C53C", 
  "RegC"="#D94B5E", "MetC"="#45B29D", "LncC"="#A9C96D", "PreHTC"="#F2A9B1", 
  "ProC"="#EE9E9A", "HTC"="#F2D54E", "DegC"="#5F5B8D"
)

# 8.1 SCENIC Pipeline Execution (High-Performance Implementation)
# We use GENIE3 for initial inference and RcisTarget for motif enrichment, ensuring data is cleaned of non-matching database entries.
# 1.1 Downsampling & Setup
Chondro_small <- subset(seu, downsample = 500) # seu is the main object
exprMat <- as.matrix(GetAssayData(Chondro_small, assay = "RNA", layer = "counts"))

# 1.2 Database & TF Initialization
mydbs <- c("10kb" = "databases/hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather",
           "500bp" = "databases/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather")

# 1.3 GENIE3 Inference (Weight Matrix Calculation)
weightMatrix <- GENIE3(exprMat, regulators = inputTFs, nCores = 15)
qsave(weightMatrix, "1.3_GENIE3_weightMatrix.qs")

# 1.4 Motif Validation & Regulon Extraction
# Cleaning logic: Remove suffixes and filter by database white-list
tfModules_clean <- lapply(tfModules, function(x) unique(gsub("\\..*", "", as.character(x))))
tfModules_filtered <- lapply(tfModules_clean, function(gs) intersect(gs, genes_in_db))
tfModules_filtered <- tfModules_filtered[lengths(tfModules_filtered) >= 20]

motifEnrichment <- cisTarget(tfModules_filtered, motifRankings, 
                             motifAnnot = motifAnnotations_hgnc_v9, nesThreshold = 3)
qsave(motifEnrichment, "2.1_motifs_Enrichment.qs")

# 8.2 Figure 5: Master Regulators & Dynamic Activity Relay
# This figure visualizes the "handover" of control from homeostatic factors (SOX9) to pathological drivers (LEF1/RUNX2).
# --- RSS Ranking (Pinpointing DegC Drivers) ---
rss <- calcRSS(AUC = getAUC(regulonAUC), cellAnnotation = Chondro_small$celltype_sub)
rss_df <- data.frame(regulon = rownames(rss), rss_score = rss[, "DegC"]) %>% 
  arrange(desc(rss_score)) %>% mutate(rank = 1:n())

p5a <- ggplot(rss_df, aes(x = rank, y = rss_score)) +
  geom_point(aes(color = rss_score), size = 1.5) +
  geom_text_repel(data = head(rss_df, 15), aes(label = regulon), fontface = "bold.italic") +
  scale_color_gradient(low = "grey80", high = "#E64B35FF") + theme_classic() +
  labs(title = "Regulon Specificity: DegC", x = "TF Rank", y = "RSS Score")

# --- 5C: Transcription Factor Relay (Waterfall Heatmap) ---
# Smoothing AUC activity along pseudotime to show continuous progression
target_tfs <- c("SOX9 (+)", "SOX5 (+)", "LEF1 (+)", "RUNX2 (+)", "MEF2C (+)", "HOXD11 (+)")
auc_smooth <- t(apply(auc_pt[target_tfs, ], 1, function(x) stats::filter(x, rep(1/50, 50), sides=2)))
auc_scaled <- t(apply(auc_smooth, 1, scale))

p5c <- Heatmap(auc_scaled[, ncol(auc_scaled):1], 
               name = "Relative Activity", 
               col = colorRamp2(c(-2, 0, 2), c("#3C5488FF", "white", "#E64B35FF")),
               cluster_columns = FALSE, column_title = "TF Relay: SZC ➔ RegC ➔ CPC ➔ DegC")

# 8.3 Hierarchical Mechanism & Control Network
# This represents the ultimate mechanistic finding of the study: a 3-tier regulatory cascade.
# --- Mechanistic Hierarchy Network ---
edge_list <- data.frame(
  from = c("LEF1", "RUNX2", "RUNX2", "RUNX2", "MEF2C", "MEF2C"),
  to   = c("RUNX2", "MEF2C", "MMP13", "COL10A1", "MMP13", "ADAMTS5")
)

node_info <- data.frame(name = unique(c(edge_list$from, edge_list$to))) %>%
  mutate(tier = case_when(name == "LEF1" ~ "Trigger", 
                          name %in% c("RUNX2", "MEF2C") ~ "Executor", 
                          TRUE ~ "Marker"),
         cat  = case_when(tier != "Marker" ~ "Transcription Factor", 
                          name %in% c("MMP13", "ADAMTS5") ~ "Catabolic Enzyme", 
                          TRUE ~ "Pathological Matrix"))

p6 <- ggraph(as_tbl_graph(edge_list) %>% left_join(node_info), layout = 'sugiyama') +
  geom_edge_diagonal(aes(alpha = after_stat(index)), 
                     arrow = arrow(length = unit(4, 'mm'), type = 'closed'), color = "grey60") +
  geom_node_point(aes(color = cat), size = 12) +
  geom_node_text(aes(label = name), repel = TRUE, fontface = "bold.italic", size = 5) +
  scale_color_manual(values = c("Transcription Factor"="#E76D72", 
                                "Catabolic Enzyme"="#3C5488FF", 
                                "Pathological Matrix"="#00A087FF")) +
  theme_void() + labs(title = "Hierarchical Control of Chondrocyte Degeneration")


