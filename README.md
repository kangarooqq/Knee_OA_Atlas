## Knee_OA_Atlas

This repository contains the complete computational pipeline and source code for the study:

**“A High-Resolution Time-Resolved Single-Cell Transcriptomic Landscape of Human Osteoarthritic Cartilage”**

The project provides a standardized, fully reproducible workflow for constructing a pseudotime-resolved single-cell atlas of human knee articular cartilage and for decoding the transcriptional and regulatory dynamics underlying chondrocyte degeneration.

---

## Project Overview

This project presents an end-to-end analytical framework for analyzing **90,387 high-quality single cells** derived from **8 independent human knee cartilage samples** (4 osteoarthritis and 4 healthy controls), including **75,865 chondrocytes** as the core population.

Rather than focusing on static clustering alone, the pipeline emphasizes:

* Continuous pseudotemporal modeling of chondrocyte degeneration
* Cross-algorithm validation of trajectory directionality
* Integration of gene expression dynamics with gene regulatory networks (GRNs)

The resulting atlas serves as a **reference dataset and benchmarking resource** for osteoarthritis research and single-cell computational method development.

---

## Analysis Pipeline (8-Stage Workflow)

### 1. Pre-processing & Quality Control (QC)

**Technical focus:**
Standardized filtering of gene counts, UMI counts, mitochondrial content, and sample-wise doublet detection across all 8 datasets.

**Biological rationale:**
Removal of low-quality or stressed cells to ensure that inferred pathological signals reflect true biological variation rather than technical noise.

---

### 2. Data Integration & Batch Correction

**Technical focus:**
Harmony-based batch correction (with RPCA-assisted preprocessing) to integrate samples from multiple donors while preserving biological structure.

**Biological rationale:**
Identification of conserved cellular states shared across individuals, enabling construction of a cohort-level cartilage atlas.

---

### 3. Chondrocyte Subtype Annotation

**Technical focus:**
Unsupervised clustering followed by marker-based and literature-guided annotation of 11 refined chondrocyte subpopulations.

**Biological rationale:**
Reconstruction of the cellular continuum from Superficial Zone Chondrocytes (SZC) through homeostatic, stress-responsive, and proliferative states to terminal Degenerative Chondrocytes (DegC).

---

### 4. Differential Expression Analysis (DGE)

**Technical focus:**
Identification of subtype-specific marker genes and dynamic differentially expressed genes along the degenerative trajectory.

**Biological rationale:**
Definition of molecular signatures characterizing distinct stages of cartilage homeostasis, compensation, and degeneration.

---

### 5. Functional Enrichment Analysis 

**Technical focus:**
Pathway-level enrichment analysis of dynamic gene modules.

**Biological rationale:**
Characterization of the functional transition from extracellular matrix (ECM) synthesis and maintenance toward catabolic remodeling and mineralization.

---

### 6. Cell–Cell Communication Analysis

**Technical focus:**
Inference of ligand–receptor interactions with a focus on WNT and TGF-β signaling pathways.

**Biological rationale:**
Assessment of how extracellular cues and intercellular signaling contribute to chondrocyte fate transitions in osteoarthritis.

---

### 7. Trajectory Inference & Developmental Potency

**Technical focus:**
Integration of CytoTRACE2 developmental potency scoring with Slingshot and Monocle3 pseudotime inference.

**Biological rationale:**
Objective rooting and validation of the degenerative trajectory from high-potency SZCs to terminal DegCs, minimizing algorithm-dependent bias.

---

### 8. Gene Regulatory Network Inference (SCENIC)

**Technical focus:**
Reconstruction of transcription factor–target gene networks and regulon activity dynamics.

**Biological rationale:**
Identification of a hierarchical pathological regulatory cascade, highlighting the transition from homeostatic to degenerative control programs.

---

## Representative Findings (Example Use Cases)

> *Note: These analyses are provided as demonstrations of dataset utility rather than claims of causality.*

### 1. Transcriptional “Pathological Relay”

Along the pseudotime axis, homeostatic regulons (e.g., **SOX9 / SOX5**) progressively decline, while degenerative drivers (e.g., **LEF1 / RUNX2**) become dominant.

### 2. Hierarchical Regulatory Structure

A three-tier regulatory architecture emerges along the degenerative axis:

* **Upstream trigger:** LEF1 (Wnt-associated signaling)
* **Intermediate executors:** RUNX2, MEF2C
* **Terminal effectors:** MMP13, ADAMTS5

---

## Usage Instructions

### Computational Environment

* **Language:** R ≥ 4.4
* **Recommended OS:** Linux / WSL (for memory efficiency)
* **Core packages:**
  Seurat v5, Harmony, Monocle3, Slingshot, CytoTRACE2, SCENIC, ComplexHeatmap, Nebulosa

### Hardware Recommendations

* **Minimum RAM:** 64 GB (subset analyses)
* **Recommended RAM:** ≥ 128 GB (full dataset, especially SCENIC)

---

## Execution Flow

1. **Quality Control & Integration**
   Run `Section_01_QC.R` → `Section_02_Integration.R` to generate the integrated Seurat object.

2. **Trajectory & Potency Analysis**
   Run `Section_07_Trajectory_Potency.R` to compute developmental potency and pseudotime.

3. **Regulatory Network Inference**
   Run `Section_08_SCENIC.R`
   ⚠️ *Note: Requires hg38 RcisTarget databases and substantial memory resources.*

---

## Expected Outputs

* **Integrated Seurat objects:**
  `/data/processed_objects/` (`.qs` or `.rds` format)

* **Pseudotime and potency annotations:**
  Stored in Seurat `meta.data` (e.g., `pseudotime_L3`, `CytoTRACE2_score`)

* **SCENIC regulon activity matrices:**
  `.loom` and `.csv` formats for downstream reuse

---

## Contact

For questions, issues, or reuse inquiries, please open an issue or contact the corresponding authors listed in the manuscript.

