# SCENIC+ Gene Regulatory Network Inference — BPTF KO vs WT Mammary Epithelial Cells

> AI tools were used in developing this repository — see [AI_DISCLOSURE.md](AI_DISCLOSURE.md) for details.

This repository contains the complete analysis pipeline for inferring and characterising gene regulatory networks (eRegulons) from paired single-cell RNA-seq and scATAC-seq data using [SCENIC+](https://scenicplus.readthedocs.io/).

## Biological context

**System:** Mouse mammary epithelial cells (mm10)  
**Comparison:** BPTF knockout (KO3) vs wildtype (WT2)  
**Data type:** Pseudomultiome — separate RNA and ATAC samples linked by shared cell type labels  
**Cell types:** BMyo (basal myoepithelial), BL (basal luminal / mixed-lineage), LHS (luminal hormone-sensing), LASPs (luminal alveolar secretory progenitors)

The chromatin remodeller BPTF (bromodomain PHD finger transcription factor) is a subunit of the NURF complex. This dataset asks which TF-driven regulatory circuits are gained or lost upon BPTF deletion, and identifies Zbtb16 (PLZF) as a key downstream eRegulon.

---

## Repository structure

```
├── 00_export_data.R                    # Export RNA and ATAC matrices from Seurat/Signac object
├── 00_build_consensus.py               # Build consensus ATAC peak set from MACS2 narrowPeak files
├── 00b_count_fragments.R               # Re-count fragments against consensus peaks (Signac)
├── 01_pycisTopic.py                    # LDA topic modelling of ATAC accessibility
├── 02_pycisTarget.py                   # Motif enrichment per topic (pycisTarget / cisTarget)
├── 03_SCENIC_plus.py                   # Full SCENIC+ GRN inference (R2G, TF2G, eRegulons, AUC, RSS)
├── 04_plots.py                         # Core visualisations (cisTopic, cisTarget, eRegulon, RSS)
├── 05_KO_vs_WT_eRegulon.py            # Differential eRegulon activity: KO vs WT per cell type
├── 06_differential_topics.py           # Differential topic activity: KO vs WT per cell type
├── 07_Zbtb16_manual_eRegulon.py        # Manual Zbtb16 eRegulon (DA regions + DE linked genes)
├── 08_eRegulon_topic_assignment.py     # Hypergeometric overlap: eRegulon × topic assignment
├── compute_rss.py                      # Regulon Specificity Scores (RSS) from metacell AUC
├── export_Zbtb16_R2G_accessibility.py  # Export imputed accessibility for Zbtb16 R2G regions
├── plot_cell_topic_heatmap.py          # Cell × topic z-score clustermap
├── plot_TF_topic_heatmap.py            # TF × topic NES clustermap (from pycisTarget)
├── plot_eRegulon_heatmap.py            # eRegulon AUC × cell clustermap (top 50 differential)
├── plot_eRegulon_topic_venn.R          # 4-way Venn: TFs / eRegulons shared across topics
├── plot_eRegulon_volcano.R             # Volcano: differential eRegulon activity (KO vs WT)
├── plot_diff_topic_volcano.R           # Volcano: differential topic activity (KO vs WT)
├── plot_Zbtb16_R2G_barplot.R          # Zbtb16 R2G: rho barplot + importance scatter
├── plot_Zbtb16_target_volcano.R        # Volcano: Zbtb16 R2G-linked target gene DE
├── plot_Zbtb16_targets_volcano.R       # Full-transcriptome volcano with Zbtb16 targets highlighted
├── plot_Zbtb16_locus.py               # Genome-browser locus plot for Zbtb16 (R2G + accessibility)
└── run_pipeline.py                     # Master orchestrator: runs all steps with timing and logs
```

---

## Analysis workflow

### Prerequisites — data export (`00_export_data.R`)

Reads a combined Seurat/Signac object (`WT2_KO3_epithelia.Rds`) containing four epithelial cell types from two paired experiments. Exports:

| Output | Description |
|--------|-------------|
| `data/RNA/counts.mtx`, `genes.txt`, `barcodes.txt`, `metadata.csv` | Raw RNA UMI counts + metadata |
| `data/ATAC/peak_counts_binary.mtx`, `peak_counts_raw.mtx` | Binarised and raw peak × cell matrices |
| `data/ATAC/peaks.txt`, `peaks.bed` | Peak coordinates (CellRanger peaks, 0-based BED) |
| `data/ATAC/metadata.csv` | ATAC cell metadata (cell type, condition, QC metrics) |
| `data/metadata/combined_metadata.csv` | Joint RNA + ATAC metadata for SCENIC+ |

Cell type labels are remapped: `Mixed-lineage → BL`.

---

### Step 0 — Consensus peak set

#### `00_build_consensus.py`
Builds a reproducible peak set from 8 MACS2 narrowPeak files (4 cell types × 2 conditions):

1. For each sample, centre each peak on its summit and extend ±250 bp  
2. Sort all summit-centred peaks with `bedtools sort`  
3. Merge overlapping peaks with `bedtools merge`  
4. Remove peaks overlapping the mm10 ENCODE blacklist  

Output: `data/ATAC/consensus_peaks.bed` (~120,000 peaks)

#### `00b_count_fragments.R`
Re-counts raw ATAC fragment files against the new consensus peaks using `Signac::FeatureMatrix()`:

- KO3 sample: `333HL/fragments.tsv.gz` (1,123 cells, suffix `_1`)
- WT2 sample: `811NH/fragments.tsv.gz` (1,558 cells, suffix `_2`)

Barcodes are suffix-stripped before counting, then retagged to canonical names. Outputs: `peak_counts_raw.mtx`, `peak_counts_binary.mtx`, updated `peaks.txt` / `peaks.bed`.

---

### Step 1 — cisTopic LDA (`01_pycisTopic.py`)

Topic modelling on the binarised peak × cell matrix to decompose chromatin accessibility into regulatory programs:

- Loads binary peak matrix + ATAC metadata  
- Constructs a `CistopicObject`  
- Fits 8 LDA models (5, 10, 15, 20, 25, 30, 35, 40 topics) with 150 iterations each  
- Selects the optimal model by log-likelihood elbow and coherence  
- Binarises topic–region assignments using Otsu thresholding  
- Imputes per-cell accessibility from topic weights  
- Computes UMAP and Leiden clustering on cell–topic matrix  

**Key outputs** (`output/cistopic/`):

| File | Description |
|------|-------------|
| `cistopic_obj.pkl` | Full cisTopic object (selected model, cell metadata, imputed accessibility) |
| `region_bin_topics_otsu.pkl` | Dict: Topic → DataFrame of binarised region assignments |
| `imputed_acc.pkl` | Imputed accessibility matrix (regions × cells) |
| `TF_topic_NES_matrix.csv` | TF × topic NES matrix (written by `plot_TF_topic_heatmap.py`) |

---

### Step 2 — Motif enrichment (`02_pycisTarget.py`)

Runs pycisTarget (cisTarget v2) to find enriched TF binding motifs in each topic's binarised region set:

- Database: mm10 screen v10 (`mc_v10_clust.genes_vs_motifs.rankings.feather`)  
- Thresholds: NES ≥ 3, AUC threshold = 0.005, rank threshold = 0.05  
- Runs both direct (region-level) and extended (gene-level) cisTarget  
- Saves combined enrichment results to `output/cistarget/combined_menr.pkl`

---

### Step 3 — SCENIC+ GRN inference (`03_SCENIC_plus.py`)

Builds the full gene regulatory network (GRN) in pseudomultiome mode:

1. **SCENIC+ object**: Links RNA AnnData (2,029 cells) to CistopicObject (2,681 cells) by `cell_type`  
2. **Cistromes**: Extracts direct and extended cistromes from enrichment results  
3. **Metacells**: Groups 10 cells per metacell within each cell type (for regression stability)  
4. **Region-to-gene (R2G)**: GBM regression within a ±150 kb search space around each gene's TSS; reports Spearman ρ and importance score per region–gene pair  
5. **TF-to-gene (TF2G)**: GBM regression linking TF expression to target gene expression across metacells  
6. **eRegulon building**: GSEA approach links TF2G and R2G adjacencies (ρ threshold = 0.03, 1,000 permutations)  
7. **AUC scoring**: Scores each eRegulon per cell using AUCell  
8. **RSS**: Regulon Specificity Scores computed by `compute_rss.py`  

**Key outputs** (`output/scenicplus/`):

| File | Description |
|------|-------------|
| `scplus_obj.pkl` | Full SCENIC+ object |
| `eregulons.csv` | Long table: eRegulon name, region, target gene, TF |
| `r2g_adj.csv` | Region–gene adjacencies (region, target, rho, importance, distance) |
| `cistromes_extended.pkl` | Extended TF cistromes (regions × TFs) |
| `eregulon_scores.pkl` | Dict of AUC score DataFrames per scoring mode |

---

### Step 4 — Core visualisations (`04_plots.py`)

Generates publication-quality figures for all three upstream analyses:

- **cisTopic UMAP**: Cells coloured by topic weight, cell type, and condition  
- **Cell × topic heatmap**: `plot_cell_topic_heatmap.py` — z-scored topic weights, cells sorted by cell type then condition, row dendrogram  
- **TF × topic NES heatmap**: `plot_TF_topic_heatmap.py` — top 60 TFs by NES, columns sorted by dominant cell type; exports `TF_topic_NES_matrix.csv`  
- **eRegulon heatmap**: `plot_eRegulon_heatmap.py` — top 50 differential eRegulons, cells sorted by cell type/condition  
- **RSS heatmaps and bar charts**: `compute_rss.py` — top 20 eRegulons per cell type (1 - Jensen-Shannon divergence)  
- **Venn diagrams**: `plot_eRegulon_topic_venn.R` — 4-way Venn for Topics 3, 10, 11, 19 (TFs and eRegulons shared across topics)  

---

### Step 5 — Differential eRegulon activity (`05_KO_vs_WT_eRegulon.py`)

Mann-Whitney U test on AUC scores for each eRegulon × cell type combination (KO vs WT):

- Thresholds: |log2FC| > 0.3, FDR < 0.05 (Benjamini-Hochberg per cell type)  
- Output: `output/diff_eregulon/diff_eRegulon_all_KOvWT.csv`  
- Volcano plots generated by `plot_eRegulon_volcano.R` (individual + 2×2 overview)

---

### Step 6 — Differential topic activity (`06_differential_topics.py`)

Mann-Whitney U test on cisTopic cell-level topic scores (KO vs WT per cell type):

- Annotates each topic with its top enriched TFs (from `TF_topic_NES_matrix.csv`)  
- Outputs: `output/diff_topics/diff_topics_KOvWT.csv`  
- Heatmap (topics × cell types, log2FC), 2×2 volcano per cell type, top-TF bar charts  
- R volcano plots: `plot_diff_topic_volcano.R`

---

### Step 7 — Zbtb16 manual eRegulon (`07_Zbtb16_manual_eRegulon.py`)

Zbtb16 (PLZF) has 226 extended-cistrome binding regions that are strongly differentially accessible in BPTF KO cells (BL: padj ~ 1×10⁻²⁶) but was not captured by the automated SCENIC+ pipeline. This script performs a targeted analysis:

1. **Region retrieval**: Loads Zbtb16 regions from the extended cistrome (or falls back to a ±150 kb genomic window around the Zbtb16 TSS on chr9)  
2. **Differential accessibility (DA)**: Mann-Whitney U on imputed accessibility per region per cell type (KO vs WT)  
3. **R2G linking**: Identifies R2G-linked target genes from `r2g_adj.csv`  
4. **Zbtb16 expression**: Tests Zbtb16's own expression (KO vs WT per cell type) with violin plots  
5. **Full-transcriptome DE**: Mann-Whitney U for all genes (used as background for the highlighted volcano)  
6. **Target gene DE**: Tests all R2G-linked target genes for differential expression  

**Outputs** (`output/Zbtb16/`): `Zbtb16_region_DA_KOvWT.csv`, `Zbtb16_R2G_links.csv`, `Zbtb16_target_gene_DE_KOvWT.csv`, `fullDE_allGenes_KOvWT.csv`, `Zbtb16_expression_KOvWT.csv`

Visualisations:
- `plot_Zbtb16_target_volcano.R`: Volcano of DE target genes per cell type  
- `plot_Zbtb16_targets_volcano.R`: Full-transcriptome volcano with Zbtb16 targets highlighted  
- `plot_Zbtb16_R2G_barplot.R`: Horizontal bar chart of Spearman ρ for each R2G-linked region + importance scatter  
- `plot_Zbtb16_locus.py`: Genome-browser-style locus plots (R2G summary + cell-type-specific accessibility tracks)  

---

### Step 8 — eRegulon–topic assignment (`08_eRegulon_topic_assignment.py`)

Assigns each eRegulon to one or more cisTopic topics via hypergeometric overlap testing:

- Computes the fraction of each eRegulon's regulatory regions that land in each topic's binarised region set  
- FDR < 0.05 + ≥ 10% overlap required for a significant assignment  
- Outputs: `eRegulon_topic_matrix.csv`, `eRegulon_per_topic.csv`, `TF_per_topic.csv`, `eRegulon_TF_per_topic.csv`  
- Used by `plot_eRegulon_topic_venn.R` for 4-way Venn diagrams  

---

### Master orchestrator (`run_pipeline.py`)

Runs all 10 steps in sequence with per-step timing and live progress monitoring:

```bash
# Full run from scratch
conda run -n scenicplus python run_pipeline.py

# Resume from step 5 (e.g. after fixing eRegulon thresholds)
conda run -n scenicplus python run_pipeline.py --resume-from 5

# Dry run (print commands only)
conda run -n scenicplus python run_pipeline.py --dry-run
```

Background threads monitor model completion for long steps (cisTopic LDA: ~3 h; cisTarget: ~2 h). Logs are written to `logs/step{N}_*.log`.

---

## Input files

| File | Step | Description |
|------|------|-------------|
| `WT2_KO3_epithelia.Rds` | `00_export_data.R` | Combined Seurat/Signac object (RNA + ATAC, 4 cell types) |
| `data/ATAC_bam_files/333HL/fragments.tsv.gz` | `00b_count_fragments.R` | KO3 ATAC fragment file |
| `data/ATAC_bam_files/811NH/fragments.tsv.gz` | `00b_count_fragments.R` | WT2 ATAC fragment file |
| MACS2 `*_peaks.narrowPeak` files (×8) | `00_build_consensus.py` | Per-sample peak calls |
| mm10 blacklist BED | `00_build_consensus.py` | ENCODE mm10 blacklist regions |
| mm10 screen v10 database (`.feather`) | `02_pycisTarget.py` | Motif rankings database |
| mm10 GENCODE vM25 GTF | `03_SCENIC_plus.py` | Gene coordinates for R2G search space |

---

## Output directory structure

```
output/
├── cistopic/
│   ├── cistopic_obj.pkl
│   ├── region_bin_topics_otsu.pkl
│   ├── imputed_acc.pkl
│   └── TF_topic_NES_matrix.csv
├── cistarget/
│   └── combined_menr.pkl
├── scenicplus/
│   ├── scplus_obj.pkl
│   ├── eregulons.csv
│   ├── r2g_adj.csv
│   ├── cistromes_extended.pkl
│   └── eregulon_scores.pkl
├── diff_eregulon/
│   ├── diff_eRegulon_all_KOvWT.csv
│   └── cell_eregulon_scores.pkl
├── diff_topics/
│   ├── diff_topics_KOvWT.csv
│   ├── eRegulon_per_topic.csv
│   ├── eRegulon_topic_matrix.csv
│   ├── TF_per_topic.csv
│   └── eRegulon_TF_per_topic.csv
└── Zbtb16/
    ├── Zbtb16_region_DA_KOvWT.csv
    ├── Zbtb16_R2G_links.csv
    ├── Zbtb16_R2G_region_accessibility_by_group.csv
    ├── Zbtb16_target_gene_DE_KOvWT.csv
    ├── Zbtb16_expression_KOvWT.csv
    └── fullDE_allGenes_KOvWT.csv
figures/
├── cistopic/                           # cisTopic UMAP, heatmaps, TF-topic NES heatmap
│   └── KO_vs_WT/                       # Differential topic volcanos, TF bar charts
├── cistarget/                          # pycisTarget motif heatmaps
├── scenicplus/
│   ├── rss/                            # RSS heatmaps and per-cell-type bar charts
│   ├── KO_vs_WT/volcanos/             # eRegulon volcano plots
│   ├── topic_venn_TFs.pdf             # 4-way TF Venn
│   └── topic_venn_eRegulons.pdf       # 4-way eRegulon Venn
└── Zbtb16/
    ├── Zbtb16_R2G_locus.pdf           # R2G locus: importance + rho colourscale
    ├── Zbtb16_R2G_locus_accessibility.pdf # Locus: accessibility tracks (4 cell types × KO/WT)
    ├── Zbtb16_R2G_rho_barplot.pdf     # ρ barplot for all 67 regions
    ├── Zbtb16_expression_violin.pdf   # Zbtb16 expression violin (KO vs WT × cell type)
    ├── Zbtb16_DA_regions_2x2.pdf      # DA region volcano (2×2 by cell type)
    ├── Zbtb16_target_volcano_2x2.pdf  # DE target gene volcano
    └── Zbtb16_targets_volcano_2x2.pdf # Full-transcriptome volcano (targets highlighted)
```

---

## Dependencies

### Python (conda environment `scenicplus`)

```
scenicplus >= 1.0
pycisTopic >= 1.0
pycisTarget >= 1.0
scanpy
anndata
leidenalg
scikit-learn
scipy
statsmodels
seaborn
matplotlib
networkx
adjustText          # optional (label repulsion in volcano plots)
dill
```

### R packages

```r
library(Seurat)           # v4 (data export)
library(Signac)           # fragment counting
library(GenomicRanges)
library(Matrix)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(ggVennDiagram)    # topic Venn diagrams
library(dplyr)
```

### Command-line tools

- `bedtools` (sort, merge) — Step 0  
- `samtools` — for fragment file indexing if needed  

---

## Key parameters

| Parameter | Value | Script | Notes |
|-----------|-------|--------|-------|
| Peak summit extension | ±250 bp | `00_build_consensus.py` | Standard for scATAC |
| LDA topic range | 5–40, step 5 | `01_pycisTopic.py` | 8 models fitted |
| LDA iterations | 150 | `01_pycisTopic.py` | |
| Binarisation | Otsu threshold | `01_pycisTopic.py` | Per-topic |
| cisTarget NES threshold | ≥ 3 | `02_pycisTarget.py` | |
| cisTarget AUC threshold | 0.005 | `02_pycisTarget.py` | |
| R2G search space | ±150 kb of TSS | `03_SCENIC_plus.py` | |
| Metacell size | 10 cells | `03_SCENIC_plus.py` | Per cell type |
| eRegulon ρ threshold | 0.03 | `03_SCENIC_plus.py` | |
| GSEA permutations | 1,000 | `03_SCENIC_plus.py` | |
| Differential test | Mann-Whitney U | `05`, `06`, `07` | |
| FDR method | Benjamini-Hochberg | all diff. steps | Per cell type |
| Diff. threshold | \|log2FC\| > 0.3, FDR < 0.05 | `05`, `06` | |
| eRegulon-topic overlap | FDR < 0.05, overlap ≥ 10% | `08` | Hypergeometric |

---

## Citation

If you use this pipeline, please cite:

- **SCENIC+**: Bravo González-Blas C, *et al.* SCENIC+: single-cell multiomic inference of enhancers and gene regulatory networks. *Nature Methods* 2023. https://doi.org/10.1038/s41592-023-01938-4  
- **pycisTopic**: Bravo González-Blas C, *et al.* cisTopic: cis-regulatory topic modelling on single-cell ATAC-seq data. *Nature Methods* 2019. https://doi.org/10.1038/s41592-019-0367-1  
- **pycisTarget** / **cisTarget**: Imrichová H, *et al.* i-cisTarget: an integrative genomics method for the prediction of regulatory features and cis-regulatory modules. *Nucleic Acids Research* 2015.
