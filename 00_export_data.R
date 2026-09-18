# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
library(Seurat)
library(Signac)
library(Matrix)

BASE_SC  <- "~/Documents/Coding"
OUT_BASE <- "~/Documents/Coding/BPTF_scDataset/pySCENIC/data"

cat("Loading epithelial subset...\n")
obj <- readRDS(file.path(BASE_SC, "WT2_KO3_epithelia.Rds"))

# Cell type label map (rename Mixed-lineage -> BL)
ct_map <- c("LHS"="LHS", "LASPs"="LASPs", "BMyo"="BMyo", "Mixed-lineage"="BL")
obj@meta.data$cell_type <- ct_map[as.character(Idents(obj))]
cat("Cell types:", table(obj@meta.data$cell_type), "\n")

# ── 1. RNA cells (WT2 + KO3) ─────────────────────────────────────────────────
rna_cells <- colnames(obj)[obj@meta.data$orig.ident %in% c("WT2", "KO3")]
rna_obj   <- subset(obj, cells = rna_cells)
DefaultAssay(rna_obj) <- "RNA"

cat(sprintf("\nRNA cells: %d\n", length(rna_cells)))
cat("Orig.ident:", table(rna_obj@meta.data$orig.ident), "\n")
cat("Cell types:", table(rna_obj@meta.data$cell_type), "\n")

# Export raw RNA counts (genes x cells)
rna_mat <- GetAssayData(rna_obj, assay="RNA", layer="counts")
writeMM(rna_mat, file.path(OUT_BASE, "RNA/counts.mtx"))
writeLines(rownames(rna_mat), file.path(OUT_BASE, "RNA/genes.txt"))
writeLines(colnames(rna_mat), file.path(OUT_BASE, "RNA/barcodes.txt"))

# RNA metadata
rna_meta <- rna_obj@meta.data[, c("orig.ident", "cell_type", "nCount_RNA", "nFeature_RNA")]
rna_meta$barcode    <- rownames(rna_meta)
rna_meta$condition  <- ifelse(rna_meta$orig.ident == "WT2", "WT2", "KO3")
write.csv(rna_meta, file.path(OUT_BASE, "RNA/metadata.csv"), row.names=FALSE)
cat("RNA exported:", nrow(rna_mat), "genes x", ncol(rna_mat), "cells\n")

# ── 2. ATAC cells (WT2_ATAC + KO3_ATAC) ─────────────────────────────────────
atac_cells <- colnames(obj)[obj@meta.data$orig.ident %in% c("WT2_ATAC", "KO3_ATAC")]
atac_obj   <- subset(obj, cells = atac_cells)

cat(sprintf("\nATAC cells: %d\n", length(atac_cells)))
cat("Orig.ident:", table(atac_obj@meta.data$orig.ident), "\n")
cat("Cell types:", table(atac_obj@meta.data$cell_type), "\n")

# Export peak counts (peaks x cells)
# Use binarized counts for pycisTopic (standard practice)
DefaultAssay(atac_obj) <- "peaks"
peak_mat <- GetAssayData(atac_obj, assay="peaks", layer="counts")
peak_mat_bin <- peak_mat
peak_mat_bin@x <- pmin(peak_mat_bin@x, 1)  # binarize

writeMM(peak_mat_bin, file.path(OUT_BASE, "ATAC/peak_counts_binary.mtx"))
writeMM(peak_mat,     file.path(OUT_BASE, "ATAC/peak_counts_raw.mtx"))
writeLines(rownames(peak_mat), file.path(OUT_BASE, "ATAC/peaks.txt"))
writeLines(colnames(peak_mat), file.path(OUT_BASE, "ATAC/barcodes.txt"))

# ATAC metadata
atac_meta <- atac_obj@meta.data[, intersect(c("orig.ident", "cell_type",
  "nCount_peaks", "nFeature_peaks", "predicted.id",
  "TSS.enrichment", "nucleosome_signal", "pct_reads_in_peaks"),
  colnames(atac_obj@meta.data))]
atac_meta$barcode   <- rownames(atac_meta)
atac_meta$condition <- sub("_ATAC", "", atac_meta$orig.ident)
write.csv(atac_meta, file.path(OUT_BASE, "ATAC/metadata.csv"), row.names=FALSE)

# Export peak BED coordinates (chr-start-end -> chr\tstart\tend)
# Peak IDs use hyphen separator: chr1-3119537-3120746
peaks_df <- data.frame(
  peak_id = rownames(peak_mat),
  stringsAsFactors = FALSE
)
peaks_df$chr   <- sub("-.*", "", peaks_df$peak_id)
peaks_df$start <- as.integer(sub("^[^-]+-([0-9]+)-[0-9]+$", "\\1", peaks_df$peak_id))
peaks_df$end   <- as.integer(sub("^.*-([0-9]+)$", "\\1", peaks_df$peak_id))
# Keep only standard chromosomes
peaks_df <- peaks_df[grepl("^chr([0-9]+|[XYM])$", peaks_df$chr), ]
write.table(peaks_df[, c("chr","start","end","peak_id")],
            file.path(OUT_BASE, "ATAC/peaks.bed"),
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)

cat("ATAC exported:", nrow(peak_mat_bin), "peaks x", ncol(peak_mat_bin), "cells\n")
cat("Peak BED rows (standard chrs):", nrow(peaks_df), "\n")

# ── 3. Combined metadata (for SCENIC+) ───────────────────────────────────────
meta_dir <- file.path(OUT_BASE, "metadata")
dir.create(meta_dir, showWarnings=FALSE, recursive=TRUE)

all_meta <- data.frame(
  barcode   = c(rna_meta$barcode, atac_meta$barcode),
  cell_type = c(rna_meta$cell_type, atac_meta$cell_type),
  condition = c(rna_meta$condition, atac_meta$condition),
  data_type = c(rep("RNA", nrow(rna_meta)), rep("ATAC", nrow(atac_meta))),
  stringsAsFactors = FALSE
)
write.csv(all_meta, file.path(meta_dir, "combined_metadata.csv"), row.names=FALSE)

cat("\nSummary:\n")
print(table(all_meta$data_type, all_meta$cell_type))
cat("\nDone.\n")
