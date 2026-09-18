#!/usr/bin/env Rscript
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
# 00b_count_fragments.R
# Count ATAC fragments against the new consensus peaks using Signac FeatureMatrix.
# 333HL = KO3 (1123 cells, suffix _1), 811NH = WT2 (1558 cells, suffix _2)
# Output: peak_counts_raw.mtx, peak_counts_binary.mtx (overwrites old CellRanger peaks)

suppressPackageStartupMessages({
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
})

BASE     <- "~/Documents/Coding/BPTF_scDataset"
SCENIC   <- file.path(BASE, "pySCENIC")
ATACdir  <- file.path(SCENIC, "data/ATAC")
FRAG_KO  <- file.path(BASE, "data/ATAC_bam_files/333HL/fragments.tsv.gz")
FRAG_WT  <- file.path(BASE, "data/ATAC_bam_files/811NH/fragments.tsv.gz")

cat("=== 00b_count_fragments.R ===\n")

# ── Load consensus peaks ───────────────────────────────────────────────────────
cat("Loading consensus peaks…\n")
peaks_bed <- read.table(file.path(ATACdir, "consensus_peaks.bed"),
                        header=FALSE, sep="\t",
                        col.names=c("chr","start","end","name"))
# BED is 0-based half-open → GRanges needs 1-based closed
peaks_gr <- GRanges(
  seqnames = peaks_bed$chr,
  ranges   = IRanges(start = peaks_bed$start + 1L, end = peaks_bed$end)
)
cat(sprintf("  %d consensus peaks\n", length(peaks_gr)))

# ── Load cell metadata (to get canonical barcodes per condition) ───────────────
cat("Loading cell metadata…\n")
meta <- read.csv(file.path(ATACdir, "metadata.csv"), stringsAsFactors=FALSE)
cat(sprintf("  %d cells total\n", nrow(meta)))

ko_meta <- meta[meta$condition == "KO3", ]
wt_meta <- meta[meta$condition == "WT2", ]
cat(sprintf("  KO3: %d cells  |  WT2: %d cells\n", nrow(ko_meta), nrow(wt_meta)))

# Strip sample suffix from barcode to get the raw barcode in the fragment file
# KO3 barcodes: BARCODE-1_1  →  BARCODE-1
# WT2 barcodes: BARCODE-1_2  →  BARCODE-1
ko_raw <- sub("_1$", "", ko_meta$barcode)
wt_raw <- sub("_2$", "", wt_meta$barcode)

# ── Count KO3 (333HL) ──────────────────────────────────────────────────────────
cat("\nCounting KO3 fragments (333HL)…\n")
frag_ko <- CreateFragmentObject(FRAG_KO, cells=ko_raw, verbose=FALSE)
mat_ko  <- FeatureMatrix(
  fragments = frag_ko,
  features  = peaks_gr,
  cells     = ko_raw,
  verbose   = TRUE
)
# Restore tagged barcodes as column names
colnames(mat_ko) <- ko_meta$barcode[match(colnames(mat_ko), ko_raw)]
cat(sprintf("  KO3 matrix: %d peaks × %d cells\n", nrow(mat_ko), ncol(mat_ko)))

# ── Count WT2 (811NH) ──────────────────────────────────────────────────────────
cat("\nCounting WT2 fragments (811NH)…\n")
frag_wt <- CreateFragmentObject(FRAG_WT, cells=wt_raw, verbose=FALSE)
mat_wt  <- FeatureMatrix(
  fragments = frag_wt,
  features  = peaks_gr,
  cells     = wt_raw,
  verbose   = TRUE
)
colnames(mat_wt) <- wt_meta$barcode[match(colnames(mat_wt), wt_raw)]
cat(sprintf("  WT2 matrix: %d peaks × %d cells\n", nrow(mat_wt), ncol(mat_wt)))

# ── Combine into canonical cell order ─────────────────────────────────────────
cat("\nCombining matrices…\n")
canonical_barcodes <- meta$barcode

# Align rows (peaks may differ if FeatureMatrix subset)
all_peaks <- union(rownames(mat_ko), rownames(mat_wt))
expand <- function(m, peak_universe, cell_universe) {
  # Add any missing peaks as zero rows, reorder to universe
  missing_peaks <- setdiff(peak_universe, rownames(m))
  if (length(missing_peaks) > 0) {
    zero_block <- Matrix(0, nrow=length(missing_peaks), ncol=ncol(m),
                         sparse=TRUE, dimnames=list(missing_peaks, colnames(m)))
    m <- rbind(m, zero_block)
  }
  m[peak_universe, , drop=FALSE]
}
mat_ko2 <- expand(mat_ko, all_peaks, canonical_barcodes)
mat_wt2 <- expand(mat_wt, all_peaks, canonical_barcodes)
mat_all <- cbind(mat_ko2, mat_wt2)
# Reorder columns to canonical order
mat_all <- mat_all[, canonical_barcodes, drop=FALSE]

cat(sprintf("  Combined: %d peaks × %d cells\n", nrow(mat_all), ncol(mat_all)))
cat(sprintf("  Non-zero entries: %d (%.1f%% sparse)\n",
            nnzero(mat_all),
            100 * (1 - nnzero(mat_all) / (nrow(mat_all) * ncol(mat_all)))))

# ── Binarise ──────────────────────────────────────────────────────────────────
cat("\nBinarising…\n")
mat_bin      <- mat_all
mat_bin@x[]  <- 1L

# ── Write outputs ─────────────────────────────────────────────────────────────
cat("\nWriting outputs…\n")
writeMM(mat_all, file.path(ATACdir, "peak_counts_raw.mtx"))
cat("  Saved peak_counts_raw.mtx\n")

writeMM(mat_bin, file.path(ATACdir, "peak_counts_binary.mtx"))
cat("  Saved peak_counts_binary.mtx\n")

# Peak names: chr-start-end (0-based, matching Python convention)
peak_names <- paste0(
  as.character(seqnames(peaks_gr)), "-",
  start(peaks_gr) - 1L, "-",
  end(peaks_gr)
)
writeLines(peak_names, file.path(ATACdir, "peaks.txt"))
cat("  Saved peaks.txt\n")

# Updated peaks.bed (4-column BED, 0-based)
write.table(
  data.frame(
    chr   = as.character(seqnames(peaks_gr)),
    start = start(peaks_gr) - 1L,
    end   = end(peaks_gr),
    name  = peak_names
  ),
  file.path(ATACdir, "peaks.bed"),
  sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE
)
cat("  Saved peaks.bed\n")

cat(sprintf("\n=== Done.  %d peaks × %d cells ===\n", nrow(mat_all), ncol(mat_all)))
