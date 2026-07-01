#!/usr/bin/env Rscript
# plot_Zbtb16_targets_volcano.R
# Full-transcriptome KO vs WT volcano per cell type with Zbtb16 target genes
# highlighted. Aesthetics match PLZF_clones RNA-seq style (ggplot2 + ggrepel).

library(ggplot2)
library(ggrepel)
library(patchwork)

BASE <- "~/Documents/Coding/BPTF_scDataset/pySCENIC"
OUT  <- file.path(BASE, "output/Zbtb16")
FIG  <- file.path(BASE, "figures/Zbtb16")
dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ── Load data ──────────────────────────────────────────────────────────────────
de_all   <- read.csv(file.path(OUT, "fullDE_allGenes_KOvWT.csv"),   stringsAsFactors=FALSE)
de_zbtb  <- read.csv(file.path(OUT, "Zbtb16_target_gene_DE_KOvWT.csv"), stringsAsFactors=FALSE)
de_all   <- de_all[!is.na(de_all$log2FC) & !is.na(de_all$padj), ]
de_zbtb  <- de_zbtb[!is.na(de_zbtb$log2FC) & !is.na(de_zbtb$padj), ]

CELL_TYPES <- c("BMyo", "BL", "LASPs", "LHS")
LFC_THRESH <- 0.5    # use a slightly higher bar for the full-genome volcano
FDR_THRESH <- 0.05
N_LABEL    <- 20     # top N Zbtb16 targets to label

CT_COLORS  <- c(BMyo="#F28E2B", BL="#4E79A7", LASPs="#59A14F", LHS="#E15759")

# Colour scheme:
#   background significant genes: pale red / pale blue
#   Zbtb16 targets significant:   bright red / bright blue + labelled
#   NS:                            gray70
pal_bg    <- c("KO_bg"="#FFAA88", "WT_bg"="#88AAFF", "NS"="gray80")
pal_zbtb  <- c("KO_zb"="orangered", "WT_zb"="dodgerblue3")

# ── Build per-cell-type gene list (Zbtb16 significant targets) ────────────────
all_target_tables <- list()

for (ct in CELL_TYPES) {
  zb_ct <- de_zbtb[de_zbtb$cell_type == ct, ]
  sig   <- zb_ct[abs(zb_ct$log2FC) > LFC_THRESH & zb_ct$padj < FDR_THRESH, ]
  sig   <- sig[order(sig$padj, -abs(sig$log2FC)), ]
  sig$direction <- ifelse(sig$log2FC > 0, "KO-up", "WT-up")
  all_target_tables[[ct]] <- sig[, c("gene","cell_type","log2FC","padj","direction")]
}

target_list <- do.call(rbind, all_target_tables)
rownames(target_list) <- NULL
write.csv(target_list,
          file.path(OUT, "Zbtb16_significant_targets_KOvWT.csv"),
          row.names=FALSE)
message("Saved target list: ", nrow(target_list), " significant target genes")
for (ct in CELL_TYPES) {
  sub <- target_list[target_list$cell_type == ct, ]
  n_ko <- sum(sub$direction == "KO-up")
  n_wt <- sum(sub$direction == "WT-up")
  message(sprintf("  %s: %d total  (%d KO-up, %d WT-up)", ct, nrow(sub), n_ko, n_wt))
}

# ── Volcano builder ────────────────────────────────────────────────────────────
make_volcano <- function(ct, base_size=8) {
  # Full-transcriptome DE for this cell type
  bg <- de_all[de_all$cell_type == ct, ]

  # Zbtb16 targets for this cell type (all 1274 tested, not just significant)
  zb <- de_zbtb[de_zbtb$cell_type == ct, ]
  zb_genes <- unique(zb$gene)

  # Classify background (non-Zbtb16-target) genes
  bg_only <- bg[!bg$gene %in% zb_genes, ]
  bg_only$cat <- "NS"
  bg_only$cat[bg_only$log2FC >  LFC_THRESH & bg_only$padj < FDR_THRESH] <- "KO_bg"
  bg_only$cat[bg_only$log2FC < -LFC_THRESH & bg_only$padj < FDR_THRESH] <- "WT_bg"

  # Classify Zbtb16 target genes
  zb_full <- merge(bg[, c("gene","log2FC","padj","X.log10padj")],
                   data.frame(gene=unique(zb$gene)),
                   by="gene")
  zb_full <- zb_full[!duplicated(zb_full$gene), ]
  zb_full$cat <- "NS_zb"
  zb_full$cat[zb_full$log2FC >  LFC_THRESH & zb_full$padj < FDR_THRESH] <- "KO_zb"
  zb_full$cat[zb_full$log2FC < -LFC_THRESH & zb_full$padj < FDR_THRESH] <- "WT_zb"

  # Labels: top N significant Zbtb16 targets by -log10padj
  lbl_df <- zb_full[zb_full$cat %in% c("KO_zb","WT_zb"), ]
  lbl_df <- lbl_df[order(lbl_df$padj, -abs(lbl_df$log2FC)), ]
  lbl_df <- head(lbl_df, N_LABEL)

  n_ko_bg <- sum(bg_only$cat == "KO_bg")
  n_wt_bg <- sum(bg_only$cat == "WT_bg")
  n_ko_zb <- sum(zb_full$cat == "KO_zb")
  n_wt_zb <- sum(zb_full$cat == "WT_zb")

  y_max <- min(max(c(bg_only$X.log10padj, zb_full$X.log10padj), na.rm=TRUE) * 1.05,
               350)

  ct_col <- CT_COLORS[ct]

  ggplot() +
    # Background NS cloud
    geom_point(data=bg_only[bg_only$cat == "NS", ],
               aes(x=log2FC, y=X.log10padj),
               color="gray80", size=0.3, alpha=0.4) +
    # Background significant (non-Zbtb16)
    geom_point(data=bg_only[bg_only$cat == "KO_bg", ],
               aes(x=log2FC, y=X.log10padj),
               color="#FFAA88", size=0.4, alpha=0.6) +
    geom_point(data=bg_only[bg_only$cat == "WT_bg", ],
               aes(x=log2FC, y=X.log10padj),
               color="#88AAFF", size=0.4, alpha=0.6) +
    # Zbtb16 targets NS
    geom_point(data=zb_full[zb_full$cat == "NS_zb", ],
               aes(x=log2FC, y=X.log10padj),
               color="gray50", size=0.8, alpha=0.7, shape=1) +
    # Zbtb16 targets significant — filled circles, on top
    geom_point(data=zb_full[zb_full$cat == "KO_zb", ],
               aes(x=log2FC, y=X.log10padj),
               color="orangered", size=1.5, alpha=0.9) +
    geom_point(data=zb_full[zb_full$cat == "WT_zb", ],
               aes(x=log2FC, y=X.log10padj),
               color="dodgerblue3", size=1.5, alpha=0.9) +
    # Labels for significant Zbtb16 targets
    geom_text_repel(
      data=lbl_df, aes(x=log2FC, y=X.log10padj, label=gene),
      size=2.0, segment.size=0.2, max.overlaps=30,
      box.padding=0.25, point.padding=0.05,
      segment.alpha=0.5, show.legend=FALSE,
      color="black") +
    # Threshold lines
    geom_vline(xintercept=c(-LFC_THRESH, LFC_THRESH),
               linetype="dashed", color="gray50", linewidth=0.3) +
    geom_hline(yintercept=-log10(FDR_THRESH),
               linetype="dashed", color="gray50", linewidth=0.3) +
    scale_y_continuous(limits=c(0, y_max)) +
    # Count annotation
    annotate("text", x=Inf, y=Inf, hjust=1.1, vjust=1.5, size=2.3,
             label=sprintf("All sig — KO: %d  WT: %d\nZbtb16 targets — KO: %d  WT: %d",
                           n_ko_bg + n_ko_zb, n_wt_bg + n_wt_zb,
                           n_ko_zb, n_wt_zb)) +
    labs(title=ct,
         x="log2 Fold Change (KO / WT)",
         y="-log10(FDR)") +
    theme_bw(base_size=base_size) +
    theme(
      plot.title      = element_text(hjust=0.5, face="bold", size=base_size,
                                     color=ct_col),
      legend.position = "none",
      panel.grid      = element_blank(),
      plot.margin     = margin(4, 4, 4, 4))
}

# ── Individual plots ───────────────────────────────────────────────────────────
plots <- list()
for (ct in CELL_TYPES) {
  p <- make_volcano(ct)
  plots[[ct]] <- p
  ggsave(file.path(FIG, sprintf("Zbtb16_targets_volcano_%s.pdf", ct)),
         p, width=4, height=4)
  ggsave(file.path(FIG, sprintf("Zbtb16_targets_volcano_%s.png", ct)),
         p, width=4, height=4, dpi=300)
  message("Saved: ", ct)
}

# ── Combined 2×2 ──────────────────────────────────────────────────────────────
avail <- Filter(Negate(is.null), plots[CELL_TYPES])

# Shared legend as a separate grob
legend_data <- data.frame(
  x=c(1,1,1,1,1), y=1:5,
  cat=c("KO-up (Zbtb16 target)","WT-up (Zbtb16 target)",
        "KO-up (other)","WT-up (other)","NS / non-target"),
  col=c("orangered","dodgerblue3","#FFAA88","#88AAFF","gray80"),
  shape=c(16,16,16,16,1)
)
legend_plot <- ggplot(legend_data, aes(x=x, y=y, color=cat, shape=cat)) +
  geom_point(size=3) +
  scale_color_manual(values=setNames(legend_data$col, legend_data$cat)) +
  scale_shape_manual(values=setNames(legend_data$shape, legend_data$cat)) +
  guides(color=guide_legend(title=NULL, override.aes=list(size=3)),
         shape=guide_legend(title=NULL)) +
  theme_void() +
  theme(legend.position="right",
        legend.text=element_text(size=8),
        legend.key.height=unit(0.5,"cm"))

p_combined <- wrap_plots(avail, nrow=2) +
  plot_annotation(
    title    = "KO vs WT — Zbtb16 target genes highlighted",
    subtitle = sprintf("|log2FC| > %g, FDR < %g", LFC_THRESH, FDR_THRESH),
    theme    = theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=12),
      plot.subtitle = element_text(hjust=0.5, color="gray40", size=8)))

ggsave(file.path(FIG, "Zbtb16_targets_volcano_2x2.pdf"),
       p_combined, width=8.5, height=8.5)
ggsave(file.path(FIG, "Zbtb16_targets_volcano_2x2.png"),
       p_combined, width=8.5, height=8.5, dpi=300)
message("Saved: 2x2 overview")

# ── Print gene list to console ─────────────────────────────────────────────────
cat("\n=== Significant Zbtb16 target genes (|log2FC| > 0.5, FDR < 0.05) ===\n")
for (ct in CELL_TYPES) {
  sub <- target_list[target_list$cell_type == ct, ]
  sub_ko <- sub[sub$direction == "KO-up", ]
  sub_wt <- sub[sub$direction == "WT-up", ]
  cat(sprintf("\n%s:\n", ct))
  if (nrow(sub_ko) > 0) {
    cat(sprintf("  KO-up (%d): %s\n", nrow(sub_ko),
                paste(sub_ko$gene[order(-sub_ko$log2FC)], collapse=", ")))
  }
  if (nrow(sub_wt) > 0) {
    cat(sprintf("  WT-up (%d): %s\n", nrow(sub_wt),
                paste(sub_wt$gene[order(sub_wt$log2FC)], collapse=", ")))
  }
}

cat("\nDone.\n")
