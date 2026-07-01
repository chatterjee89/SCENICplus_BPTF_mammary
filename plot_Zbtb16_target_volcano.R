#!/usr/bin/env Rscript
# plot_Zbtb16_target_volcano.R
# Volcano plots for Zbtb16 R2G-linked target genes (KO vs WT per cell type).
# Aesthetics match PLZF_clones RNA-seq style (ggplot2 + ggrepel, theme_bw).

library(ggplot2)
library(ggrepel)
library(patchwork)

BASE <- "~/Documents/Coding/BPTF_scDataset/pySCENIC"
OUT  <- file.path(BASE, "output/Zbtb16")
FIG  <- file.path(BASE, "figures/Zbtb16")
dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ── Load ───────────────────────────────────────────────────────────────────────
d <- read.csv(file.path(OUT, "Zbtb16_target_gene_DE_KOvWT.csv"),
              stringsAsFactors=FALSE)
d <- d[!is.na(d$log2FC) & !is.na(d$padj), ]
d$neglog10padj <- -log10(pmax(d$padj, 1e-300))

CELL_TYPES <- c("BMyo", "BL", "LASPs", "LHS")
LFC_THRESH <- 0.5
FDR_THRESH <- 0.05
N_LABEL    <- 20

pal       <- c("KO-up"="orangered", "WT-up"="dodgerblue3", "NS"="gray70")
CT_COLORS <- c(BMyo="#F28E2B", BL="#4E79A7", LASPs="#59A14F", LHS="#E15759")

# ── Volcano builder ────────────────────────────────────────────────────────────
make_volcano <- function(df, ct, base_size=8) {
  df$Sig <- "NS"
  df$Sig[df$log2FC >  LFC_THRESH & df$padj < FDR_THRESH] <- "KO-up"
  df$Sig[df$log2FC < -LFC_THRESH & df$padj < FDR_THRESH] <- "WT-up"

  n_ko <- sum(df$Sig == "KO-up")
  n_wt <- sum(df$Sig == "WT-up")

  sig_df <- df[df$Sig != "NS", ]
  sig_df <- sig_df[order(sig_df$padj, -abs(sig_df$log2FC)), ]
  lbl_df <- head(sig_df, N_LABEL)

  y_max <- min(max(df$neglog10padj, na.rm=TRUE) * 1.08, 350)

  ggplot(df, aes(x=log2FC, y=neglog10padj, color=Sig)) +
    geom_point(size=0.55, alpha=0.65) +
    geom_text_repel(
      data=lbl_df, aes(label=gene),
      size=2.0, segment.size=0.2, max.overlaps=30,
      box.padding=0.25, point.padding=0.05,
      segment.alpha=0.5, show.legend=FALSE) +
    geom_vline(xintercept=c(-LFC_THRESH, LFC_THRESH),
               linetype="dashed", color="gray50", linewidth=0.3) +
    geom_hline(yintercept=-log10(FDR_THRESH),
               linetype="dashed", color="gray50", linewidth=0.3) +
    scale_color_manual(values=pal) +
    scale_y_continuous(limits=c(0, y_max)) +
    annotate("text", x=Inf, y=Inf, hjust=1.1, vjust=1.5, size=2.3,
             label=sprintf("KO up: %d   WT up: %d", n_ko, n_wt)) +
    labs(
      title=ct,
      subtitle=sprintf("Zbtb16 target genes (n=%d)", nrow(df)),
      x="log2 Fold Change (KO / WT)",
      y="-log10(FDR)") +
    theme_bw(base_size=base_size) +
    theme(
      plot.title      = element_text(hjust=0.5, face="bold", size=base_size,
                                     color=CT_COLORS[ct]),
      plot.subtitle   = element_text(hjust=0.5, size=base_size - 1,
                                     color="gray40"),
      legend.position = "none",
      panel.grid      = element_blank(),
      plot.margin     = margin(4, 4, 4, 4))
}

# ── Individual plots ───────────────────────────────────────────────────────────
plots <- list()
for (ct in CELL_TYPES) {
  df_ct <- d[d$cell_type == ct, ]
  if (nrow(df_ct) == 0) next
  p <- make_volcano(df_ct, ct)
  plots[[ct]] <- p
  ggsave(file.path(FIG, sprintf("Zbtb16_target_volcano_%s.pdf", ct)),
         p, width=3.2, height=3.2)
  ggsave(file.path(FIG, sprintf("Zbtb16_target_volcano_%s.png", ct)),
         p, width=3.2, height=3.2, dpi=300)
  message("Saved: ", ct)
}

# ── Combined 2x2 ──────────────────────────────────────────────────────────────
avail <- Filter(Negate(is.null), plots[CELL_TYPES])
p_combined <- wrap_plots(avail, nrow=2) +
  plot_annotation(
    title    = "Zbtb16 R2G target genes: KO vs WT",
    subtitle = sprintf("|log2FC| > %g, FDR < %g  |  top %d genes labelled",
                       LFC_THRESH, FDR_THRESH, N_LABEL),
    theme = theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=12),
      plot.subtitle = element_text(hjust=0.5, color="gray40", size=8)))

ggsave(file.path(FIG, "Zbtb16_target_volcano_2x2.pdf"),
       p_combined, width=6.8, height=6.8)
ggsave(file.path(FIG, "Zbtb16_target_volcano_2x2.png"),
       p_combined, width=6.8, height=6.8, dpi=300)
message("Saved: 2x2 overview")
cat("Done.\n")
