#!/usr/bin/env Rscript
# plot_eRegulon_volcano.R — Volcano plots for differential eRegulon activity (KO vs WT)
# Aesthetic: matches PLZF_clones RNA-seq volcano style (ggplot2 + ggrepel, theme_bw)

library(ggplot2)
library(ggrepel)
library(patchwork)

BASE    <- "~/Documents/Coding/BPTF_scDataset/pySCENIC"
DIFF    <- file.path(BASE, "output/diff_eregulon")
FIG     <- file.path(BASE, "figures/scenicplus/KO_vs_WT/volcanos")
dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ── Load data ──────────────────────────────────────────────────────────────────
d_all <- read.csv(file.path(DIFF, "diff_eRegulon_all_KOvWT.csv"), stringsAsFactors=FALSE)
d_all <- d_all[!is.na(d_all$log2FC) & !is.na(d_all$padj), ]

# Display label: strip trailing _(Ng) from Gene_signature_name for cleaner labels
d_all$label <- sub("_extended", "", d_all$eRegulon)
d_all$label <- sub("_\\(.*\\)$", "", d_all$label)   # remove (Ng)/(Nr) suffix

CELL_TYPES <- c("BMyo", "BL", "LASPs", "LHS")
LFC_THRESH <- 0.3
FDR_THRESH <- 0.05
N_LABEL    <- 20

pal <- c("KO-activated"="orangered", "WT-activated"="dodgerblue3", "NS"="gray70")

CT_COLORS <- c(BMyo="#1f77b4", BL="#ff7f0e", LASPs="#d62728", LHS="#2ca02c")

# ── Single-panel volcano builder ──────────────────────────────────────────────
make_volcano <- function(df, ct, base_size=8) {
  df$Sig <- "NS"
  df$Sig[df$log2FC >  LFC_THRESH & df$padj < FDR_THRESH] <- "KO-activated"
  df$Sig[df$log2FC < -LFC_THRESH & df$padj < FDR_THRESH] <- "WT-activated"

  n_ko  <- sum(df$Sig == "KO-activated")
  n_wt  <- sum(df$Sig == "WT-activated")

  sig_df <- df[df$Sig != "NS", ]
  sig_df <- sig_df[order(sig_df$padj, -abs(sig_df$log2FC)), ]
  lbl_df <- head(sig_df, N_LABEL)

  y_max <- min(max(df$X.log10padj, na.rm=TRUE) * 1.08, 80)

  ct_col <- CT_COLORS[ct]

  ggplot(df, aes(x=log2FC, y=X.log10padj, color=Sig)) +
    geom_point(size=0.55, alpha=0.65) +
    geom_text_repel(
      data=lbl_df, aes(label=label),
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
  df_ct <- d_all[d_all$cell_type == ct, ]
  if (nrow(df_ct) == 0) next

  p <- make_volcano(df_ct, ct)
  plots[[ct]] <- p

  ggsave(file.path(FIG, sprintf("volcano_eRegulon_%s_KOvWT.pdf", ct)),
         p, width=3.2, height=3.2)
  ggsave(file.path(FIG, sprintf("volcano_eRegulon_%s_KOvWT.png", ct)),
         p, width=3.2, height=3.2, dpi=300)
  message("Saved: volcano_eRegulon_", ct)
}

# ── Combined 2×2 overview ──────────────────────────────────────────────────────
avail <- Filter(Negate(is.null), plots[CELL_TYPES])
if (length(avail) > 0) {
  p_overview <- wrap_plots(avail, nrow=2) +
    plot_annotation(
      title    = "eRegulon activity: KO vs WT per cell type  (BPTF KO)",
      subtitle = sprintf(
        "Mann-Whitney U  |  |log2FC| > %g, FDR < %g  |  top %d eRegulons labelled",
        LFC_THRESH, FDR_THRESH, N_LABEL),
      theme = theme(
        plot.title    = element_text(hjust=0.5, face="bold", size=12),
        plot.subtitle = element_text(hjust=0.5, color="gray40", size=8)))

  ggsave(file.path(FIG, "volcano_eRegulon_2x2_KOvWT.pdf"),
         p_overview, width=6.8, height=6.8)
  ggsave(file.path(FIG, "volcano_eRegulon_2x2_KOvWT.png"),
         p_overview, width=6.8, height=6.8, dpi=300)
  message("Saved: volcano_eRegulon_2x2_KOvWT")
}

cat("Done.\n")
