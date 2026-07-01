#!/usr/bin/env Rscript
# plot_diff_topic_volcano.R — Differential topic activity volcano plots (KO vs WT)
# Aesthetics match PLZF_clones RNA-seq volcanos (ggplot2 + ggrepel, theme_bw)

library(ggplot2)
library(ggrepel)
library(patchwork)

BASE <- "~/Documents/Coding/BPTF_scDataset/pySCENIC"
FIG  <- file.path(BASE, "figures/cistopic/KO_vs_WT")
dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ── Load data ──────────────────────────────────────────────────────────────────
d <- read.csv(file.path(BASE, "output/diff_topics/diff_topics_KOvWT.csv"),
              stringsAsFactors=FALSE)
d <- d[!is.na(d$log2FC) & !is.na(d$padj), ]
d$neglog10padj <- -log10(pmax(d$padj, 1e-10))
d$topic_num    <- as.integer(sub("Topic", "", d$topic))

# Clean up label: "T7 / Foxa1" format
d$top_TF1 <- sapply(strsplit(d$top_TFs, ","), function(x) trimws(x[1]))
d$label   <- ifelse(
  !is.na(d$top_TF1) & nchar(d$top_TF1) > 0,
  paste0("T", d$topic_num, "/", d$top_TF1),
  paste0("T", d$topic_num)
)

CELL_TYPES <- c("BMyo", "BL", "LASPs", "LHS")
LFC_THRESH <- 0.3
FDR_THRESH <- 0.05
N_LABEL    <- 20

pal <- c("KO-gained"="orangered", "WT-gained"="dodgerblue3", "NS"="gray70")

CT_COLORS <- c(BMyo="#F28E2B", BL="#4E79A7", LASPs="#59A14F", LHS="#E15759")

# ── Volcano builder ────────────────────────────────────────────────────────────
make_volcano <- function(df, ct, base_size=8) {
  df$Sig <- "NS"
  df$Sig[df$log2FC >  LFC_THRESH & df$padj < FDR_THRESH] <- "KO-gained"
  df$Sig[df$log2FC < -LFC_THRESH & df$padj < FDR_THRESH] <- "WT-gained"

  n_ko  <- sum(df$Sig == "KO-gained")
  n_wt  <- sum(df$Sig == "WT-gained")

  sig_df  <- df[df$Sig != "NS", ]
  sig_df  <- sig_df[order(sig_df$padj, -abs(sig_df$log2FC)), ]
  lbl_df  <- head(sig_df, N_LABEL)

  y_max <- min(max(df$neglog10padj, na.rm=TRUE) * 1.08, 80)
  ct_col <- CT_COLORS[ct]

  ggplot(df, aes(x=log2FC, y=neglog10padj, color=Sig)) +
    geom_point(size=0.85, alpha=0.70) +
    geom_text_repel(
      data=lbl_df, aes(label=label),
      size=2.2, segment.size=0.2, max.overlaps=30,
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
  df_ct <- d[d$cell_type == ct, ]
  if (nrow(df_ct) == 0) next

  p <- make_volcano(df_ct, ct)
  plots[[ct]] <- p

  ggsave(file.path(FIG, sprintf("diff_topic_volcano_%s_KOvWT.pdf", ct)),
         p, width=3.2, height=3.2)
  ggsave(file.path(FIG, sprintf("diff_topic_volcano_%s_KOvWT.png", ct)),
         p, width=3.2, height=3.2, dpi=300)
  message("Saved: diff_topic_volcano_", ct)
}

# ── Combined 2×2 overview ──────────────────────────────────────────────────────
avail <- Filter(Negate(is.null), plots[CELL_TYPES])
if (length(avail) > 0) {
  p_overview <- wrap_plots(avail, nrow=2) +
    plot_annotation(
      title    = "Differential topic activity: KO vs WT per cell type",
      subtitle = sprintf(
        "Mann-Whitney U  |  |log2FC| > %g, FDR < %g  |  top %d topics labelled",
        LFC_THRESH, FDR_THRESH, N_LABEL),
      theme = theme(
        plot.title    = element_text(hjust=0.5, face="bold", size=12),
        plot.subtitle = element_text(hjust=0.5, color="gray40", size=8)))

  ggsave(file.path(FIG, "diff_topic_2x2_KOvWT.pdf"),
         p_overview, width=6.8, height=6.8)
  ggsave(file.path(FIG, "diff_topic_2x2_KOvWT.png"),
         p_overview, width=6.8, height=6.8, dpi=300)
  message("Saved: diff_topic_2x2_KOvWT")
}

cat("Done.\n")
