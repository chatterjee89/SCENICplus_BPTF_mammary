#!/usr/bin/env Rscript
# plot_Zbtb16_R2G_barplot.R
# Horizontal bar chart of rho values for the 67 R2G regions linking to Zbtb16.
# Bars coloured by sign (orangered positive, dodgerblue3 negative), sized by importance.

library(ggplot2)
library(ggrepel)

BASE <- "~/Documents/Coding/BPTF_scDataset/pySCENIC"
FIG  <- file.path(BASE, "figures/Zbtb16")
dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ── Load ───────────────────────────────────────────────────────────────────────
r2g <- read.csv(file.path(BASE, "output/scenicplus/r2g_adj.csv"),
                stringsAsFactors=FALSE)
d <- r2g[r2g$target == "Zbtb16", ]

# Parse distance: stored as "[12345]" → integer
d$dist_bp <- as.integer(gsub("[\\[\\]]", "", d$Distance, perl=TRUE))

# Short region label: chr9-START-END → chr9:START
d$label <- sub("chr9-([0-9]+)-([0-9]+)", "chr9:\\1", d$region)

# Sort by rho
d <- d[order(d$rho), ]
d$label <- factor(d$label, levels=d$label)

d$dir <- ifelse(d$rho >= 0, "positive", "negative")

# ── Bar plot ───────────────────────────────────────────────────────────────────
p_bar <- ggplot(d, aes(x=rho, y=label, fill=dir)) +
  geom_col(width=0.7) +
  geom_vline(xintercept=0, color="black", linewidth=0.3) +
  scale_fill_manual(values=c(positive="orangered", negative="dodgerblue3"),
                    guide="none") +
  scale_x_continuous(limits=c(-0.65, 0.65),
                     breaks=seq(-0.6, 0.6, 0.2)) +
  labs(
    title   = "Zbtb16 R2G region–gene links",
    subtitle= "Spearman rho for each of the 67 linked regions",
    x       = "Spearman rho (region accessibility ~ Zbtb16 expression)",
    y       = NULL) +
  theme_bw(base_size=7) +
  theme(
    plot.title      = element_text(hjust=0.5, face="bold", size=9),
    plot.subtitle   = element_text(hjust=0.5, size=7, color="gray40"),
    axis.text.y     = element_text(size=5, family="mono"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.margin     = margin(6, 10, 6, 6))

ggsave(file.path(FIG, "Zbtb16_R2G_rho_barplot.pdf"),
       p_bar, width=5, height=8)
ggsave(file.path(FIG, "Zbtb16_R2G_rho_barplot.png"),
       p_bar, width=5, height=8, dpi=300)
message("Saved: Zbtb16_R2G_rho_barplot")

# ── Scatter: importance vs rho, labelling top regions ─────────────────────────
d$imp_label <- ifelse(d$importance > quantile(d$importance, 0.80), d$label, NA)

p_scatter <- ggplot(d, aes(x=rho, y=importance, color=dir)) +
  geom_point(size=1.8, alpha=0.8) +
  geom_text_repel(
    data=d[!is.na(d$imp_label), ],
    aes(label=imp_label),
    size=2.0, segment.size=0.2, max.overlaps=20,
    box.padding=0.3, point.padding=0.05,
    segment.alpha=0.5, show.legend=FALSE, color="black") +
  geom_vline(xintercept=0, color="black", linewidth=0.3, linetype="dashed") +
  scale_color_manual(values=c(positive="orangered", negative="dodgerblue3"),
                     guide="none") +
  labs(
    title   = "Zbtb16 R2G links: importance vs rho",
    x       = "Spearman rho",
    y       = "GBM importance score") +
  theme_bw(base_size=8) +
  theme(
    plot.title   = element_text(hjust=0.5, face="bold", size=9),
    panel.grid   = element_blank(),
    plot.margin  = margin(6, 6, 6, 6))

ggsave(file.path(FIG, "Zbtb16_R2G_importance_vs_rho.pdf"),
       p_scatter, width=4, height=3.5)
ggsave(file.path(FIG, "Zbtb16_R2G_importance_vs_rho.png"),
       p_scatter, width=4, height=3.5, dpi=300)
message("Saved: Zbtb16_R2G_importance_vs_rho")

cat("Done.\n")
