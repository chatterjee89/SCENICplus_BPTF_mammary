#!/usr/bin/env python
"""
plot_Zbtb16_locus.py
Two genome-browser-style plots for the Zbtb16 locus (chr9, mm10 GENCODE vM25):

Plot 1 — R2G summary (rho / importance):
  - Exon-intron gene model (exact from GENCODE)
  - 67 R2G-linked regions: height = GBM importance, colour = Spearman rho (RdBu_r)

Plot 2 — Cell-type-specific accessibility:
  - Exon-intron gene model
  - 8 tracks (4 cell types × KO / WT): bar height = mean imputed accessibility
  - Colour = cell-type palette (KO solid, WT hatched / lighter)
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import TwoSlopeNorm, Normalize
from matplotlib.cm import ScalarMappable
import matplotlib.gridspec as gridspec

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
FIG  = os.path.join(BASE, "figures/Zbtb16")
os.makedirs(FIG, exist_ok=True)

# ── Genome coordinates ─────────────────────────────────────────────────────────
# GENCODE vM25 Zbtb16 chr9, minus strand
# Two isoforms share the same 7 exons except the first/last
EXONS = [
    # (start, end) — 1-based from GTF, converted to 0-based half-open below
    (48654297, 48657371),   # isoform 1 only (longer 3' UTR)
    (48656917, 48657371),   # isoform 2 only (shorter 3' UTR — overlaps above)
    (48659673, 48659840),   # shared
    (48665155, 48665325),   # shared
    (48717283, 48717369),   # shared
    (48743464, 48743561),   # shared
    (48831743, 48833099),   # shared
    (48835788, 48835945),   # isoform 1 only
    (48836054, 48836222),   # isoform 2 only (TSS end on minus strand)
]
# Collapse overlapping first-exon pair into the union for the schematic
EXONS_DISPLAY = [
    (48654297, 48657371),
    (48659673, 48659840),
    (48665155, 48665325),
    (48717283, 48717369),
    (48743464, 48743561),
    (48831743, 48833099),
    (48835788, 48836222),   # union of the two last-exon variants
]
GENE_START   = min(e[0] for e in EXONS_DISPLAY)
GENE_END     = max(e[1] for e in EXONS_DISPLAY)
TSS          = GENE_END          # minus strand: TSS is rightmost coordinate

# ── Load R2G data ──────────────────────────────────────────────────────────────
r2g = pd.read_csv(os.path.join(BASE, "output/scenicplus/r2g_adj.csv"))
d   = r2g[r2g["target"] == "Zbtb16"].copy()

def parse_region(r):
    _, s, e = r.split("-")
    return int(s), int(e)

d[["start", "end"]] = pd.DataFrame(d["region"].apply(parse_region).tolist(), index=d.index)
d["mid"] = (d["start"] + d["end"]) / 2

# ── Load cell-type accessibility and DA data ──────────────────────────────────
acc = pd.read_csv(os.path.join(BASE, "output/Zbtb16/Zbtb16_R2G_region_accessibility_by_group.csv"))
da  = pd.read_csv(os.path.join(BASE, "output/Zbtb16/Zbtb16_region_DA_KOvWT.csv"))

def parse_region_series(col):
    parts = col.str.split("-", n=1, expand=True)
    coords = parts[1].str.rsplit("-", n=1, expand=True)
    return coords[0].astype(int), coords[1].astype(int)

acc["start"], acc["end"] = parse_region_series(acc["region"])

CELL_TYPES = ["BMyo", "BL", "LASPs", "LHS"]
CT_COLORS  = {"BMyo": "#F28E2B", "BL": "#4E79A7", "LASPs": "#59A14F", "LHS": "#E15759"}

# ── Locus bounds ───────────────────────────────────────────────────────────────
LOCUS_START = d["start"].min() - 15_000
LOCUS_END   = d["end"].max()   + 15_000
SPAN        = LOCUS_END - LOCUS_START

# ── Helper: draw gene model ───────────────────────────────────────────────────
def draw_gene_model(ax):
    ax.set_xlim(LOCUS_START, LOCUS_END)
    ax.set_ylim(-0.2, 1.6)
    # Intron backbone
    ax.hlines(0.5, GENE_START, GENE_END, colors="gray", linewidth=1.0, zorder=1)
    # Direction ticks (chevrons) every ~30 kb on minus strand
    tick_spacing = 30_000
    for pos in range(GENE_START + tick_spacing, GENE_END, tick_spacing):
        ax.annotate("", xy=(pos - 5000, 0.5), xytext=(pos + 5000, 0.5),
                    arrowprops=dict(arrowstyle="-|>", color="gray",
                                   lw=0.5, mutation_scale=5),
                    annotation_clip=True)
    # Exon blocks
    for (es, ee) in EXONS_DISPLAY:
        ax.add_patch(mpatches.Rectangle(
            (es, 0.25), ee - es, 0.5,
            facecolor="#444444", edgecolor="none", zorder=2))
    # TSS arrow
    ax.annotate("", xy=(TSS + SPAN * 0.012, 0.9),
                xytext=(TSS, 0.5),
                arrowprops=dict(arrowstyle="-|>", color="#333333",
                                lw=0.8, mutation_scale=8),
                annotation_clip=False)
    ax.text(TSS, 1.1, "TSS", ha="center", va="bottom", fontsize=6, color="#333333")
    # Gene name
    ax.text((GENE_START + GENE_END) / 2, 1.45, "Zbtb16",
            ha="center", va="bottom", fontsize=9,
            fontstyle="italic", fontweight="bold", color="#222222")
    ax.set_axis_off()

# ── Helper: scale bar & x-axis ────────────────────────────────────────────────
def draw_xaxis(ax):
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    xticks = np.arange(
        (LOCUS_START // 100_000 + 1) * 100_000,
        LOCUS_END + 1,
        100_000)
    ax.set_xticks(xticks)
    ax.set_xticklabels(
        [f"chr9:{x/1e6:.2f} Mb" for x in xticks],
        fontsize=5.5, rotation=30, ha="right")

# ─────────────────────────────────────────────────────────────────────────────
# PLOT 1: R2G summary (rho + importance)
# ─────────────────────────────────────────────────────────────────────────────
fig1, axes1 = plt.subplots(
    2, 1,
    figsize=(11, 4),
    gridspec_kw={"height_ratios": [1, 3]},
    constrained_layout=False)
fig1.subplots_adjust(left=0.10, right=0.88, top=0.88, bottom=0.14, hspace=0.05)

cmap  = plt.get_cmap("RdBu_r")
norm  = TwoSlopeNorm(vcenter=0, vmin=d["rho"].min(), vmax=d["rho"].max())
imp_min, imp_max = d["importance"].min(), d["importance"].max()

def imp_height(v, h_min=0.005, h_max=0.055):
    return h_min + (v - imp_min) / (imp_max - imp_min + 1e-12) * (h_max - h_min)

# Gene model
draw_gene_model(axes1[0])

# R2G peak track
ax_r = axes1[1]
ax_r.set_xlim(LOCUS_START, LOCUS_END)
ax_r.set_ylim(-0.002, 0.065)
ax_r.axhline(0, color="black", linewidth=0.5)
ax_r.axvline(TSS, color="#888888", linewidth=0.5, linestyle="--", alpha=0.6)

for _, row in d.iterrows():
    h = imp_height(row["importance"])
    ax_r.add_patch(mpatches.Rectangle(
        (row["start"], 0), row["end"] - row["start"], h,
        facecolor=cmap(norm(row["rho"])),
        edgecolor="none", alpha=0.85, zorder=3))

ax_r.set_ylabel("GBM importance", fontsize=7)
draw_xaxis(ax_r)
ax_r.tick_params(axis="y", labelsize=6)

# Colourbar
sm = ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cax = fig1.add_axes([0.90, 0.14, 0.015, 0.50])
cb  = fig1.colorbar(sm, cax=cax)
cb.set_label("Spearman rho", fontsize=7)
cax.tick_params(labelsize=6)

fig1.suptitle("Zbtb16 locus — 67 R2G-linked regions (mm10, GENCODE vM25)",
              fontsize=11, fontweight="bold", y=0.97)
fig1.text(0.50, 0.92, "Height = GBM importance  |  Colour = Spearman rho",
          ha="center", fontsize=8, color="#555555")

for fmt in ("pdf", "png"):
    fig1.savefig(os.path.join(FIG, f"Zbtb16_R2G_locus.{fmt}"),
                 dpi=300 if fmt == "png" else 72,
                 bbox_inches="tight", facecolor="white")
    print(f"Saved: Zbtb16_R2G_locus.{fmt}")
plt.close(fig1)

# ─────────────────────────────────────────────────────────────────────────────
# PLOT 2: Cell-type-specific accessibility (KO vs WT per cell type)
# ─────────────────────────────────────────────────────────────────────────────
N_CT    = len(CELL_TYPES)
N_ROWS  = N_CT + 1          # gene model on top + 4 cell-type rows

fig2 = plt.figure(figsize=(11, 2.5 + N_CT * 1.4))
gs   = gridspec.GridSpec(N_ROWS, 1,
                          height_ratios=[0.9] + [1.5] * N_CT,
                          hspace=0.08,
                          left=0.10, right=0.97, top=0.92, bottom=0.07)

ax_gene2 = fig2.add_subplot(gs[0])
draw_gene_model(ax_gene2)
ax_gene2.axvline(TSS, color="#888888", linewidth=0.5, linestyle="--", alpha=0.6)

# Normalise accessibility per cell type so tracks are comparable in height
# (each cell type track: max over KO+WT is normalised to 1)
for ct_i, ct in enumerate(CELL_TYPES):
    ax = fig2.add_subplot(gs[ct_i + 1])
    ax.set_xlim(LOCUS_START, LOCUS_END)

    acc_ct  = acc[acc["cell_type"] == ct]
    acc_ko  = acc_ct[acc_ct["condition"] == "KO3"].set_index("region")
    acc_wt  = acc_ct[acc_ct["condition"] == "WT2"].set_index("region")

    ko_vals = acc_ko.reindex(d["region"])["mean_acc"].values
    wt_vals = acc_wt.reindex(d["region"])["mean_acc"].values
    track_max = max(np.nanmax(ko_vals), np.nanmax(wt_vals)) + 1e-6

    ax.set_ylim(-track_max * 0.05, track_max * 1.22)
    ax.axhline(0, color="black", linewidth=0.4)
    ax.axvline(TSS, color="#888888", linewidth=0.5, linestyle="--", alpha=0.6)

    ct_col = CT_COLORS[ct]

    # DA significance lookup for this cell type
    da_ct = da[da["cell_type"] == ct].set_index("region")

    def sig_star(padj):
        if padj < 0.001: return "***"
        if padj < 0.01:  return "**"
        if padj < 0.05:  return "*"
        return ""

    for j, (_, row) in enumerate(d.iterrows()):
        w = row["end"] - row["start"]
        mid = row["start"] + w / 2
        # WT bar (lighter) drawn first (behind)
        wt_h = wt_vals[j] if not np.isnan(wt_vals[j]) else 0
        ax.add_patch(mpatches.Rectangle(
            (row["start"], 0), w, wt_h,
            facecolor=ct_col, alpha=0.28,
            edgecolor=ct_col, linewidth=0.3, zorder=2))
        # KO bar (solid) drawn on top
        ko_h = ko_vals[j] if not np.isnan(ko_vals[j]) else 0
        ax.add_patch(mpatches.Rectangle(
            (row["start"], 0), w, ko_h,
            facecolor=ct_col, alpha=0.85,
            edgecolor="none", zorder=3))
        # DA significance marker above the taller bar
        if row["region"] in da_ct.index:
            star = sig_star(da_ct.loc[row["region"], "padj"])
            if star:
                y_top = max(ko_h, wt_h) + track_max * 0.04
                ax.text(mid, y_top, star,
                        ha="center", va="bottom", fontsize=5.5,
                        color="#222222", zorder=5)

    # Cell-type label on left
    ax.set_ylabel(ct, fontsize=7.5, fontweight="bold",
                  color=ct_col, rotation=0, labelpad=30, va="center")
    ax.tick_params(axis="y", labelsize=5.5, length=2)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    if ct_i < N_CT - 1:
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0)
    else:
        draw_xaxis(ax)

# Shared legend
legend_handles = [
    mpatches.Patch(facecolor="gray", alpha=0.85, label="KO (solid)"),
    mpatches.Patch(facecolor="gray", alpha=0.28,
                   edgecolor="gray", linewidth=0.5, label="WT (pale)"),
    plt.Line2D([], [], linestyle="none", marker="$*$", color="#222222",
               markersize=5, label="DA padj < 0.05"),
    plt.Line2D([], [], linestyle="none", marker="$**$", color="#222222",
               markersize=7, label="padj < 0.01"),
    plt.Line2D([], [], linestyle="none", marker="$***$", color="#222222",
               markersize=9, label="padj < 0.001"),
]
fig2.legend(handles=legend_handles, loc="upper right",
            fontsize=7, framealpha=0.8,
            bbox_to_anchor=(0.97, 0.96))

fig2.suptitle(
    "Zbtb16 locus — imputed chromatin accessibility per cell type (KO vs WT)",
    fontsize=11, fontweight="bold", y=0.98)

for fmt in ("pdf", "png"):
    fig2.savefig(os.path.join(FIG, f"Zbtb16_R2G_locus_accessibility.{fmt}"),
                 dpi=300 if fmt == "png" else 72,
                 bbox_inches="tight", facecolor="white")
    print(f"Saved: Zbtb16_R2G_locus_accessibility.{fmt}")
plt.close(fig2)
print("Done.")
