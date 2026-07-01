#!/usr/bin/env python3
"""
Custom cell-topic heatmap with:
  - Red-White-Blue colormap for topic probabilities
  - Row dendrogram (topics); columns sorted by cell type then condition
  - Annotation bars: cell_type + condition
  - KO3 → KO, WT2 → WT
  - All legends (colorbar + cell type + condition) stacked on the right
"""

import os, pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colorbar as mcolorbar
import matplotlib.colors as mcolors
import seaborn as sns
from scipy.stats import zscore

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
FIG  = os.path.join(BASE, "figures/cistopic")
os.makedirs(FIG, exist_ok=True)

# ── Load data ────────────────────────────────────────────────────────────────
print("Loading cistopic object…")
with open(os.path.join(BASE, "output/cistopic/cistopic_obj.pkl"), "rb") as f:
    obj = pickle.load(f)

ct   = obj.selected_model.cell_topic.copy()   # 30 topics × 2681 cells
meta = obj.cell_data[["cell_type", "condition"]].copy()
meta["condition"] = meta["condition"].astype(str).replace({"KO3": "KO", "WT2": "WT"})
meta["cell_type"] = meta["cell_type"].astype(str)
meta = meta.loc[ct.columns]

# ── Palettes ─────────────────────────────────────────────────────────────────
cell_type_order = ["BL", "BMyo", "LASPs", "LHS"]
condition_order = ["WT", "KO"]

cell_type_colors = {
    "BL":    "#4E79A7",
    "BMyo":  "#F28E2B",
    "LASPs": "#59A14F",
    "LHS":   "#E15759",
}
condition_colors = {"WT": "#2196A6", "KO": "#D64E12"}

col_colors = pd.DataFrame({
    "Cell type": meta["cell_type"].map(cell_type_colors),
    "Condition": meta["condition"].map(condition_colors),
}, index=meta.index)

# ── Sort columns: cell type first, then condition ────────────────────────────
sort_key = meta.assign(
    ct_rank=meta["cell_type"].map({c: i for i, c in enumerate(cell_type_order)}),
    cond_rank=meta["condition"].map({"WT": 0, "KO": 1}),
).sort_values(["ct_rank", "cond_rank"]).index
ct        = ct[sort_key]
col_colors = col_colors.loc[sort_key]

# ── Z-score per topic ────────────────────────────────────────────────────────
data_z = pd.DataFrame(
    zscore(ct.values, axis=1),
    index=ct.index, columns=ct.columns,
)

# ── Clustermap ───────────────────────────────────────────────────────────────
print("Building clustermap…")
FONT = 17
n_topics   = data_z.shape[0]
fig_width  = 11.7   # gives ~8 in heatmap width after dendrogram + shrink
# Make the heatmap area square:
#   effective heatmap width  = (1 - dendro_ratio) * shrink * fig_width
#   effective heatmap height = (1 - colors_ratio) * fig_height
_dendro = 0.12; _shrink = 0.78; _colors = 0.03
fig_height = round(fig_width * (1 - _dendro) * _shrink / (1 - _colors), 1)

g = sns.clustermap(
    data_z,
    method="average",
    metric="euclidean",
    row_cluster=True,
    col_cluster=False,
    col_colors=col_colors,
    cmap="RdBu_r",
    center=0,
    vmin=-3, vmax=3,
    linewidths=0,
    xticklabels=False,
    yticklabels=True,
    figsize=(fig_width, fig_height),
    dendrogram_ratio=(0.12, 0),   # row dendro 12% width; no col dendro
    colors_ratio=0.03,
    cbar_pos=None,                # we'll draw our own legend panel
)

# Topic label font
g.ax_heatmap.set_yticklabels(
    g.ax_heatmap.get_yticklabels(),
    fontsize=FONT, rotation=0,
)
g.ax_heatmap.set_ylabel("", fontsize=FONT)
g.ax_heatmap.set_xlabel("Cells", fontsize=FONT)

# Annotation bar tick labels
for ax in [g.ax_col_colors]:
    ax.tick_params(labelsize=FONT)

# ── Shrink clustermap to the left to free space for legends ──────────────────
# This shifts all clustermap axes so they only occupy the left 78% of the figure
for ax in g.fig.axes:
    bb = ax.get_position()
    ax.set_position([bb.x0 * 0.78, bb.y0, bb.width * 0.78, bb.height])

# ── Build legend panel in the freed right space ───────────────────────────────
# Coordinates are in figure fraction; legends start at x=0.80
LX = 0.85    # left edge of legend column
LW = 0.12    # width of legend column

# ── 1. Colorbar ──────────────────────────────────────────────────────────────
cbar_ax = g.fig.add_axes([LX, 0.72, 0.018, 0.20])
norm = mcolors.Normalize(vmin=-3, vmax=3)
cb = mcolorbar.ColorbarBase(
    cbar_ax, cmap=plt.cm.RdBu_r, norm=norm,
    orientation="vertical",
)
cb.set_label("z-score", fontsize=FONT - 1)
cb.ax.tick_params(labelsize=FONT - 2)

# ── 2. Cell type legend ───────────────────────────────────────────────────────
ct_patches = [mpatches.Patch(color=cell_type_colors[k], label=k)
              for k in cell_type_order if k in meta["cell_type"].values]
leg_ax = g.fig.add_axes([LX, 0.0, LW, 1.0])
leg_ax.set_axis_off()
leg1 = leg_ax.legend(
    handles=ct_patches, title="Cell type",
    loc="upper left", bbox_to_anchor=(0, 0.62),
    bbox_transform=leg_ax.transAxes,
    frameon=True, fontsize=FONT - 1, title_fontsize=FONT,
    borderpad=0.6,
)
leg_ax.add_artist(leg1)

# ── 3. Condition legend ───────────────────────────────────────────────────────
cond_patches = [mpatches.Patch(color=condition_colors[k], label=k)
                for k in condition_order if k in meta["condition"].values]
leg_ax.legend(
    handles=cond_patches, title="Condition",
    loc="upper left", bbox_to_anchor=(0, 0.40),
    bbox_transform=leg_ax.transAxes,
    frameon=True, fontsize=FONT - 1, title_fontsize=FONT,
    borderpad=0.6,
)

# ── Save ─────────────────────────────────────────────────────────────────────
out_pdf = os.path.join(FIG, "cell_topic_heatmap_custom.pdf")
out_png = os.path.join(FIG, "cell_topic_heatmap_custom.png")
g.fig.savefig(out_pdf, bbox_inches="tight", dpi=150)
g.fig.savefig(out_png, bbox_inches="tight", dpi=150)
plt.close("all")
print(f"Saved:\n  {out_pdf}\n  {out_png}")
