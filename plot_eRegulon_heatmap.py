#!/usr/bin/env python3
"""
plot_eRegulon_heatmap.py — eRegulon activity heatmap across individual cells.

Layout mirrors cell_topic_heatmap.py:
  - Rows = top differentially active eRegulons (clustered)
  - Columns = cells sorted by cell type then condition (WT→KO), not clustered
  - Annotation bars: Cell type + Condition (same palettes)
  - RdBu_r colormap, z-scored per eRegulon
  - All legends stacked on the right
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
DIFF = os.path.join(BASE, "output/diff_eregulon")
FIG  = os.path.join(BASE, "figures/scenicplus/KO_vs_WT")
os.makedirs(FIG, exist_ok=True)

# ── Load cell-level eRegulon scores ───────────────────────────────────────────
print("Loading cell-level eRegulon scores…")
with open(os.path.join(DIFF, "cell_eregulon_scores.pkl"), "rb") as f:
    scores_df = pickle.load(f)   # 2029 cells × 262 eRegulons

# Load cell metadata
import scipy.io
rna_meta = pd.read_csv(os.path.join(BASE, "data/RNA/metadata.csv")).set_index("barcode")
rna_meta["condition"] = rna_meta["condition"].map({"KO3": "KO", "WT2": "WT"}).fillna(rna_meta["condition"])

scores_df = scores_df.loc[scores_df.index.isin(rna_meta.index)]
meta = rna_meta.loc[scores_df.index, ["cell_type", "condition"]]

# ── Select top differentially active eRegulons ────────────────────────────────
print("Selecting top differentially active eRegulons…")
diff_df = pd.read_csv(os.path.join(DIFF, "diff_eRegulon_all_KOvWT.csv"))
sig_df  = diff_df[(diff_df["padj"] < 0.05) & (diff_df["log2FC"].abs() > 0.3)]

# Pick top eRegulons: max |log2FC| across cell types, keep top 50
top_er_score = sig_df.groupby("eRegulon")["log2FC"].apply(lambda x: x.abs().max())
top_er = top_er_score.nlargest(50).index.tolist()

# Subset scores to top eRegulons that are in the score columns
top_er = [e for e in top_er if e in scores_df.columns]
if len(top_er) == 0:
    # Fallback: top 50 by variance
    top_er = scores_df.var(axis=0).nlargest(50).index.tolist()
print(f"Using {len(top_er)} eRegulons")

scores_top = scores_df[top_er].T   # eRegulons × cells

# ── Palettes (same as cell_topic_heatmap) ────────────────────────────────────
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

# ── Sort columns: cell type first, then condition ─────────────────────────────
sort_key = meta.assign(
    ct_rank=meta["cell_type"].map({c: i for i, c in enumerate(cell_type_order)}),
    cond_rank=meta["condition"].map({"WT": 0, "KO": 1}),
).sort_values(["ct_rank", "cond_rank"]).index
scores_top = scores_top[sort_key]
col_colors = col_colors.loc[sort_key]

# ── Shorten row labels: remove _(Ng) suffix and _extended ────────────────────
def shorten_label(s):
    import re
    s = s.replace("_extended", "")
    s = re.sub(r"_\(\d+[gr]\)$", "", s)
    return s

scores_top.index = [shorten_label(i) for i in scores_top.index]

# ── Z-score per eRegulon ──────────────────────────────────────────────────────
data_z = pd.DataFrame(
    zscore(scores_top.values, axis=1),
    index=scores_top.index, columns=scores_top.columns,
)

# ── Clustermap ────────────────────────────────────────────────────────────────
print("Building clustermap…")
FONT = 14
n_er = data_z.shape[0]
fig_height = max(18, n_er * 0.38)
fig_width  = 22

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
    dendrogram_ratio=(0.12, 0),
    colors_ratio=0.03,
    cbar_pos=None,
)

g.ax_heatmap.set_yticklabels(
    g.ax_heatmap.get_yticklabels(),
    fontsize=FONT, rotation=0,
)
g.ax_heatmap.set_ylabel("", fontsize=FONT)
g.ax_heatmap.set_xlabel("Cells", fontsize=FONT)

for ax in [g.ax_col_colors]:
    ax.tick_params(labelsize=FONT)

# ── Shrink clustermap to free space for legends ───────────────────────────────
for ax in g.fig.axes:
    bb = ax.get_position()
    ax.set_position([bb.x0 * 0.78, bb.y0, bb.width * 0.78, bb.height])

# ── Legend panel ──────────────────────────────────────────────────────────────
LX = 0.85
LW = 0.12

# 1. Colorbar
cbar_ax = g.fig.add_axes([LX, 0.72, 0.018, 0.20])
norm = mcolors.Normalize(vmin=-3, vmax=3)
cb = mcolorbar.ColorbarBase(
    cbar_ax, cmap=plt.cm.RdBu_r, norm=norm, orientation="vertical",
)
cb.set_label("z-score", fontsize=FONT - 1)
cb.ax.tick_params(labelsize=FONT - 2)

# 2. Cell type legend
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

# 3. Condition legend
cond_patches = [mpatches.Patch(color=condition_colors[k], label=k)
                for k in condition_order if k in meta["condition"].values]
leg_ax.legend(
    handles=cond_patches, title="Condition",
    loc="upper left", bbox_to_anchor=(0, 0.40),
    bbox_transform=leg_ax.transAxes,
    frameon=True, fontsize=FONT - 1, title_fontsize=FONT,
    borderpad=0.6,
)

# ── Save ──────────────────────────────────────────────────────────────────────
out_pdf = os.path.join(FIG, "eRegulon_heatmap_top50_KOvWT.pdf")
out_png = os.path.join(FIG, "eRegulon_heatmap_top50_KOvWT.png")
g.fig.savefig(out_pdf, bbox_inches="tight", dpi=150)
g.fig.savefig(out_png, bbox_inches="tight", dpi=150)
plt.close("all")
print(f"Saved:\n  {out_pdf}\n  {out_png}")
