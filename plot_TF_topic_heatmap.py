#!/usr/bin/env python3
"""
plot_TF_topic_heatmap.py — TF × Topic NES heatmap.

For each topic, pycisTarget enriched TF motifs and reported NES scores.
This script builds a TF × Topic matrix (max NES per TF per topic) and
visualises it as a clustermap with column annotations showing the dominant
cell type and condition for each topic.

Style mirrors cell_topic_heatmap.py (same palettes, legend layout).
"""

import os, pickle, dill
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colorbar as mcolorbar
import matplotlib.colors as mcolors
import seaborn as sns
import warnings
warnings.filterwarnings("ignore")

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
FIG  = os.path.join(BASE, "figures/cistopic")
os.makedirs(FIG, exist_ok=True)

# ── Palettes (same as cell_topic_heatmap) ────────────────────────────────────
cell_type_order  = ["BL", "BMyo", "LASPs", "LHS"]
condition_order  = ["WT", "KO"]

cell_type_colors = {
    "BL":    "#4E79A7",
    "BMyo":  "#F28E2B",
    "LASPs": "#59A14F",
    "LHS":   "#E15759",
}
condition_colors = {"WT": "#2196A6", "KO": "#D64E12"}

# ── 1. Build TF × Topic NES matrix ───────────────────────────────────────────
print("Loading pycisTarget motif enrichment results…")
with open(os.path.join(BASE, "output/cistarget/combined_menr.pkl"), "rb") as f:
    menr = dill.load(f)

def parse_tfs(cell):
    if pd.isna(cell) or not str(cell).strip():
        return []
    return [t.strip() for t in str(cell).split(",") if t.strip()]

# Collect NES per (TF, topic) — keep max over all motifs
records = []
for menr_key, menr_val in menr.items():
    # key format: CTX_Topic{N}_All
    topic = menr_key.replace("CTX_", "").replace("_All", "")
    result = menr_val.get("regions")
    if result is None:
        continue
    me = result.motif_enrichment
    if me.empty or "NES" not in me.columns:
        continue
    for _, row in me.iterrows():
        nes = float(row["NES"])
        for tf in parse_tfs(row.get("Direct_annot", "")):
            records.append({"TF": tf, "topic": topic, "NES": nes, "source": "direct"})
        # Include orthology only where no direct annotation
        if not parse_tfs(row.get("Direct_annot", "")):
            for tf in parse_tfs(row.get("Orthology_annot", "")):
                records.append({"TF": tf, "topic": topic, "NES": nes, "source": "orthology"})

df_records = pd.DataFrame(records)
print(f"  Raw TF–topic records: {len(df_records)}, unique TFs: {df_records['TF'].nunique()}")

# Pivot: TF × topic, value = max NES
nes_matrix = (
    df_records.groupby(["TF", "topic"])["NES"].max()
    .unstack(fill_value=0)
)

# Sort columns numerically (Topic1 … Topic30)
def topic_num(s):
    return int(s.replace("Topic", ""))
nes_matrix = nes_matrix[sorted(nes_matrix.columns, key=topic_num)]

print(f"  NES matrix: {nes_matrix.shape[0]} TFs × {nes_matrix.shape[1]} topics")

# ── 2. Filter TFs ─────────────────────────────────────────────────────────────
# Keep top 60 TFs by max NES across all topics
TOP_N = 60
nes_matrix = nes_matrix.loc[nes_matrix.max(axis=1).nlargest(TOP_N).index]
print(f"  After top-{TOP_N} filter: {len(nes_matrix)} TFs")

# ── 3. Topic → cell_type × condition annotation ──────────────────────────────
print("Computing topic–(cell type × condition) associations…")
with open(os.path.join(BASE, "output/cistopic/cistopic_obj.pkl"), "rb") as f:
    cobj = pickle.load(f)

cell_topic = cobj.selected_model.cell_topic   # topics × cells
meta       = cobj.cell_data[["cell_type", "condition"]].copy()
meta["condition"] = meta["condition"].astype(str).replace({"KO3": "KO", "WT2": "WT"})
meta["group"] = meta["cell_type"] + "_" + meta["condition"]

# Average topic weight per cell_type × condition group
group_avg = (
    cell_topic.T
    .join(meta["group"])
    .groupby("group")
    .mean()
    .T
)   # topics × 8 groups

# Dominant group per topic
dominant_group = group_avg.idxmax(axis=1).reindex(nes_matrix.columns)
dominant_ct    = dominant_group.str.split("_").str[0]
dominant_cond  = dominant_group.str.split("_").str[1]

# Column annotation DataFrame
col_colors = pd.DataFrame({
    "Cell type": dominant_ct.map(cell_type_colors),
    "Condition": dominant_cond.map(condition_colors),
}, index=nes_matrix.columns)

# ── 4. Sort topics: cell type first, then condition ───────────────────────────
ct_rank   = {c: i for i, c in enumerate(cell_type_order)}
cond_rank = {"WT": 0, "KO": 1}

topic_order = (
    pd.DataFrame({"ct": dominant_ct, "cond": dominant_cond})
    .assign(
        ct_r=lambda x: x["ct"].map(ct_rank),
        cd_r=lambda x: x["cond"].map(cond_rank),
    )
    .sort_values(["ct_r", "cd_r"])
    .index
)

nes_matrix  = nes_matrix[topic_order]
col_colors  = col_colors.loc[topic_order]

# Rename columns to short labels for display
nes_display = nes_matrix.copy()
nes_display.columns = [
    f"T{topic_num(t)}" for t in nes_display.columns
]
col_colors_display = col_colors.copy()
col_colors_display.index = nes_display.columns

# ── 5. Clustermap ─────────────────────────────────────────────────────────────
print("Building clustermap…")
FONT       = 14
n_tfs      = nes_display.shape[0]
fig_height = max(14, n_tfs * 0.38)
fig_width  = 22

g = sns.clustermap(
    nes_display,
    method="average",
    metric="euclidean",
    row_cluster=True,
    col_cluster=False,
    col_colors=col_colors_display,
    cmap="YlOrRd",
    vmin=0,
    vmax=nes_display.values.max(),
    linewidths=0,
    xticklabels=True,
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
g.ax_heatmap.set_xticklabels(
    g.ax_heatmap.get_xticklabels(),
    fontsize=FONT - 2, rotation=90,
)
g.ax_heatmap.set_ylabel("", fontsize=FONT)
g.ax_heatmap.set_xlabel("Topic", fontsize=FONT)

for ax in [g.ax_col_colors]:
    ax.tick_params(labelsize=FONT)

# ── Shrink axes to free legend space ─────────────────────────────────────────
for ax in g.fig.axes:
    bb = ax.get_position()
    ax.set_position([bb.x0 * 0.78, bb.y0, bb.width * 0.78, bb.height])

# ── Legend panel ──────────────────────────────────────────────────────────────
LX = 0.85
LW = 0.12

# 1. Colorbar (NES)
cbar_ax = g.fig.add_axes([LX, 0.72, 0.018, 0.20])
vmax_val = float(nes_display.values.max())
norm = mcolors.Normalize(vmin=0, vmax=vmax_val)
cb = mcolorbar.ColorbarBase(
    cbar_ax, cmap=plt.cm.YlOrRd, norm=norm, orientation="vertical",
)
cb.set_label("NES", fontsize=FONT - 1)
cb.ax.tick_params(labelsize=FONT - 2)

# 2. Cell type legend
ct_patches = [mpatches.Patch(color=cell_type_colors[k], label=k)
              for k in cell_type_order]
leg_ax = g.fig.add_axes([LX, 0.0, LW, 1.0])
leg_ax.set_axis_off()
leg1 = leg_ax.legend(
    handles=ct_patches, title="Dominant cell type\n(KO vs WT)",
    loc="upper left", bbox_to_anchor=(0, 0.62),
    bbox_transform=leg_ax.transAxes,
    frameon=True, fontsize=FONT - 1, title_fontsize=FONT,
    borderpad=0.6,
)
leg_ax.add_artist(leg1)

# 3. Condition legend
cond_patches = [mpatches.Patch(color=condition_colors[k], label=k)
                for k in condition_order]
leg_ax.legend(
    handles=cond_patches, title="Condition",
    loc="upper left", bbox_to_anchor=(0, 0.40),
    bbox_transform=leg_ax.transAxes,
    frameon=True, fontsize=FONT - 1, title_fontsize=FONT,
    borderpad=0.6,
)

# ── Save ──────────────────────────────────────────────────────────────────────
out_pdf = os.path.join(FIG, "TF_topic_NES_heatmap.pdf")
out_png = os.path.join(FIG, "TF_topic_NES_heatmap.png")
g.fig.savefig(out_pdf, bbox_inches="tight", dpi=150)
g.fig.savefig(out_png, bbox_inches="tight", dpi=150)
plt.close("all")
print(f"Saved:\n  {out_pdf}\n  {out_png}")

# ── Also export the NES matrix as CSV ─────────────────────────────────────────
csv_path = os.path.join(BASE, "output/cistopic/TF_topic_NES_matrix.csv")
nes_matrix.to_csv(csv_path)
print(f"  Matrix: {csv_path}")

# ── Print top TF per topic ─────────────────────────────────────────────────────
print("\nTop TF per topic (by NES):")
for topic in nes_matrix.columns:
    col = nes_matrix[topic]
    top = col[col > 0].nlargest(3)
    if len(top):
        ct = dominant_ct.get(topic, "?")
        print(f"  {topic} ({ct}): {', '.join(f'{tf}={v:.2f}' for tf, v in top.items())}")
