#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
06_differential_topics.py — Differential topic activity: KO vs WT per cell type.

For each cisTopic topic × cell type: Mann-Whitney U test comparing KO vs WT
cell-level topic scores. Outputs:
  - Heatmap: topics × cell types, log2FC (KO/WT), annotated with top TFs
  - Volcano-style bubble plot per cell type
  - Top-TF bar charts for KO-gained and WT-gained topics per cell type
  - CSV of all results
"""

import os, pickle, dill, logging, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT  = os.path.join(BASE, "output/diff_topics")
FIG  = os.path.join(BASE, "figures/cistopic/KO_vs_WT")
for d in [OUT, FIG]:
    os.makedirs(d, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("06_diff_topics")

CELL_TYPES = ["BMyo", "BL", "LASPs", "LHS"]
cell_type_colors = {
    "BL":    "#4E79A7",
    "BMyo":  "#F28E2B",
    "LASPs": "#59A14F",
    "LHS":   "#E15759",
}
condition_colors = {"WT": "#2196A6", "KO": "#D64E12"}

def savefig(fig, base):
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  Saved: {os.path.basename(base)}")

# ── 1. Load data ──────────────────────────────────────────────────────────────
log.info("Loading cisTopic object…")
with open(os.path.join(BASE, "output/cistopic/cistopic_obj.pkl"), "rb") as f:
    cobj = pickle.load(f)

cell_topic = cobj.selected_model.cell_topic.T  # cells × topics
meta = cobj.cell_data[["cell_type", "condition"]].copy()
meta["condition"] = meta["condition"].astype(str).replace({"KO3": "KO", "WT2": "WT"})

log.info(f"Cells: {len(cell_topic)}, Topics: {cell_topic.shape[1]}")
log.info(f"Conditions: {meta['condition'].value_counts().to_dict()}")

# ── 2. Load TF-topic NES for annotation ───────────────────────────────────────
log.info("Loading TF–topic NES matrix…")
nes_path = os.path.join(BASE, "output/cistopic/TF_topic_NES_matrix.csv")
nes_matrix = pd.read_csv(nes_path, index_col=0)  # TFs × topics

def top_tfs_for_topic(topic, n=3):
    if topic not in nes_matrix.columns:
        return ""
    col = nes_matrix[topic]
    top = col[col > 0].nlargest(n)
    return ", ".join(top.index.tolist())

# ── 3. Differential topic analysis per cell type ──────────────────────────────
log.info("Running differential topic analysis (KO vs WT per cell type)…")

results = []
for ct in CELL_TYPES:
    ct_cells = meta[meta["cell_type"] == ct].index
    ct_cells = ct_cells.intersection(cell_topic.index)
    wt_idx = meta.loc[ct_cells][meta.loc[ct_cells, "condition"] == "WT"].index
    ko_idx = meta.loc[ct_cells][meta.loc[ct_cells, "condition"] == "KO"].index

    if len(wt_idx) < 3 or len(ko_idx) < 3:
        log.warning(f"  {ct}: too few cells (WT={len(wt_idx)}, KO={len(ko_idx)})")
        continue
    log.info(f"  {ct}: {len(wt_idx)} WT, {len(ko_idx)} KO cells")

    for topic in cell_topic.columns:
        wt_v = cell_topic.loc[wt_idx, topic].values
        ko_v = cell_topic.loc[ko_idx, topic].values
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        log2fc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        results.append({
            "topic": topic,
            "cell_type": ct,
            "mean_KO": ko_v.mean(),
            "mean_WT": wt_v.mean(),
            "log2FC": log2fc,
            "pval": pval,
        })

diff_df = pd.DataFrame(results)

# FDR correction per cell type
padj_all = []
for ct in diff_df["cell_type"].unique():
    sub = diff_df[diff_df["cell_type"] == ct].copy()
    _, padj, _, _ = multipletests(sub["pval"].fillna(1), method="fdr_bh")
    sub["padj"] = padj
    padj_all.append(sub)
diff_df = pd.concat(padj_all, ignore_index=True)
diff_df["-log10padj"] = -np.log10(diff_df["padj"].clip(lower=1e-10))

# Annotate with topic number and top TFs
diff_df["topic_num"] = diff_df["topic"].str.replace("Topic", "").astype(int)
diff_df["top_TFs"] = diff_df["topic"].apply(top_tfs_for_topic)
diff_df = diff_df.sort_values(["cell_type", "topic_num"])

diff_df.to_csv(os.path.join(OUT, "diff_topics_KOvWT.csv"), index=False)
log.info(f"Results: {len(diff_df)} tests saved")

FDR_THR = 0.05
LFC_THR = 0.3
sig = diff_df[(diff_df["padj"] < FDR_THR) & (diff_df["log2FC"].abs() > LFC_THR)]
log.info(f"Significant: {len(sig)} (FDR<{FDR_THR}, |log2FC|>{LFC_THR})")
for ct in CELL_TYPES:
    s = sig[sig["cell_type"] == ct]
    n_ko = (s["log2FC"] > 0).sum()
    n_wt = (s["log2FC"] < 0).sum()
    log.info(f"  {ct}: {len(s)} sig  ({n_ko} KO-gained, {n_wt} WT-gained)")

# ── 4. Heatmap: topics × cell types, log2FC ──────────────────────────────────
log.info("Plotting differential topic heatmap…")

pivot_lfc  = diff_df.pivot(index="topic", columns="cell_type", values="log2FC")
pivot_padj = diff_df.pivot(index="topic", columns="cell_type", values="padj")
pivot_lfc  = pivot_lfc.reindex(columns=CELL_TYPES)
pivot_padj = pivot_padj.reindex(columns=CELL_TYPES)

# Sort rows by topic number
topic_order = sorted(pivot_lfc.index, key=lambda t: int(t.replace("Topic", "")))
pivot_lfc  = pivot_lfc.loc[topic_order]
pivot_padj = pivot_padj.loc[topic_order]

# Build row labels with top TFs
row_labels = [
    f"{t}  [{top_tfs_for_topic(t, 2)}]" for t in topic_order
]

vmax = max(abs(pivot_lfc.values.max()), abs(pivot_lfc.values.min()), 0.5)

fig, ax = plt.subplots(figsize=(5.5, max(8, len(topic_order) * 0.38 + 1.5)))
sns.heatmap(
    pivot_lfc,
    cmap="RdBu_r", center=0, vmin=-vmax, vmax=vmax,
    ax=ax, linewidths=0.4, linecolor="white",
    xticklabels=True, yticklabels=row_labels,
    annot=False,
)

# Dot overlay for significant cells
for i, topic in enumerate(topic_order):
    for j, ct in enumerate(CELL_TYPES):
        p = pivot_padj.loc[topic, ct]
        if pd.notna(p) and p < FDR_THR:
            lfc = pivot_lfc.loc[topic, ct]
            if abs(lfc) > LFC_THR:
                ax.text(j + 0.5, i + 0.5, "*", ha="center", va="center",
                        fontsize=10, color="black", fontweight="bold")

ax.set_title("Differential topic activity\n(KO vs WT, * FDR<0.05)", fontsize=10)
ax.set_xlabel("Cell type", fontsize=9)
ax.set_ylabel("Topic  [top TFs]", fontsize=9)
ax.tick_params(axis="y", labelsize=7)
ax.tick_params(axis="x", labelsize=9)
plt.tight_layout()
savefig(fig, os.path.join(FIG, "diff_topic_heatmap_KOvWT"))

# ── 5. Per-cell-type volcano plots (style: PLZF-like) ────────────────────────
log.info("Plotting per-cell-type topic volcanos…")

try:
    from adjustText import adjust_text
    HAS_ADJUSTTEXT = True
except ImportError:
    HAS_ADJUSTTEXT = False

def make_topic_volcano(sub, ct):
    sub = sub.copy()
    sub["color"] = "NS"
    sub.loc[(sub["log2FC"] > LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "KO"
    sub.loc[(sub["log2FC"] < -LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "WT"
    pal = {"KO": condition_colors["KO"], "WT": condition_colors["WT"], "NS": "#cccccc"}
    n_ko = (sub["color"] == "KO").sum()
    n_wt = (sub["color"] == "WT").sum()

    fig, ax = plt.subplots(figsize=(5, 4.5))
    for cat, grp in sub.groupby("color"):
        ax.scatter(grp["log2FC"], grp["-log10padj"],
                   c=pal[cat], s=60 if cat != "NS" else 25,
                   alpha=0.85 if cat != "NS" else 0.4,
                   linewidths=0, zorder=2 if cat != "NS" else 1)

    ax.axvline(LFC_THR,  linestyle="--", color="#888888", linewidth=0.5)
    ax.axvline(-LFC_THR, linestyle="--", color="#888888", linewidth=0.5)
    ax.axhline(-np.log10(FDR_THR), linestyle="--", color="#888888", linewidth=0.5)

    # Label significant topics with topic number + top TF
    sig_sub = sub[sub["color"] != "NS"].nlargest(15, "-log10padj")
    texts = []
    for _, row in sig_sub.iterrows():
        tf_str = top_tfs_for_topic(row["topic"], 1)
        lbl = f"T{row['topic_num']}" + (f"\n{tf_str}" if tf_str else "")
        t = ax.text(row["log2FC"], row["-log10padj"], lbl,
                    fontsize=6.5, ha="center", va="bottom")
        texts.append(t)
    if HAS_ADJUSTTEXT and texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="gray", lw=0.4))

    ax.annotate(f"KO-gained: {n_ko}   WT-gained: {n_wt}",
                xy=(1, 1), xycoords="axes fraction",
                ha="right", va="top", fontsize=7, color="#666666")

    ax.set_xlabel("log2FC topic score (KO / WT)", fontsize=9)
    ax.set_ylabel("-log10(FDR)", fontsize=9)
    ax.set_title(ct, fontsize=10, fontweight="bold",
                 color=cell_type_colors.get(ct, "black"))
    sns.despine(ax=ax)
    ax.grid(False)
    plt.tight_layout()
    return fig

for ct in CELL_TYPES:
    sub = diff_df[diff_df["cell_type"] == ct]
    if sub.empty:
        continue
    fig = make_topic_volcano(sub, ct)
    savefig(fig, os.path.join(FIG, f"diff_topic_volcano_{ct}_KOvWT"))

# ── 6. Combined 2×2 volcano ───────────────────────────────────────────────────
log.info("Plotting combined 2×2 topic volcano…")
fig, axes = plt.subplots(2, 2, figsize=(10, 9))
axes = axes.flatten()
for i, ct in enumerate(CELL_TYPES):
    sub = diff_df[diff_df["cell_type"] == ct].copy()
    sub["color"] = "NS"
    sub.loc[(sub["log2FC"] > LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "KO"
    sub.loc[(sub["log2FC"] < -LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "WT"
    pal = {"KO": condition_colors["KO"], "WT": condition_colors["WT"], "NS": "#cccccc"}

    for cat, grp in sub.groupby("color"):
        axes[i].scatter(grp["log2FC"], grp["-log10padj"],
                        c=pal[cat], s=45 if cat != "NS" else 18,
                        alpha=0.85 if cat != "NS" else 0.4, linewidths=0)
    axes[i].axvline(LFC_THR,  linestyle="--", color="gray", lw=0.5)
    axes[i].axvline(-LFC_THR, linestyle="--", color="gray", lw=0.5)
    axes[i].axhline(-np.log10(FDR_THR), linestyle="--", color="gray", lw=0.5)

    sig_sub = sub[sub["color"] != "NS"].nlargest(8, "-log10padj")
    for _, row in sig_sub.iterrows():
        tf_str = top_tfs_for_topic(row["topic"], 1)
        lbl = f"T{row['topic_num']}" + (f"/{tf_str}" if tf_str else "")
        axes[i].annotate(lbl, (row["log2FC"], row["-log10padj"]),
                         fontsize=5.5, ha="center", va="bottom")

    n_ko = (sub["color"] == "KO").sum()
    n_wt = (sub["color"] == "WT").sum()
    axes[i].set_title(f"{ct}  |  KO={n_ko}  WT={n_wt}",
                      fontsize=9, color=cell_type_colors.get(ct, "black"),
                      fontweight="bold")
    axes[i].set_xlabel("log2FC topic score", fontsize=8)
    axes[i].set_ylabel("-log10(FDR)", fontsize=8)
    sns.despine(ax=axes[i])

fig.suptitle("Differential topic activity: KO vs WT per cell type",
             fontsize=12, fontweight="bold")
plt.tight_layout()
savefig(fig, os.path.join(FIG, "diff_topic_2x2_KOvWT"))

# ── 7. Top-TF bar charts for KO-gained vs WT-gained topics ───────────────────
log.info("Plotting top-TF bar charts for differential topics…")

for ct in CELL_TYPES:
    sub = diff_df[(diff_df["cell_type"] == ct) & (diff_df["padj"] < FDR_THR)].copy()
    ko_topics = sub[sub["log2FC"] > LFC_THR].nlargest(10, "log2FC")
    wt_topics = sub[sub["log2FC"] < -LFC_THR].nsmallest(10, "log2FC")

    if ko_topics.empty and wt_topics.empty:
        continue

    for group_label, group_df, color in [
        ("KO-gained", ko_topics, condition_colors["KO"]),
        ("WT-gained", wt_topics, condition_colors["WT"]),
    ]:
        if group_df.empty:
            continue
        # Collect all TF-NES pairs for these topics, sum NES per TF
        tf_nes = {}
        for topic in group_df["topic"]:
            if topic not in nes_matrix.columns:
                continue
            col = nes_matrix[topic]
            for tf, nes_val in col[col > 3].items():
                tf_nes[tf] = tf_nes.get(tf, 0) + nes_val

        if not tf_nes:
            continue
        tf_ser = pd.Series(tf_nes).nlargest(20).sort_values()

        fig, ax = plt.subplots(figsize=(5, max(3, len(tf_ser) * 0.32 + 1)))
        tf_ser.plot.barh(ax=ax, color=color, alpha=0.85)
        ax.set_xlabel("Cumulative NES across differential topics", fontsize=9)
        ax.set_title(f"{ct} — TFs enriched in {group_label} topics\n(FDR<{FDR_THR})",
                     fontsize=9)
        ax.tick_params(labelsize=8)
        sns.despine(ax=ax)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, f"TF_bar_{ct}_{group_label.replace('-', '_')}_KOvWT"))

log.info("Done.")
log.info(f"Results: {OUT}")
log.info(f"Figures: {FIG}")
