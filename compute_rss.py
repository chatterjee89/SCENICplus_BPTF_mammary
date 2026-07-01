#!/usr/bin/env python3
"""
compute_rss.py — Compute Regulon Specificity Scores (RSS) from metacell AUC scores.

RSS = 1 - Jensen-Shannon divergence between the eRegulon AUC distribution
(normalized to sum to 1) and the cell-type membership indicator (normalized).
"""

import os, pickle, logging, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import jensenshannon
warnings.filterwarnings("ignore")
warnings._filters_mutated = lambda: None

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT  = os.path.join(BASE, "output/scenicplus")
FIG  = os.path.join(BASE, "figures/scenicplus/rss")
os.makedirs(FIG, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("RSS")

def savefig(fig, base):
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  Saved: {os.path.basename(base)}")

# ── Load scores and metadata ──────────────────────────────────────────────────
log.info("Loading eRegulon scores and cell metadata…")
with open(os.path.join(OUT, "eregulon_scores.pkl"), "rb") as f:
    er_scores = pickle.load(f)

with open(os.path.join(OUT, "scplus_obj.pkl"), "rb") as f:
    scplus_obj = pickle.load(f)

cell_meta = scplus_obj.metadata_cell  # index = metacell names, column = cell_type
CELL_TYPES = sorted(cell_meta["cell_type"].unique())
log.info(f"Metacells: {len(cell_meta)}  Cell types: {CELL_TYPES}")

CT_COLORS = {"BMyo": "#1f77b4", "BL": "#ff7f0e", "LHS": "#2ca02c", "LASPs": "#d62728"}

def compute_rss(score_df, cell_meta):
    """Compute RSS matrix: eRegulons × cell types."""
    common = score_df.index.intersection(cell_meta.index)
    sc_df  = score_df.loc[common]
    ct_ser = cell_meta.loc[common, "cell_type"]
    cell_types = sorted(ct_ser.unique())

    # Clip negatives to zero (AUC scores must be non-negative)
    sc_arr = sc_df.values.clip(min=0).astype(float)

    rss_vals = {}
    for ct in cell_types:
        ct_mask = (ct_ser == ct).values.astype(float)
        # Normalize to distributions (sum = 1; avoid zeros)
        q = ct_mask / ct_mask.sum()
        rss_row = []
        for j in range(sc_arr.shape[1]):
            col = sc_arr[:, j]
            col_sum = col.sum()
            if col_sum <= 0:
                rss_row.append(0.0)
                continue
            p = col / col_sum
            # JSD returns 0..1; RSS = 1 - JSD
            jsd = jensenshannon(p, q, base=2)
            rss_row.append(float(1.0 - jsd))
        rss_vals[ct] = rss_row

    return pd.DataFrame(rss_vals, index=sc_df.columns)

# ── Compute for each score type ───────────────────────────────────────────────
for score_key, score_df in er_scores.items():
    if score_df.empty:
        log.warning(f"Empty score dataframe for {score_key} — skipping.")
        continue
    log.info(f"Computing RSS for {score_key} ({score_df.shape})…")
    rss_df = compute_rss(score_df, cell_meta)
    log.info(f"  RSS shape: {rss_df.shape}")

    csv_path = os.path.join(OUT, f"RSS_{score_key.replace('/', '_').replace(' ','_')}.csv")
    rss_df.to_csv(csv_path)
    log.info(f"  Saved: {csv_path}")

    # Heatmap — top 20 per cell type
    top_per_ct = set()
    for ct in rss_df.columns:
        top_per_ct.update(rss_df[ct].nlargest(20).index)
    rss_top = rss_df.loc[list(top_per_ct)]

    fig, ax = plt.subplots(figsize=(max(4, len(rss_df.columns) * 1.2),
                                     min(30, len(rss_top) * 0.28 + 2)))
    sns.heatmap(rss_top.T, cmap="RdYlGn", ax=ax,
                linewidths=0.3, linecolor="white",
                xticklabels=True, yticklabels=True, vmin=0, vmax=1)
    ax.set_title(f"RSS ({score_key})\nTop 20 eRegulons per cell type", fontsize=9)
    ax.tick_params(labelsize=7)
    plt.tight_layout()
    fname = f"RSS_heatmap_{score_key.replace('/', '_').replace(' ','_')}"
    savefig(fig, os.path.join(FIG, fname))

    # Bar charts per cell type
    for ct in rss_df.columns:
        top20 = rss_df[ct].nlargest(20).sort_values()
        fig, ax = plt.subplots(figsize=(5, 6))
        top20.plot.barh(ax=ax, color=CT_COLORS.get(ct, "steelblue"))
        ax.set_xlabel("RSS")
        ax.set_title(f"Top 20 eRegulons — {ct}", fontsize=10)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, f"RSS_{ct}_{score_key.replace('/', '_')}"))

log.info("RSS computation complete.")
log.info(f"Figures saved to: {FIG}")
