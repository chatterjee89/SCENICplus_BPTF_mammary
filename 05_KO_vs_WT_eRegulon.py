#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
05_KO_vs_WT_eRegulon.py — Differential eRegulon activity: KO vs WT per cell type.

Metacells in scplus_obj are grouped by cell_type only (not condition), so we
score individual RNA cells against the eRegulon gene sets and run Mann-Whitney U
per cell type (KO3 vs WT2) to find condition-differential regulons.
"""

import os, sys, pickle, logging, warnings
import numpy as np
import pandas as pd
import scipy.io
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings("ignore")

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE     = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT      = os.path.join(BASE, "output/scenicplus")
DIFF     = os.path.join(BASE, "output/diff_eregulon")
FIG      = os.path.join(BASE, "figures/scenicplus/KO_vs_WT")
DATA_RNA = os.path.join(BASE, "data/RNA")
for d in [DIFF, FIG, os.path.join(FIG, "volcanos"), os.path.join(FIG, "heatmaps")]:
    os.makedirs(d, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("05_KO_vs_WT")

CELL_TYPES  = ["BMyo", "BL", "LHS", "LASPs"]
COND_COLORS = {"WT": "dodgerblue", "KO": "orangered"}
CT_COLORS   = {"BMyo": "#1f77b4", "BL": "#ff7f0e", "LHS": "#2ca02c", "LASPs": "#d62728"}
LFC_THR = 0.3
FDR_THR = 0.05
N_LABEL = 15

def savefig(fig, base):
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  Saved: {os.path.basename(base)}")

# ── 1. Load individual RNA cells ──────────────────────────────────────────────
log.info("Loading RNA data (individual cells)…")
counts   = scipy.io.mmread(os.path.join(DATA_RNA, "counts.mtx")).tocsr().T
genes    = [l.strip() for l in open(os.path.join(DATA_RNA, "genes.txt"))]
barcodes = [l.strip() for l in open(os.path.join(DATA_RNA, "barcodes.txt"))]
rna_meta = pd.read_csv(os.path.join(DATA_RNA, "metadata.csv")).set_index("barcode")

adata = sc.AnnData(
    X=counts,
    obs=rna_meta.loc[barcodes],
    var=pd.DataFrame(index=genes),
)
adata.var_names_make_unique()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# Map condition labels: KO3 → KO, WT2 → WT
adata.obs["condition"] = adata.obs["condition"].map({"KO3": "KO", "WT2": "WT"}).fillna(adata.obs["condition"])
log.info(f"RNA: {adata.shape[0]} cells × {adata.shape[1]} genes")
log.info(f"Cell types : {adata.obs['cell_type'].value_counts().to_dict()}")
log.info(f"Conditions : {adata.obs['condition'].value_counts().to_dict()}")

# ── 2. Build eRegulon gene sets ───────────────────────────────────────────────
log.info("Loading eRegulons…")
er_csv = os.path.join(OUT, "eregulons.csv")
if not os.path.exists(er_csv):
    log.error(f"Run 03_SCENIC_plus.py first: {er_csv}")
    sys.exit(1)
er_df = pd.read_csv(er_csv)

# Gene-based signatures only (Gene_signature_name contains target gene counts like _(Ng))
gene_sigs = er_df.groupby("Gene_signature_name")["Gene"].apply(set).to_dict()
log.info(f"Gene signatures: {len(gene_sigs)}")

all_genes_in_adata = set(adata.var_names)

# ── 3. Score individual cells ─────────────────────────────────────────────────
score_cache = os.path.join(DIFF, "cell_eregulon_scores.pkl")
if os.path.exists(score_cache):
    log.info("Loading cached cell-level eRegulon scores…")
    with open(score_cache, "rb") as f:
        scores_df = pickle.load(f)
else:
    log.info("Scoring individual cells against eRegulon gene sets (scanpy score_genes)…")
    adata_copy = adata.copy()
    score_dict = {}
    total = len(gene_sigs)
    for i, (sig_name, gene_set) in enumerate(gene_sigs.items()):
        valid_genes = list(gene_set & all_genes_in_adata)
        if len(valid_genes) < 3:
            continue
        try:
            sc.tl.score_genes(adata_copy, gene_list=valid_genes,
                              score_name="_tmp_score", use_raw=False)
            score_dict[sig_name] = adata_copy.obs["_tmp_score"].values.copy()
        except Exception as e:
            log.warning(f"  Scoring failed for {sig_name}: {e}")
        if (i + 1) % 50 == 0:
            log.info(f"  Scored {i+1}/{total} signatures")
    scores_df = pd.DataFrame(score_dict, index=adata.obs_names)
    with open(score_cache, "wb") as f:
        pickle.dump(scores_df, f)
    log.info(f"Saved cell-level scores: {score_cache}")

log.info(f"Cell-level scores: {scores_df.shape}")

# Attach metadata
cell_info = adata.obs[["cell_type", "condition"]].copy()
scores_df = scores_df.join(cell_info)

# ── 4. Differential analysis per cell type ────────────────────────────────────
def run_diff(scores, ct):
    sub = scores[scores["cell_type"] == ct].copy()
    sigs = [c for c in scores.columns if c not in ["cell_type", "condition"]]
    sub_sig = sub[sigs]
    wt = sub[sub["condition"] == "WT"].index
    ko = sub[sub["condition"] == "KO"].index
    if len(wt) < 3 or len(ko) < 3:
        log.warning(f"  {ct}: too few cells (WT={len(wt)}, KO={len(ko)})")
        return None
    log.info(f"  {ct}: {len(wt)} WT, {len(ko)} KO cells")
    results = []
    for er in sigs:
        wt_v = sub_sig.loc[wt, er].dropna()
        ko_v = sub_sig.loc[ko, er].dropna()
        if len(wt_v) < 3 or len(ko_v) < 3:
            continue
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        log2fc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        results.append({
            "eRegulon": er,
            "mean_KO": ko_v.mean(),
            "mean_WT": wt_v.mean(),
            "mean_diff": ko_v.mean() - wt_v.mean(),
            "log2FC": log2fc,
            "pval": pval,
            "cell_type": ct,
        })
    if not results:
        return None
    df = pd.DataFrame(results)
    _, padj, _, _ = multipletests(df["pval"].fillna(1), method="fdr_bh")
    df["padj"] = padj
    df["-log10padj"] = -np.log10(df["padj"].clip(lower=1e-10))
    return df.sort_values("padj")

log.info("Running differential eRegulon analysis…")
all_diff = []
for ct in CELL_TYPES:
    diff_df = run_diff(scores_df, ct)
    if diff_df is not None:
        all_diff.append(diff_df)
        fname = f"diff_eRegulon_{ct}_KOvWT.csv"
        diff_df.to_csv(os.path.join(DIFF, fname), index=False)

if not all_diff:
    log.warning("No differential results — check that RNA metadata includes 'condition'.")
    sys.exit(0)

all_diff_df = pd.concat(all_diff, ignore_index=True)
all_diff_df.to_csv(os.path.join(DIFF, "diff_eRegulon_all_KOvWT.csv"), index=False)
log.info(f"Differential eRegulons: {len(all_diff_df)} tests, {all_diff_df['cell_type'].nunique()} cell types")

# ── 5. Volcano plots ──────────────────────────────────────────────────────────
log.info("Plotting volcano plots…")

def make_volcano(df, title):
    df = df.dropna(subset=["log2FC", "padj"]).copy()
    df["color"] = "NS"
    df.loc[(df["log2FC"] > LFC_THR) & (df["padj"] < FDR_THR), "color"] = "KO-activated"
    df.loc[(df["log2FC"] < -LFC_THR) & (df["padj"] < FDR_THR), "color"] = "WT-activated"
    pal = {"KO-activated": "orangered", "WT-activated": "dodgerblue", "NS": "#cccccc"}
    sizes = {"KO-activated": 30, "WT-activated": 30, "NS": 8}
    alphas = {"KO-activated": 0.8, "WT-activated": 0.8, "NS": 0.3}
    fig, ax = plt.subplots(figsize=(5.5, 5))
    for cat, sub in df.groupby("color"):
        ax.scatter(sub["log2FC"], sub["-log10padj"],
                   c=pal[cat], s=sizes[cat], alpha=alphas[cat],
                   label=cat, linewidths=0, zorder=2 if cat != "NS" else 1)
    ax.axvline(LFC_THR,  linestyle="--", color="gray", linewidth=0.8)
    ax.axvline(-LFC_THR, linestyle="--", color="gray", linewidth=0.8)
    ax.axhline(-np.log10(FDR_THR), linestyle="--", color="gray", linewidth=0.8)
    sig = df[df["color"] != "NS"]
    top = sig.nlargest(N_LABEL // 2, "-log10padj")
    bot = sig.nsmallest(N_LABEL // 2, "log2FC").head(N_LABEL // 2)
    for _, row in pd.concat([top, bot]).drop_duplicates("eRegulon").iterrows():
        ax.annotate(row["eRegulon"], xy=(row["log2FC"], row["-log10padj"]),
                    fontsize=5.5, ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.5, linewidth=0))
    n_ko = (df["color"] == "KO-activated").sum()
    n_wt = (df["color"] == "WT-activated").sum()
    ax.set_xlabel("log2FC (KO / WT) eRegulon score", fontsize=9)
    ax.set_ylabel("-log10(FDR)", fontsize=9)
    ax.set_title(title, fontsize=10, fontweight="bold")
    ax.legend(
        labels=[f"KO-activated (n={n_ko})", f"WT-activated (n={n_wt})", "NS"],
        fontsize=7, markerscale=0.7,
    )
    plt.tight_layout()
    return fig

for ct in CELL_TYPES:
    sub = all_diff_df[all_diff_df["cell_type"] == ct]
    if sub.empty:
        continue
    fig = make_volcano(sub, f"{ct} — eRegulon score (KO vs WT)")
    savefig(fig, os.path.join(FIG, "volcanos", f"volcano_eRegulon_{ct}_KOvWT"))

# ── 6. Combined 2×2 volcano ───────────────────────────────────────────────────
log.info("Plotting combined 2×2 volcano…")
fig, axes = plt.subplots(2, 2, figsize=(10, 10))
axes = axes.flatten()
for i, ct in enumerate(CELL_TYPES):
    sub = all_diff_df[all_diff_df["cell_type"] == ct].dropna(subset=["log2FC", "padj"]).copy()
    if sub.empty:
        axes[i].set_visible(False)
        continue
    sub["color"] = "NS"
    sub.loc[(sub["log2FC"] > LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "KO"
    sub.loc[(sub["log2FC"] < -LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "WT"
    pal = {"KO": "orangered", "WT": "dodgerblue", "NS": "#cccccc"}
    for cat, s in sub.groupby("color"):
        axes[i].scatter(s["log2FC"], s["-log10padj"],
                        c=pal[cat], s=12 if cat == "NS" else 25,
                        alpha=0.3 if cat == "NS" else 0.8, linewidths=0)
    axes[i].axvline(LFC_THR, linestyle="--", color="gray", lw=0.7)
    axes[i].axvline(-LFC_THR, linestyle="--", color="gray", lw=0.7)
    axes[i].axhline(-np.log10(FDR_THR), linestyle="--", color="gray", lw=0.7)
    sig = sub[sub["color"] != "NS"].nlargest(8, "-log10padj")
    for _, row in sig.iterrows():
        axes[i].annotate(row["eRegulon"], (row["log2FC"], row["-log10padj"]),
                         fontsize=5, ha="center", va="bottom")
    n_ko = (sub["color"] == "KO").sum()
    n_wt = (sub["color"] == "WT").sum()
    axes[i].set_title(f"{ct}  |  KO={n_ko} ↑  WT={n_wt} ↑",
                      fontsize=9, color=CT_COLORS.get(ct, "black"))
    axes[i].set_xlabel("log2FC score", fontsize=8)
    axes[i].set_ylabel("-log10(FDR)", fontsize=8)
fig.suptitle("eRegulon score: KO vs WT per cell type  (BPTF KO)", fontsize=12, fontweight="bold")
plt.tight_layout()
savefig(fig, os.path.join(FIG, "volcano_eRegulon_2x2_KOvWT"))

# ── 7. Differential heatmap ───────────────────────────────────────────────────
log.info("Plotting differential eRegulon heatmap…")
sig_df = all_diff_df[
    (all_diff_df["padj"] < FDR_THR) &
    (all_diff_df["log2FC"].abs() > LFC_THR)
].copy()

if len(sig_df) > 0:
    pivot = sig_df.groupby(["eRegulon", "cell_type"])["log2FC"].mean().unstack(fill_value=0)
    pivot = pivot.reindex(columns=CELL_TYPES, fill_value=0)
    pivot = pivot.loc[pivot.abs().max(axis=1).sort_values(ascending=False).index].head(60)

    fig, ax = plt.subplots(figsize=(5, max(6, len(pivot) * 0.22 + 1.5)))
    vmax = max(abs(pivot.values.max()), abs(pivot.values.min()), 0.5)
    sns.heatmap(pivot, cmap="RdBu_r", center=0, vmax=vmax, vmin=-vmax,
                ax=ax, linewidths=0.3, linecolor="white",
                xticklabels=True, yticklabels=True)
    ax.set_title("Differential eRegulon score\n(KO vs WT, FDR<0.05)", fontsize=10)
    ax.set_xlabel("Cell type", fontsize=9)
    ax.set_ylabel("eRegulon", fontsize=9)
    ax.tick_params(labelsize=7)
    plt.tight_layout()
    savefig(fig, os.path.join(FIG, "heatmaps/diff_eRegulon_heatmap_KOvWT"))

    for ct in CELL_TYPES:
        sub = all_diff_df[(all_diff_df["cell_type"] == ct) &
                          (all_diff_df["padj"] < FDR_THR)].copy()
        if sub.empty:
            continue
        ko_top = sub[sub["log2FC"] > 0].nlargest(10, "log2FC")
        wt_top = sub[sub["log2FC"] < 0].nsmallest(10, "log2FC")
        plot_data = pd.concat([ko_top, wt_top]).sort_values("log2FC")
        if plot_data.empty:
            continue
        colors = ["orangered" if x > 0 else "dodgerblue" for x in plot_data["log2FC"]]
        fig, ax = plt.subplots(figsize=(5, max(3, len(plot_data) * 0.3 + 1)))
        ax.barh(range(len(plot_data)), plot_data["log2FC"].values, color=colors)
        ax.set_yticks(range(len(plot_data)))
        ax.set_yticklabels(plot_data["eRegulon"].values, fontsize=7)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlabel("log2FC score (KO/WT)", fontsize=9)
        ax.set_title(f"{ct} — top differential eRegulons (FDR<0.05)", fontsize=9)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, f"heatmaps/bar_diff_eRegulon_{ct}_KOvWT"))
else:
    log.warning("No significant differential eRegulons found at FDR<0.05, |log2FC|>0.3")

# ── 8. BPTF summary ───────────────────────────────────────────────────────────
log.info("Checking BPTF-related eRegulons…")
bptf_er = all_diff_df[all_diff_df["eRegulon"].str.contains("Bptf|BPTF", case=False)]
if len(bptf_er) > 0:
    bptf_er.to_csv(os.path.join(DIFF, "BPTF_eregulon_KOvWT.csv"), index=False)
    log.info(f"BPTF eRegulons found: {len(bptf_er)}")
    log.info(bptf_er[["eRegulon", "cell_type", "log2FC", "padj"]].to_string())
else:
    log.info("BPTF eRegulon not found (BPTF may lack a direct motif annotation in v10).")

# ── 9. Summary ────────────────────────────────────────────────────────────────
log.info("\n=== Differential eRegulon Summary (FDR<0.05, |log2FC|>0.3) ===")
for ct in CELL_TYPES:
    sub = all_diff_df[all_diff_df["cell_type"] == ct]
    n_sig = ((sub["padj"] < FDR_THR) & (sub["log2FC"].abs() > LFC_THR)).sum()
    n_ko  = ((sub["padj"] < FDR_THR) & (sub["log2FC"] > LFC_THR)).sum()
    n_wt  = ((sub["padj"] < FDR_THR) & (sub["log2FC"] < -LFC_THR)).sum()
    log.info(f"  {ct}: {n_sig} sig  ({n_ko} KO-activated, {n_wt} WT-activated)")

log.info("Done.")
log.info(f"Results saved to: {DIFF}")
log.info(f"Figures saved to: {FIG}")
