#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
07_Zbtb16_manual_eRegulon.py — Manual Zbtb16 eRegulon analysis.

Zbtb16 has 226 extended-cistrome regions that are differentially accessible
in KO vs WT (BL: padj~1e-26) but didn't form an eRegulon in the automated
SCENIC+ pipeline. This script:

  1. Tests each of the 226 regions individually for differential accessibility
     (KO vs WT per cell type, Mann-Whitney U on imputed accessibility)
  2. Links DA regions to target genes via the R2G adjacencies
  3. Tests linked genes for differential expression in RNA
  4. Reports a "manual Zbtb16 eRegulon" — DA regions + DE genes
  5. Plots: volcano of regions, volcano of genes, R2G dot plot
"""

import os, pickle, logging, warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings("ignore")

BASE     = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT      = os.path.join(BASE, "output/Zbtb16")
FIG      = os.path.join(BASE, "figures/Zbtb16")
DATA_RNA = os.path.join(BASE, "data/RNA")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("Zbtb16")

CELL_TYPES = ["BMyo", "BL", "LASPs", "LHS"]
cell_type_colors = {
    "BL": "#4E79A7", "BMyo": "#F28E2B", "LASPs": "#59A14F", "LHS": "#E15759",
}
condition_colors = {"WT": "#2196A6", "KO": "#D64E12"}

FDR_THR = 0.05
LFC_THR = 0.3

def savefig(fig, base):
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  Saved: {os.path.basename(base)}")

# ── 1. Get Zbtb16 regions ─────────────────────────────────────────────────────
log.info("Loading Zbtb16 extended cistrome…")
with open(os.path.join(BASE, "output/scenicplus/cistromes_extended.pkl"), "rb") as f:
    cext = pickle.load(f)
tfs = list(cext.var_names)

if "Zbtb16" in tfs:
    idx_tf = tfs.index("Zbtb16")
    col = cext.X[:, idx_tf]
    if sp.issparse(col):
        col = col.toarray().flatten()
    zbtb16_regions = [cext.obs_names[i] for i, v in enumerate(col) if v]
    region_source = "extended_cistrome"
    log.info(f"Zbtb16 regions from cistrome: {len(zbtb16_regions)}")
else:
    log.warning("Zbtb16 not in TF cistromes — falling back to genomic window (±150 kb of TSS)")
    # Zbtb16: chr9:48,654,297–48,836,222, minus strand, TSS = 48,836,222
    ZBTB16_CHR, ZBTB16_TSS, ZBTB16_WINDOW = "chr9", 48_836_222, 150_000
    win_start, win_end = ZBTB16_TSS - ZBTB16_WINDOW, ZBTB16_TSS + ZBTB16_WINDOW
    all_regions = list(cext.obs_names)

    def region_overlaps(r, chrom, start, end):
        parts = r.replace(":", "-").split("-")
        if len(parts) != 3 or parts[0] != chrom:
            return False
        try:
            return int(parts[1]) < end and int(parts[2]) > start
        except ValueError:
            return False

    zbtb16_regions = [r for r in all_regions
                      if region_overlaps(r, ZBTB16_CHR, win_start, win_end)]
    region_source = "genomic_window"
    log.info(f"Zbtb16 regions from ±150 kb window: {len(zbtb16_regions)}")

# ── 2. Load imputed accessibility ─────────────────────────────────────────────
log.info("Loading imputed accessibility…")
with open(os.path.join(BASE, "output/cistopic/imputed_acc.pkl"), "rb") as f:
    imp = pickle.load(f)

feat  = list(imp.feature_names)
cells = list(imp.cell_names)
mtx   = imp.mtx   # regions × cells

with open(os.path.join(BASE, "output/cistopic/cistopic_obj.pkl"), "rb") as f:
    cobj = pickle.load(f)
meta = cobj.cell_data[["cell_type", "condition"]].copy()
meta["condition"] = meta["condition"].astype(str).replace({"KO3": "KO", "WT2": "WT"})

feat_idx = {r: i for i, r in enumerate(feat)}
region_idx = [feat_idx[r] for r in zbtb16_regions if r in feat_idx]
log.info(f"  Regions found in imputed ACC: {len(region_idx)}")

# ── 3. Per-region differential accessibility ──────────────────────────────────
log.info("Testing per-region differential accessibility (KO vs WT per cell type)…")

# Pull the submatrix once
sub_mtx = mtx[region_idx, :]
if sp.issparse(sub_mtx):
    sub_mtx = sub_mtx.toarray()   # regions × cells

cell_arr = np.array(cells)
results_acc = []

for ct in CELL_TYPES:
    ct_cells  = set(meta[meta["cell_type"] == ct].index)
    wt_cells  = set(meta[(meta["cell_type"] == ct) & (meta["condition"] == "WT")].index)
    ko_cells  = set(meta[(meta["cell_type"] == ct) & (meta["condition"] == "KO")].index)

    wt_cidx = np.where(np.isin(cell_arr, list(wt_cells)))[0]
    ko_cidx = np.where(np.isin(cell_arr, list(ko_cells)))[0]

    if len(wt_cidx) < 3 or len(ko_cidx) < 3:
        continue
    log.info(f"  {ct}: {len(wt_cidx)} WT, {len(ko_cidx)} KO cells")

    for i, ridx in enumerate(region_idx):
        region = feat[ridx]
        wt_v = sub_mtx[i, wt_cidx]
        ko_v = sub_mtx[i, ko_cidx]
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        lfc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        results_acc.append({
            "region": region,
            "cell_type": ct,
            "mean_KO": ko_v.mean(),
            "mean_WT": wt_v.mean(),
            "log2FC": lfc,
            "pval": pval,
        })

acc_df = pd.DataFrame(results_acc)

# FDR per cell type
padj_parts = []
for ct in acc_df["cell_type"].unique():
    sub = acc_df[acc_df["cell_type"] == ct].copy()
    _, padj, _, _ = multipletests(sub["pval"].fillna(1), method="fdr_bh")
    sub["padj"] = padj
    padj_parts.append(sub)
acc_df = pd.concat(padj_parts, ignore_index=True)
acc_df["-log10padj"] = -np.log10(acc_df["padj"].clip(lower=1e-300))

acc_df.to_csv(os.path.join(OUT, "Zbtb16_region_DA_KOvWT.csv"), index=False)
log.info(f"Region DA results: {len(acc_df)} tests")

for ct in CELL_TYPES:
    sub = acc_df[acc_df["cell_type"] == ct]
    n_da = ((sub["padj"] < FDR_THR) & (sub["log2FC"].abs() > LFC_THR)).sum()
    n_ko = ((sub["padj"] < FDR_THR) & (sub["log2FC"] > LFC_THR)).sum()
    n_wt = ((sub["padj"] < FDR_THR) & (sub["log2FC"] < -LFC_THR)).sum()
    log.info(f"  {ct}: {n_da} DA regions  ({n_ko} KO-open, {n_wt} WT-open)")

# ── 4. Link DA regions to genes via R2G adjacencies ──────────────────────────
log.info("Linking DA regions to genes via R2G adjacencies…")
r2g = pd.read_csv(os.path.join(BASE, "output/scenicplus/r2g_adj.csv"))

# r2g uses colon format (chr1:1000-2000); cistromes use hyphen format
def hyphen_to_colon(r):
    parts = r.split("-", 1)
    return parts[0] + ":" + parts[1] if len(parts) == 2 else r

zbtb16_colon = {hyphen_to_colon(r) for r in zbtb16_regions}
r2g_zbtb16 = r2g[r2g["region"].isin(zbtb16_colon) | r2g["region"].isin(set(zbtb16_regions))]

# Try both formats
if len(r2g_zbtb16) == 0:
    # r2g might use colon format
    r2g_zbtb16 = r2g[r2g["region"].isin(zbtb16_colon)]

log.info(f"R2G links for Zbtb16 regions: {len(r2g_zbtb16)}")
if len(r2g_zbtb16) > 0:
    log.info(f"  Unique target genes: {r2g_zbtb16['target'].nunique()}")
    r2g_zbtb16.to_csv(os.path.join(OUT, "Zbtb16_R2G_links.csv"), index=False)
    target_genes = set(r2g_zbtb16["target"].unique())
else:
    log.warning("No R2G links found — checking region name formats in r2g_adj.csv")
    log.warning(f"  r2g regions sample: {list(r2g['region'].head(3))}")
    log.warning(f"  Zbtb16 regions sample: {zbtb16_regions[:3]}")
    target_genes = set()

# Also find DA-region-linked genes specifically
da_regions_by_ct = {}
for ct in CELL_TYPES:
    sub = acc_df[(acc_df["cell_type"] == ct) &
                 (acc_df["padj"] < FDR_THR) &
                 (acc_df["log2FC"].abs() > LFC_THR)]
    if len(sub) == 0:
        continue
    da_r_colon = {hyphen_to_colon(r) for r in sub["region"]}
    da_r_all   = set(sub["region"]) | da_r_colon
    da_links   = r2g[r2g["region"].isin(da_r_all)]
    da_regions_by_ct[ct] = {
        "n_da": len(sub),
        "n_ko_open": (sub["log2FC"] > LFC_THR).sum(),
        "n_wt_open": (sub["log2FC"] < -LFC_THR).sum(),
        "target_genes": set(da_links["target"].unique()) if len(da_links) else set(),
        "n_r2g_links": len(da_links),
    }
    log.info(f"  {ct}: {len(sub)} DA regions → {len(da_regions_by_ct[ct]['target_genes'])} linked genes via R2G")

# ── 5a. Zbtb16 own expression (KO vs WT per cell type) ───────────────────────
log.info("Testing Zbtb16 own expression (KO vs WT per cell type)…")

counts   = scipy.io.mmread(os.path.join(DATA_RNA, "counts.mtx")).tocsr().T
genes    = [l.strip() for l in open(os.path.join(DATA_RNA, "genes.txt"))]
barcodes = [l.strip() for l in open(os.path.join(DATA_RNA, "barcodes.txt"))]
rna_meta = pd.read_csv(os.path.join(DATA_RNA, "metadata.csv")).set_index("barcode")
rna_meta["condition"] = rna_meta["condition"].map({"KO3": "KO", "WT2": "WT"})

adata = sc.AnnData(X=counts, obs=rna_meta.loc[barcodes],
                   var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

X_arr = adata.X
if sp.issparse(X_arr): X_arr = X_arr.toarray()

zbtb16_expr_results = []
if "Zbtb16" in adata.var_names:
    gidx = list(adata.var_names).index("Zbtb16")
    for ct in CELL_TYPES:
        wt_i = [i for i, b in enumerate(adata.obs_names)
                if adata.obs.loc[b, "cell_type"] == ct and adata.obs.loc[b, "condition"] == "WT"]
        ko_i = [i for i, b in enumerate(adata.obs_names)
                if adata.obs.loc[b, "cell_type"] == ct and adata.obs.loc[b, "condition"] == "KO"]
        if len(wt_i) < 3 or len(ko_i) < 3:
            continue
        wt_v = X_arr[wt_i, gidx]
        ko_v = X_arr[ko_i, gidx]
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        lfc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        zbtb16_expr_results.append({
            "cell_type": ct, "mean_KO": ko_v.mean(), "mean_WT": wt_v.mean(),
            "log2FC": lfc, "pval": pval,
            "pct_KO": (ko_v > 0).mean(), "pct_WT": (wt_v > 0).mean(),
        })
    expr_df = pd.DataFrame(zbtb16_expr_results)
    _, padj, _, _ = multipletests(expr_df["pval"], method="fdr_bh")
    expr_df["padj"] = padj
    expr_df.to_csv(os.path.join(OUT, "Zbtb16_expression_KOvWT.csv"), index=False)
    log.info("Zbtb16 expression (KO vs WT):")
    log.info(expr_df[["cell_type", "mean_KO", "mean_WT", "log2FC", "padj",
                       "pct_KO", "pct_WT"]].to_string(index=False))

    # Violin plot of Zbtb16 expression per cell type × condition
    plot_data = []
    for i, b in enumerate(adata.obs_names):
        plot_data.append({
            "barcode": b,
            "cell_type": adata.obs.loc[b, "cell_type"],
            "condition": adata.obs.loc[b, "condition"],
            "Zbtb16": X_arr[i, gidx],
        })
    plot_df = pd.DataFrame(plot_data)
    plot_df = plot_df[plot_df["cell_type"].isin(CELL_TYPES)]
    plot_df["group"] = plot_df["cell_type"] + "\n" + plot_df["condition"]

    group_order = []
    for ct in CELL_TYPES:
        group_order += [f"{ct}\nWT", f"{ct}\nKO"]

    fig, ax = plt.subplots(figsize=(10, 4))
    bp = ax.violinplot(
        [plot_df.loc[plot_df["group"] == g, "Zbtb16"].values for g in group_order if g in plot_df["group"].values],
        positions=range(len(group_order)),
        showmedians=True, showextrema=False,
    )
    for i, (patch, g) in enumerate(zip(bp["bodies"], group_order)):
        ct = g.split("\n")[0]
        cond = g.split("\n")[1]
        patch.set_facecolor(condition_colors[cond])
        patch.set_alpha(0.7)
    ax.set_xticks(range(len(group_order)))
    ax.set_xticklabels(group_order, fontsize=8)
    ax.set_ylabel("Zbtb16 expression (log-norm)", fontsize=9)
    ax.set_title("Zbtb16 expression: KO vs WT per cell type", fontsize=10, fontweight="bold")
    # Add significance markers
    for j, row in expr_df.iterrows():
        ct   = row["cell_type"]
        if ct not in CELL_TYPES: continue
        g_wt = f"{ct}\nWT"
        g_ko = f"{ct}\nKO"
        if g_wt not in group_order or g_ko not in group_order: continue
        x1, x2 = group_order.index(g_wt), group_order.index(g_ko)
        if row["padj"] < 0.001:  stars = "***"
        elif row["padj"] < 0.01: stars = "**"
        elif row["padj"] < 0.05: stars = "*"
        else:                     stars = "ns"
        y = plot_df.loc[plot_df["cell_type"] == ct, "Zbtb16"].max() * 1.05
        ax.plot([x1, x2], [y, y], color="black", lw=0.8)
        ax.text((x1 + x2) / 2, y, stars, ha="center", va="bottom", fontsize=9)
    sns.despine(ax=ax)
    plt.tight_layout()
    savefig(fig, os.path.join(FIG, "Zbtb16_expression_violin"))
else:
    log.warning("Zbtb16 not found in RNA gene list")

# ── 5b. Full-transcriptome DE (for background volcano in plot_Zbtb16_targets_volcano.R)
log.info("Running full-transcriptome DE (all genes, KO vs WT per cell type)…")
X_full = adata.X
if sp.issparse(X_full): X_full = X_full.toarray()
full_de_results = []
for ct in CELL_TYPES:
    wt_i = [i for i, b in enumerate(adata.obs_names)
            if adata.obs.loc[b, "cell_type"] == ct and adata.obs.loc[b, "condition"] == "WT"]
    ko_i = [i for i, b in enumerate(adata.obs_names)
            if adata.obs.loc[b, "cell_type"] == ct and adata.obs.loc[b, "condition"] == "KO"]
    if len(wt_i) < 3 or len(ko_i) < 3:
        continue
    log.info(f"  {ct}: testing {X_full.shape[1]} genes…")
    for gidx, gene in enumerate(adata.var_names):
        wt_v = X_full[np.ix_(wt_i, [gidx])].flatten()
        ko_v = X_full[np.ix_(ko_i, [gidx])].flatten()
        if wt_v.max() == 0 and ko_v.max() == 0:
            continue
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        lfc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        full_de_results.append({"gene": gene, "cell_type": ct,
                                 "mean_KO": ko_v.mean(), "mean_WT": wt_v.mean(),
                                 "log2FC": lfc, "pval": pval})

full_de_df = pd.DataFrame(full_de_results)
if not full_de_df.empty:
    padj_parts = []
    for ct in full_de_df["cell_type"].unique():
        sub = full_de_df[full_de_df["cell_type"] == ct].copy()
        _, padj, _, _ = multipletests(sub["pval"].fillna(1), method="fdr_bh")
        sub["padj"] = padj
        padj_parts.append(sub)
    full_de_df = pd.concat(padj_parts, ignore_index=True)
    full_de_df["-log10padj"] = -np.log10(full_de_df["padj"].clip(lower=1e-300))
    full_de_df.to_csv(os.path.join(OUT, "fullDE_allGenes_KOvWT.csv"), index=False)
    log.info(f"Full DE saved: {len(full_de_df)} gene×cell-type tests")

# ── 5c. Differential expression of linked genes ───────────────────────────────
log.info("Testing differential expression of Zbtb16-linked genes in RNA…")

gene_set = target_genes & set(adata.var_names) if target_genes else set()
log.info(f"Target genes in RNA: {len(gene_set)} / {len(target_genes)}")

rna_results = []
for ct in CELL_TYPES:
    ct_adata = adata[adata.obs["cell_type"] == ct]
    wt_bar   = ct_adata[ct_adata.obs["condition"] == "WT"].obs_names
    ko_bar   = ct_adata[ct_adata.obs["condition"] == "KO"].obs_names
    if len(wt_bar) < 3 or len(ko_bar) < 3:
        continue

    genes_to_test = list(gene_set) if gene_set else list(adata.var_names[:100])
    gene_idx = [i for i, g in enumerate(adata.var_names) if g in set(genes_to_test)]

    X = adata.X
    if sp.issparse(X): X = X.toarray()

    wt_i = [i for i, b in enumerate(adata.obs_names) if b in set(wt_bar)]
    ko_i = [i for i, b in enumerate(adata.obs_names) if b in set(ko_bar)]

    for gidx in gene_idx:
        gene = adata.var_names[gidx]
        wt_v = X[np.ix_(wt_i, [gidx])].flatten()
        ko_v = X[np.ix_(ko_i, [gidx])].flatten()
        stat, pval = stats.mannwhitneyu(ko_v, wt_v, alternative="two-sided")
        lfc = np.log2((ko_v.mean() + 1e-9) / (wt_v.mean() + 1e-9))
        rna_results.append({
            "gene": gene, "cell_type": ct,
            "mean_KO": ko_v.mean(), "mean_WT": wt_v.mean(),
            "log2FC": lfc, "pval": pval,
        })

if rna_results:
    rna_df = pd.DataFrame(rna_results)
    padj_parts = []
    for ct in rna_df["cell_type"].unique():
        sub = rna_df[rna_df["cell_type"] == ct].copy()
        _, padj, _, _ = multipletests(sub["pval"].fillna(1), method="fdr_bh")
        sub["padj"] = padj
        padj_parts.append(sub)
    rna_df = pd.concat(padj_parts, ignore_index=True)
    rna_df["-log10padj"] = -np.log10(rna_df["padj"].clip(lower=1e-300))
    rna_df.to_csv(os.path.join(OUT, "Zbtb16_target_gene_DE_KOvWT.csv"), index=False)

    log.info("DE results for Zbtb16-linked genes:")
    for ct in CELL_TYPES:
        sub = rna_df[rna_df["cell_type"] == ct]
        n_sig = ((sub["padj"] < FDR_THR) & (sub["log2FC"].abs() > LFC_THR)).sum()
        n_ko  = ((sub["padj"] < FDR_THR) & (sub["log2FC"] > LFC_THR)).sum()
        n_wt  = ((sub["padj"] < FDR_THR) & (sub["log2FC"] < -LFC_THR)).sum()
        log.info(f"  {ct}: {n_sig} DE genes  ({n_ko} KO-up, {n_wt} WT-up)")
else:
    rna_df = pd.DataFrame()
    log.warning("No RNA results computed")

# ── 6. Plots ──────────────────────────────────────────────────────────────────
log.info("Plotting…")

try:
    from adjustText import adjust_text
    HAS_AT = True
except ImportError:
    HAS_AT = False

def volcano(df, x_col, y_col, label_col, title, ct, color_col="color",
            n_label=20, x_lab="log2FC", y_lab="-log10(FDR)"):
    df = df.copy()
    df["color"] = "NS"
    df.loc[(df[x_col] > LFC_THR) & (df["padj"] < FDR_THR), "color"] = "KO-open/up"
    df.loc[(df[x_col] < -LFC_THR) & (df["padj"] < FDR_THR), "color"] = "WT-open/up"
    pal = {"KO-open/up": condition_colors["KO"],
           "WT-open/up": condition_colors["WT"],
           "NS": "#cccccc"}
    n_ko = (df["color"] == "KO-open/up").sum()
    n_wt = (df["color"] == "WT-open/up").sum()

    fig, ax = plt.subplots(figsize=(4.5, 4))
    for cat, grp in df.groupby("color"):
        ax.scatter(grp[x_col], grp[y_col],
                   c=pal[cat], s=18 if cat != "NS" else 8,
                   alpha=0.8 if cat != "NS" else 0.4, linewidths=0,
                   zorder=2 if cat != "NS" else 1)

    ax.axvline(LFC_THR,  linestyle="--", color="#888888", linewidth=0.5)
    ax.axvline(-LFC_THR, linestyle="--", color="#888888", linewidth=0.5)
    ax.axhline(-np.log10(FDR_THR), linestyle="--", color="#888888", linewidth=0.5)

    sig = df[df["color"] != "NS"].nlargest(n_label, y_col)
    texts = []
    for _, row in sig.iterrows():
        t = ax.text(row[x_col], row[y_col], str(row[label_col]),
                    fontsize=5.5, ha="center", va="bottom")
        texts.append(t)
    if HAS_AT and texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=0.4))

    ax.annotate(f"KO: {n_ko}   WT: {n_wt}",
                xy=(1, 1), xycoords="axes fraction",
                ha="right", va="top", fontsize=6.5, color="#666666")

    ax.set_xlabel(x_lab, fontsize=9)
    ax.set_ylabel(y_lab, fontsize=9)
    ax.set_title(f"Zbtb16 — {title}\n{ct}", fontsize=9, fontweight="bold",
                 color=cell_type_colors.get(ct, "black"))
    sns.despine(ax=ax)
    plt.tight_layout()
    return fig

# Region DA volcanos
for ct in CELL_TYPES:
    sub = acc_df[acc_df["cell_type"] == ct]
    if sub.empty:
        continue
    fig = volcano(sub, "log2FC", "-log10padj", "region",
                  "DA regions (KO vs WT)", ct,
                  x_lab="log2FC accessibility (KO / WT)")
    savefig(fig, os.path.join(FIG, f"Zbtb16_DA_regions_{ct}"))

# Gene DE volcanos
if not rna_df.empty:
    for ct in CELL_TYPES:
        sub = rna_df[rna_df["cell_type"] == ct]
        if sub.empty:
            continue
        fig = volcano(sub, "log2FC", "-log10padj", "gene",
                      "DE target genes (KO vs WT)", ct,
                      x_lab="log2FC expression (KO / WT)")
        savefig(fig, os.path.join(FIG, f"Zbtb16_DE_genes_{ct}"))

# Combined 2×2 region DA
fig, axes = plt.subplots(2, 2, figsize=(9, 8))
axes = axes.flatten()
for i, ct in enumerate(CELL_TYPES):
    ax = axes[i]
    sub = acc_df[acc_df["cell_type"] == ct].copy()
    sub["color"] = "NS"
    sub.loc[(sub["log2FC"] > LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "KO-open"
    sub.loc[(sub["log2FC"] < -LFC_THR) & (sub["padj"] < FDR_THR), "color"] = "WT-open"
    pal = {"KO-open": condition_colors["KO"], "WT-open": condition_colors["WT"], "NS": "#cccccc"}
    for cat, grp in sub.groupby("color"):
        ax.scatter(grp["log2FC"], grp["-log10padj"],
                   c=pal[cat], s=22 if cat != "NS" else 10,
                   alpha=0.85 if cat != "NS" else 0.4, linewidths=0)
    ax.axvline(LFC_THR,  ls="--", color="#888888", lw=0.5)
    ax.axvline(-LFC_THR, ls="--", color="#888888", lw=0.5)
    ax.axhline(-np.log10(FDR_THR), ls="--", color="#888888", lw=0.5)
    n_ko = (sub["color"] == "KO-open").sum()
    n_wt = (sub["color"] == "WT-open").sum()
    ax.set_title(f"{ct}  |  KO-open={n_ko}  WT-open={n_wt}",
                 fontsize=9, fontweight="bold", color=cell_type_colors.get(ct, "black"))
    ax.set_xlabel("log2FC accessibility", fontsize=8)
    ax.set_ylabel("-log10(FDR)", fontsize=8)
    sns.despine(ax=ax)
fig.suptitle("Zbtb16 — differential accessibility of binding regions (KO vs WT)",
             fontsize=11, fontweight="bold")
plt.tight_layout()
savefig(fig, os.path.join(FIG, "Zbtb16_DA_regions_2x2"))

# ── 7. Summary ────────────────────────────────────────────────────────────────
log.info("\n=== Zbtb16 Manual eRegulon Summary ===")
log.info(f"Total regions ({region_source}): {len(zbtb16_regions)}")
for ct, info in da_regions_by_ct.items():
    log.info(f"  {ct}: {info['n_da']} DA regions "
             f"({info['n_ko_open']} KO-open, {info['n_wt_open']} WT-open), "
             f"{info['n_r2g_links']} R2G links → {len(info['target_genes'])} target genes")
log.info(f"Output: {OUT}")
log.info(f"Figures: {FIG}")
