#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
04_plots.py — Comprehensive SCENIC+ visualization
Generates all figures: cisTopic UMAPs/heatmaps, pycisTarget motif dotplots,
SCENIC+ eRegulon dotplots, TF activity heatmaps, RSS, network plots.
"""

import os, sys, pickle, dill, logging, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import seaborn as sns
warnings.filterwarnings("ignore")

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT  = os.path.join(BASE, "output")
FIG  = os.path.join(BASE, "figures")

for sub in ["cistopic/umap", "cistarget", "scenicplus/dotplots",
            "scenicplus/heatmaps", "scenicplus/rss", "scenicplus/networks"]:
    os.makedirs(os.path.join(FIG, sub), exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("04_plots")

CELL_COLORS = {"BMyo": "#1f77b4", "BL": "#ff7f0e", "LHS": "#2ca02c", "LASPs": "#d62728"}
COND_COLORS = {"WT2": "dodgerblue3", "KO3": "orangered"}

def savefig(fig, base):
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  Saved: {os.path.basename(base)}")

# ═══════════════════════════════════════════════════════════════════════════════
# PART 1 — cisTopic figures
# ═══════════════════════════════════════════════════════════════════════════════
log.info("=== PART 1: cisTopic figures ===")
cistopic_pkl = os.path.join(OUT, "cistopic/cistopic_obj.pkl")
if not os.path.exists(cistopic_pkl):
    log.warning("cistopic_obj.pkl not found — skipping cisTopic plots.")
else:
    with open(cistopic_pkl, "rb") as f:
        cistopic_obj = pickle.load(f)

    from pycisTopic.clust_vis import (
        plot_metadata, plot_topic, cell_topic_heatmap, run_umap,
    )

    # UMAP colored by cell type / condition / topic scores
    for var_name, var_list, fname in [
        ("metadata", ["cell_type", "condition"], "UMAP_metadata"),
        ("topics", None, "UMAP_topics"),
    ]:
        try:
            if var_name == "metadata":
                plot_metadata(
                    cistopic_obj,
                    reduction_name="UMAP",
                    variables=var_list,
                    target="cell",
                    num_columns=2,
                    dot_size=10,
                    text_size=8,
                    save=os.path.join(FIG, f"cistopic/umap/{fname}.pdf"),
                )
            else:
                plot_topic(
                    cistopic_obj,
                    reduction_name="UMAP",
                    target="cell",
                    num_columns=5,
                    save=os.path.join(FIG, f"cistopic/umap/{fname}.pdf"),
                )
            plt.close("all")
            log.info(f"  Saved: {fname}.pdf")
        except Exception as e:
            log.warning(f"  {fname} failed: {e}")

    # Cell-topic heatmap
    try:
        cell_topic_heatmap(
            cistopic_obj,
            variables=["cell_type", "condition"],
            save=os.path.join(FIG, "cistopic/cell_topic_heatmap.pdf"),
        )
        plt.close("all")
        log.info("  Saved: cell_topic_heatmap.pdf")
    except Exception as e:
        log.warning(f"  cell_topic_heatmap failed: {e}")

    # Topic distribution per cell type (violin plots)
    try:
        model = cistopic_obj.selected_model
        cell_topic = pd.DataFrame(
            model.cell_topic.T,
            index=cistopic_obj.cell_names,
            columns=[f"Topic{i+1}" for i in range(model.n_dim)],
        )
        meta = cistopic_obj.cell_data
        cell_topic["cell_type"] = meta.loc[cell_topic.index, "cell_type"].values

        n_topics = model.n_dim
        ncols = 5
        nrows = (n_topics + ncols - 1) // ncols
        fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3, nrows * 2.5))
        axes = axes.flatten()
        for i in range(n_topics):
            col = f"Topic{i+1}"
            topic_data = [cell_topic.loc[cell_topic["cell_type"] == ct, col].values
                          for ct in CELL_COLORS]
            axes[i].violinplot(
                [d for d in topic_data if len(d) > 0],
                positions=range(len(CELL_COLORS)),
                showmedians=True,
            )
            axes[i].set_xticks(range(len(CELL_COLORS)))
            axes[i].set_xticklabels(list(CELL_COLORS.keys()), rotation=45, fontsize=7)
            axes[i].set_title(col, fontsize=8)
            axes[i].set_ylabel("Score", fontsize=7)
        for ax in axes[n_topics:]:
            ax.set_visible(False)
        fig.suptitle("Topic scores per cell type", fontsize=11, y=1.01)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, "cistopic/topic_violin_per_celltype"))
    except Exception as e:
        log.warning(f"  Topic violin failed: {e}")

# ═══════════════════════════════════════════════════════════════════════════════
# PART 2 — pycisTarget motif enrichment figures
# ═══════════════════════════════════════════════════════════════════════════════
log.info("=== PART 2: pycisTarget motif enrichment figures ===")
combined_menr_path = os.path.join(OUT, "cistarget/combined_menr.pkl")
if not os.path.exists(combined_menr_path):
    log.warning("combined_menr.pkl not found — skipping pycisTarget plots.")
else:
    with open(combined_menr_path, "rb") as f:
        menr = dill.load(f)

    # Collect top motifs per topic across all databases
    top_n = 10
    for menr_key, menr_val in menr.items():
        if not hasattr(menr_val, "keys"):
            continue
        # menr_val is {topic: cisTarget_result}
        rows = []
        for topic, result in menr_val.items():
            try:
                df = result.motif_enrichment.copy()
                if "NES" in df.columns and "TF_Name" in df.columns:
                    df = df.nlargest(top_n, "NES")[["TF_Name", "NES"]].copy()
                    df["topic"] = str(topic)
                    rows.append(df)
            except Exception:
                continue
        if not rows:
            continue
        all_df = pd.concat(rows, ignore_index=True)
        pivot = all_df.pivot_table(index="TF_Name", columns="topic", values="NES",
                                    aggfunc="max").fillna(0)
        if pivot.empty:
            continue

        fig, ax = plt.subplots(figsize=(max(6, len(pivot.columns) * 0.6),
                                         min(30, len(pivot) * 0.25 + 1.5)))
        sns.heatmap(pivot, cmap="viridis", ax=ax, linewidths=0.3, linecolor="white",
                    xticklabels=True, yticklabels=True)
        ax.set_title(f"Top {top_n} motifs per topic\n({menr_key})", fontsize=9)
        ax.tick_params(labelsize=7)
        plt.tight_layout()
        fname = f"motif_heatmap_{menr_key.replace('/', '_').replace(' ','_')}"
        savefig(fig, os.path.join(FIG, f"cistarget/{fname}"))

    # Combined: top TFs across all entries (NES dotplot)
    all_rows = []
    for menr_key, menr_val in menr.items():
        if not hasattr(menr_val, "keys"):
            continue
        for topic, result in menr_val.items():
            try:
                df = result.motif_enrichment.copy()
                if "NES" not in df.columns:
                    continue
                df["topic"] = str(topic)
                df["db"] = menr_key
                all_rows.append(df[["TF_Name", "NES", "topic", "db"]])
            except Exception:
                continue
    if all_rows:
        full_df = pd.concat(all_rows, ignore_index=True)
        top_tfs = (full_df.groupby("TF_Name")["NES"].max()
                          .nlargest(30).index.tolist())
        plot_df = full_df[full_df["TF_Name"].isin(top_tfs)]
        fig, ax = plt.subplots(figsize=(8, 6))
        pivot2 = plot_df.pivot_table(index="TF_Name", columns="topic",
                                      values="NES", aggfunc="max").fillna(0)
        sns.heatmap(pivot2, cmap="YlOrRd", ax=ax, linewidths=0.3)
        ax.set_title("Top 30 TFs by max NES across topics", fontsize=10)
        ax.tick_params(labelsize=7)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, "cistarget/top30_TF_NES_heatmap"))

# ═══════════════════════════════════════════════════════════════════════════════
# PART 3 — SCENIC+ eRegulon figures
# ═══════════════════════════════════════════════════════════════════════════════
log.info("=== PART 3: SCENIC+ eRegulon figures ===")
scplus_pkl = os.path.join(OUT, "scenicplus/scplus_obj.pkl")
ereg_scores_pkl = os.path.join(OUT, "scenicplus/eregulon_scores.pkl")
rss_csv = os.path.join(OUT, "scenicplus/RSS.csv")
er_csv  = os.path.join(OUT, "scenicplus/eregulons.csv")

# ── eRegulon count summary ────────────────────────────────────────────────────
if os.path.exists(er_csv):
    er_df = pd.read_csv(er_csv)
    tf_counts = er_df["TF"].value_counts().head(40)
    fig, ax = plt.subplots(figsize=(6, 8))
    tf_counts.sort_values().plot.barh(ax=ax, color="steelblue")
    ax.set_xlabel("eRegulon entries")
    ax.set_title("Top 40 TFs by eRegulon size", fontsize=10)
    plt.tight_layout()
    savefig(fig, os.path.join(FIG, "scenicplus/dotplots/top_TF_eregulon_size"))

# ── eRegulon AUC scores heatmap ───────────────────────────────────────────────
if os.path.exists(ereg_scores_pkl) and os.path.exists(scplus_pkl):
    with open(ereg_scores_pkl, "rb") as f:
        er_scores = pickle.load(f)
    with open(scplus_pkl, "rb") as f:
        scplus_obj = pickle.load(f)

    cell_meta = scplus_obj.metadata_cell

    for score_key, score_df in er_scores.items():
        if score_df.empty:
            continue
        # Average per cell type
        if "cell_type" in cell_meta.columns:
            ct_auc = score_df.join(cell_meta[["cell_type"]]).groupby("cell_type").mean()
            # Keep top variable eRegulons
            top_er = ct_auc.var(axis=0).nlargest(50).index
            ct_auc_top = ct_auc[top_er].T

            fig, ax = plt.subplots(figsize=(6, max(4, len(top_er) * 0.18 + 1)))
            sns.heatmap(ct_auc_top, cmap="RdBu_r", center=0, ax=ax,
                        linewidths=0.3, linecolor="white",
                        xticklabels=True, yticklabels=True)
            ax.set_title(f"eRegulon AUC ({score_key})\nTop 50 by variance", fontsize=9)
            ax.tick_params(labelsize=7)
            plt.tight_layout()
            fname = f"eregulon_heatmap_{score_key.replace('/', '_')}"
            savefig(fig, os.path.join(FIG, f"scenicplus/heatmaps/{fname}"))

    # ── Cell-level AUC UMAP (using cisTopic UMAP coordinates) ────────────────
    cistopic_pkl = os.path.join(OUT, "cistopic/cistopic_obj.pkl")
    if os.path.exists(cistopic_pkl):
        with open(cistopic_pkl, "rb") as f:
            cistopic_obj = pickle.load(f)
        if hasattr(cistopic_obj, "projections") and "UMAP" in cistopic_obj.projections.get("cell", {}):
            umap_coords = cistopic_obj.projections["cell"]["UMAP"]
            # Plot top 10 eRegulons
            for score_key, score_df in er_scores.items():
                if score_df.empty:
                    continue
                top_er = score_df.var(axis=0).nlargest(10).index
                common_cells = list(set(umap_coords.index) & set(score_df.index))
                if not common_cells:
                    continue
                ncols, nrows = 5, 2
                fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3, nrows * 2.5))
                axes = axes.flatten()
                for i, er in enumerate(top_er[:10]):
                    vals = score_df.loc[common_cells, er]
                    sc = axes[i].scatter(
                        umap_coords.loc[common_cells, "UMAP_1"],
                        umap_coords.loc[common_cells, "UMAP_2"],
                        c=vals, cmap="viridis", s=5, alpha=0.7,
                    )
                    plt.colorbar(sc, ax=axes[i], shrink=0.7)
                    axes[i].set_title(er, fontsize=7)
                    axes[i].axis("off")
                for ax in axes[10:]:
                    ax.set_visible(False)
                fig.suptitle(f"eRegulon AUC on ATAC UMAP ({score_key})", fontsize=10)
                plt.tight_layout()
                fname = f"eregulon_umap_{score_key.replace('/', '_')}"
                savefig(fig, os.path.join(FIG, f"scenicplus/dotplots/{fname}"))

# ── RSS heatmap ───────────────────────────────────────────────────────────────
if os.path.exists(rss_csv):
    log.info("Plotting RSS heatmap…")
    rss_df = pd.read_csv(rss_csv, index_col=0)
    if not rss_df.empty:
        # Top 20 per cell type
        top_per_ct = set()
        for ct in rss_df.columns:
            top_per_ct.update(rss_df[ct].nlargest(20).index)
        rss_top = rss_df.loc[list(top_per_ct)]

        fig, ax = plt.subplots(figsize=(max(4, len(rss_df.columns) * 1.2),
                                         min(30, len(rss_top) * 0.28 + 2)))
        sns.heatmap(
            rss_top.T, cmap="RdYlGn", ax=ax,
            linewidths=0.3, linecolor="white",
            xticklabels=True, yticklabels=True,
            vmin=0,
        )
        ax.set_title("Regulon Specificity Scores (RSS)\nTop 20 per cell type", fontsize=10)
        ax.tick_params(labelsize=7)
        plt.tight_layout()
        savefig(fig, os.path.join(FIG, "scenicplus/rss/RSS_heatmap"))

        # Bar plots per cell type
        for ct in rss_df.columns:
            top20 = rss_df[ct].nlargest(20).sort_values()
            fig, ax = plt.subplots(figsize=(5, 6))
            top20.plot.barh(ax=ax, color=CELL_COLORS.get(ct, "steelblue"))
            ax.set_xlabel("RSS")
            ax.set_title(f"Top 20 eRegulons — {ct}", fontsize=10)
            plt.tight_layout()
            savefig(fig, os.path.join(FIG, f"scenicplus/rss/RSS_{ct}"))

# ── SCENIC+ dotplot (TF × cell type) ─────────────────────────────────────────
try:
    from scenicplus.plotting.dotplot import heatmap_dotplot
    if os.path.exists(scplus_pkl):
        with open(scplus_pkl, "rb") as f:
            scplus_obj = pickle.load(f)
        from scenicplus.scenicplus_mudata import ScenicPlusMuData
        scplus_mudata = ScenicPlusMuData.from_scenicplus_object(scplus_obj)
        fig = heatmap_dotplot(
            scplus_mudata=scplus_mudata,
            variable="cell_type",
            modalities=["ACC_direct", "GEX_direct"],
        )
        if fig is not None:
            savefig(fig, os.path.join(FIG, "scenicplus/dotplots/eregulon_dotplot"))
except Exception as e:
    log.warning(f"SCENIC+ dotplot failed: {e}")

# ── Network plot (top 20 TFs by target count) ─────────────────────────────────
if os.path.exists(er_csv):
    log.info("Plotting TF network…")
    try:
        import networkx as nx
        er_df = pd.read_csv(er_csv)
        gene_rows = er_df[er_df["Gene"].notna()].copy()
        if not gene_rows.empty:
            top_tfs = gene_rows["TF"].value_counts().head(20).index
            sub = gene_rows[gene_rows["TF"].isin(top_tfs)]
            G = nx.DiGraph()
            for _, row in sub.iterrows():
                G.add_edge(row["TF"], row["Gene"], weight=row.get("Gene_importance", 1))
            tf_nodes  = [n for n in G.nodes() if n in set(top_tfs)]
            gene_nodes = [n for n in G.nodes() if n not in tf_nodes]
            fig, ax = plt.subplots(figsize=(16, 12))
            pos = nx.spring_layout(G, k=0.5, seed=42)
            nx.draw_networkx_nodes(G, pos, nodelist=tf_nodes,
                                   node_color="orangered", node_size=300, ax=ax)
            nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes,
                                   node_color="steelblue", node_size=60, alpha=0.5, ax=ax)
            nx.draw_networkx_edges(G, pos, alpha=0.2, edge_color="gray",
                                   arrows=True, arrowsize=8, ax=ax)
            nx.draw_networkx_labels(G, pos, labels={n: n for n in tf_nodes},
                                    font_size=7, ax=ax)
            ax.set_title("SCENIC+ eGRN — top 20 TFs (direct)", fontsize=11)
            ax.axis("off")
            plt.tight_layout()
            savefig(fig, os.path.join(FIG, "scenicplus/networks/eGRN_top20_TFs"))
    except ImportError:
        log.warning("networkx not installed — skipping network plot.")
    except Exception as e:
        log.warning(f"Network plot failed: {e}")

log.info("=== All plots complete ===")
log.info(f"Figures saved to: {FIG}")
