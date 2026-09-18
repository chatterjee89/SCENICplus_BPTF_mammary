#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
01_pycisTopic.py — cisTopic LDA topic modeling on ATAC peak matrix
Mouse mammary epithelial cells (WT2_ATAC + KO3_ATAC): BMyo, BL, LHS, LASPs
"""

import os, sys, pickle, logging
import numpy as np
import pandas as pd
import scipy.io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
DATA = os.path.join(BASE, "data/ATAC")
OUT  = os.path.join(BASE, "output/cistopic")
FIG  = os.path.join(BASE, "figures/cistopic")
for d in [OUT, os.path.join(OUT, "models"), FIG, os.path.join(FIG, "umap")]:
    os.makedirs(d, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("01_pycisTopic")

# ── Load ATAC matrix ──────────────────────────────────────────────────────────
log.info("Loading binary peak matrix…")
peak_mat = scipy.io.mmread(os.path.join(DATA, "peak_counts_binary.mtx")).tocsr().astype(np.int32)
peaks    = [l.strip() for l in open(os.path.join(DATA, "peaks.txt"))]
barcodes = [l.strip() for l in open(os.path.join(DATA, "barcodes.txt"))]
metadata = pd.read_csv(os.path.join(DATA, "metadata.csv")).set_index("barcode")
log.info(f"Matrix: {peak_mat.shape[0]} peaks × {peak_mat.shape[1]} cells")
log.info(f"Cell types: {metadata['cell_type'].value_counts().to_dict()}")

# ── Create CistopicObject ─────────────────────────────────────────────────────
from pycisTopic.cistopic_class import create_cistopic_object

log.info("Creating CistopicObject…")
cistopic_obj = create_cistopic_object(
    fragment_matrix=peak_mat,
    cell_names=barcodes,
    region_names=peaks,
    min_frag=1,
    min_cell=1,
    is_acc=1,
    project="BPTF_epithelial",
    tag_cells=False,
)
cistopic_obj.add_cell_data(metadata)
log.info(f"CistopicObject: {len(cistopic_obj.cell_names)} cells × {len(cistopic_obj.region_names)} regions")

# ── LDA topic modeling ────────────────────────────────────────────────────────
from pycisTopic.lda_models import run_cgs_models, evaluate_models

_models_pkl = os.path.join(OUT, "all_models.pkl")
if os.path.exists(_models_pkl):
    log.info(f"Loading cached models from {_models_pkl}…")
    with open(_models_pkl, "rb") as f:
        models = pickle.load(f)
    log.info(f"Loaded {len(models)} cached models.")
else:
    n_topics_list = [5, 10, 15, 20, 25, 30, 35, 40]
    log.info(f"Running LDA for {n_topics_list} topics (n_iter=150, n_cpu=4)…")
    models = run_cgs_models(
        cistopic_obj,
        n_topics=n_topics_list,
        n_cpu=4,
        n_iter=150,
        random_state=555,
        alpha=50,
        alpha_by_topic=True,
        eta=0.1,
        save_path=os.path.join(OUT, "models"),
    )
    with open(_models_pkl, "wb") as f:
        pickle.dump(models, f)
    log.info("All models saved.")

# ── Model evaluation & selection ──────────────────────────────────────────────
log.info("Evaluating models…")
best_model = evaluate_models(
    models,
    return_model=True,
    metrics=["Minmo_2011", "loglikelihood", "Cao_Juan_2009", "Arun_2010"],
    min_topics_coh=5,
    plot=True,
    save=os.path.join(FIG, "model_selection.pdf"),
)
plt.close("all")
cistopic_obj.add_LDA_model(best_model)
log.info(f"Selected model: {best_model.n_topic} topics")

# ── Topic binarization ────────────────────────────────────────────────────────
from pycisTopic.topic_binarization import binarize_topics

log.info("Binarizing topics (Otsu)…")
region_bin = binarize_topics(
    cistopic_obj,
    target="region",
    method="otsu",
    save=os.path.join(FIG, "binarization_regions.pdf"),
)
cell_bin = binarize_topics(
    cistopic_obj,
    target="cell",
    method="otsu",
    save=os.path.join(FIG, "binarization_cells.pdf"),
)
plt.close("all")
log.info(f"Binarized {len(region_bin)} topic region sets")

# ── Impute accessibility ──────────────────────────────────────────────────────
from pycisTopic.diff_features import impute_accessibility

log.info("Imputing accessibility…")
imputed_acc = impute_accessibility(cistopic_obj, project="BPTF_imputed")

# ── UMAP (cells) ──────────────────────────────────────────────────────────────
from pycisTopic.clust_vis import run_umap, find_clusters, plot_metadata, plot_topic, cell_topic_heatmap

log.info("Running UMAP (cells)…")
run_umap(cistopic_obj, target="cell", scale=False, random_state=555)

# ── Leiden clustering ─────────────────────────────────────────────────────────
find_clusters(
    cistopic_obj,
    target="cell",
    k=10,
    res=[0.3, 0.6, 1.0],
    prefix="pycisTopic_",
)

# ── Plot: UMAP colored by metadata ────────────────────────────────────────────
log.info("Plotting UMAP…")
try:
    plot_metadata(
        cistopic_obj,
        reduction_name="UMAP",
        variables=["cell_type", "condition", "pycisTopic_leiden_10_0.6"],
        target="cell",
        num_columns=3,
        text_size=8,
        dot_size=8,
        save=os.path.join(FIG, "umap/UMAP_metadata.pdf"),
    )
    plt.close("all")
    log.info("UMAP metadata plot saved.")
except Exception as e:
    log.warning(f"plot_metadata failed (pandas compat): {e}")
    plt.close("all")

# ── Plot: UMAP colored by topic scores ────────────────────────────────────────
try:
    plot_topic(
        cistopic_obj,
        reduction_name="UMAP",
        target="cell",
        num_columns=5,
        save=os.path.join(FIG, "umap/UMAP_topics.pdf"),
    )
    plt.close("all")
    log.info("UMAP topic plot saved.")
except Exception as e:
    log.warning(f"plot_topic failed (pandas compat): {e}")
    plt.close("all")

# ── Plot: Cell-topic heatmap ──────────────────────────────────────────────────
log.info("Plotting cell-topic heatmap…")
try:
    cell_topic_heatmap(
        cistopic_obj,
        variables=["cell_type", "condition"],
        save=os.path.join(FIG, "cell_topic_heatmap.pdf"),
    )
    plt.close("all")
    log.info("Cell-topic heatmap saved.")
except Exception as e:
    log.warning(f"cell_topic_heatmap failed (pandas compat): {e}")
    plt.close("all")

# ── Save ─────────────────────────────────────────────────────────────────────
with open(os.path.join(OUT, "cistopic_obj.pkl"), "wb") as f:
    pickle.dump(cistopic_obj, f)
with open(os.path.join(OUT, "region_bin_topics_otsu.pkl"), "wb") as f:
    pickle.dump(region_bin, f)
with open(os.path.join(OUT, "imputed_acc.pkl"), "wb") as f:
    pickle.dump(imputed_acc, f)
log.info("Done.")
log.info(f"  cistopic_obj.pkl → {OUT}")
