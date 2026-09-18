#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
02_pycisTarget.py — Motif enrichment using pycistarget
Runs cisTarget on binarized topic region sets using the regions_vs_motifs database.
Gene databases (genes_vs_motifs) are used by SCENIC+ directly (03_SCENIC_plus.py).
Saves menr.pkl (dill) in output/cistarget/.
"""

import os, sys, pickle, dill, logging
import pandas as pd
import pyranges as pr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT  = os.path.join(BASE, "output")
DB   = os.path.join(BASE, "databases")
FIG  = os.path.join(BASE, "figures/cistarget")
os.makedirs(FIG, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("02_pycisTarget")

# ── Load cisTopic results ─────────────────────────────────────────────────────
log.info("Loading CistopicObject…")
with open(os.path.join(OUT, "cistopic/cistopic_obj.pkl"), "rb") as f:
    cistopic_obj = pickle.load(f)
with open(os.path.join(OUT, "cistopic/region_bin_topics_otsu.pkl"), "rb") as f:
    region_bin = pickle.load(f)
log.info(f"Loaded {len(region_bin)} binarized topic region sets")

# ── Build PyRanges region sets from binarized topics ─────────────────────────
from pycisTopic.cistopic_class import region_names_to_coordinates

log.info("Building PyRanges region sets…")
region_sets = {}
for topic, regions in region_bin.items():
    region_names = regions.index.tolist()
    coords = region_names_to_coordinates(region_names)
    df = coords.reset_index()
    df.columns = ["Name", "Chromosome", "Start", "End"]
    df = df.dropna(subset=["Start", "End"])
    df["Start"] = df["Start"].astype(int)
    df["End"]   = df["End"].astype(int)
    region_sets[topic] = pr.PyRanges(df[["Chromosome", "Start", "End", "Name"]])
log.info(f"Region sets: {list(region_sets.keys())[:5]}…")

# ── Database paths ────────────────────────────────────────────────────────────
# run_pycistarget only accepts regions_vs_motifs databases.
# genes_vs_motifs databases are passed directly to SCENIC+ (03_SCENIC_plus.py).
region_db = os.path.join(DB, "mm10_screen_v10_clust.regions_vs_motifs.rankings.feather")

def db_size_gb(path):
    return os.path.getsize(path) / 1e9 if os.path.exists(path) else 0.0

region_gb = db_size_gb(region_db)
if not os.path.exists(region_db) or region_gb < 15.0:
    log.error(f"Region DB missing or incomplete ({region_gb:.1f} GB). Exiting.")
    sys.exit(1)
log.info(f"Region DB: {region_gb:.1f} GB (OK)")

# ── Run pycistarget wrapper ───────────────────────────────────────────────────
from scenicplus.wrappers.run_pycistarget import run_pycistarget

save_dir = os.path.join(OUT, "cistarget", "screen_v10_regions")
os.makedirs(save_dir, exist_ok=True)

# Local motif annotation file (avoids hanging network download)
annot_file = os.path.join(DB, "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")
if not os.path.exists(annot_file):
    log.error(f"Motif annotation file missing: {annot_file}")
    log.error("Download with: curl -L https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl -o databases/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")
    sys.exit(1)
log.info(f"Using local motif annotations: {annot_file}")

# Load already-completed partial PKLs (skip topics that are done)
menr_combined = {}
completed_topics = set()
for topic in list(region_sets.keys()):
    pkl_path = os.path.join(save_dir, f"CTX_{topic}_All.pkl")
    if os.path.exists(pkl_path):
        with open(pkl_path, "rb") as f:
            menr_part = dill.load(f)
        menr_combined[f"CTX_{topic}_All"] = menr_part
        completed_topics.add(topic)
log.info(f"Loaded {len(completed_topics)} already-completed topics: {sorted(completed_topics)}")

# Run only missing topics
remaining = {t: region_sets[t] for t in region_sets if t not in completed_topics}
if remaining:
    log.info(f"Running cisTarget for {len(remaining)} remaining topics: {sorted(remaining.keys())}")
    run_pycistarget(
        region_sets=remaining,
        species="mus_musculus",
        save_path=save_dir,
        ctx_db_path=region_db,
        run_without_promoters=False,
        annotation=["Direct_annot", "Orthology_annot"],
        annotation_version="v10nr_clust",
        ctx_auc_threshold=0.005,
        ctx_nes_threshold=3.0,
        ctx_rank_threshold=0.05,
        path_to_motif_annotations=annot_file,
        save_partial=True,
        n_cpu=4,
    )
    log.info("run_pycistarget finished.")
    # Load newly-created PKLs
    for topic in remaining:
        pkl_path = os.path.join(save_dir, f"CTX_{topic}_All.pkl")
        if os.path.exists(pkl_path):
            with open(pkl_path, "rb") as f:
                menr_combined[f"CTX_{topic}_All"] = dill.load(f)
else:
    log.info("All topics already completed — skipping run_pycistarget.")

# ── Save menr ─────────────────────────────────────────────────────────────────
combined_path = os.path.join(OUT, "cistarget", "combined_menr.pkl")
with open(combined_path, "wb") as f:
    dill.dump(menr_combined, f, protocol=4)
log.info(f"menr saved: {combined_path} ({len(menr_combined)} keys)")

# ── Quick summary plot: number of enriched motifs per topic ───────────────────
log.info("Plotting motif enrichment summary…")
topic_motif_counts = {}
for key, val in menr_combined.items():
    if hasattr(val, "keys"):
        for topic, result in val.items():
            label = f"{key}|{topic}"
            try:
                n = len(result.motif_enrichment)
            except Exception:
                n = 0
            topic_motif_counts[label] = n

if topic_motif_counts:
    fig, ax = plt.subplots(figsize=(max(8, len(topic_motif_counts) * 0.2), 4))
    labels = list(topic_motif_counts.keys())
    counts = [topic_motif_counts[k] for k in labels]
    ax.bar(range(len(labels)), counts, color="steelblue", edgecolor="none")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=5)
    ax.set_ylabel("Enriched motifs (NES ≥ 3)")
    ax.set_title("cisTarget: enriched motifs per topic")
    plt.tight_layout()
    fig.savefig(os.path.join(FIG, "motif_counts_per_topic.pdf"), dpi=150)
    fig.savefig(os.path.join(FIG, "motif_counts_per_topic.png"), dpi=150)
    plt.close("all")

# ── Build TF–topic NES matrix for downstream scripts ──────────────────────────
log.info("Building TF–topic NES matrix…")
topic_tf_nes = {}
for key, val in menr_combined.items():
    topic_name = key.replace("CTX_", "").replace("_All", "")
    ctx_obj = val.get("regions") if isinstance(val, dict) else None
    if ctx_obj is None:
        continue
    me = ctx_obj.motif_enrichment
    if me is None or me.empty:
        continue
    tf_nes = {}
    for _, row in me.iterrows():
        nes = row["NES"]
        annot = row.get("Direct_annot", "")
        if pd.isna(annot) or not annot:
            annot = row.get("Orthology_annot", "")
        if pd.isna(annot) or not annot:
            continue
        for tf in [t.strip() for t in str(annot).split(",")]:
            if tf:
                tf_nes[tf] = max(tf_nes.get(tf, 0), nes)
    topic_tf_nes[topic_name] = tf_nes

import numpy as np
all_tfs    = sorted({tf for d in topic_tf_nes.values() for tf in d})
all_topics = sorted(topic_tf_nes.keys(), key=lambda t: int(t.replace("Topic", "")))
nes_mat    = pd.DataFrame(0.0, index=all_tfs, columns=all_topics)
for topic, tf_nes in topic_tf_nes.items():
    for tf, nes in tf_nes.items():
        nes_mat.loc[tf, topic] = nes
nes_out = os.path.join(BASE, "output/cistopic/TF_topic_NES_matrix.csv")
nes_mat.to_csv(nes_out)
log.info(f"TF–topic NES matrix saved: {nes_out}  ({nes_mat.shape[0]} TFs × {nes_mat.shape[1]} topics)")

log.info("Done.")
