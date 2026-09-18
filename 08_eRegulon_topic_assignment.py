#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
08_eRegulon_topic_assignment.py

Assigns eRegulons to cisTopic topics by computing the overlap between
each eRegulon's regulatory regions and each topic's binarized region set.
Also extracts per-topic TF lists from the TF_topic_NES_matrix.

Outputs (in output/diff_topics/):
  eRegulon_per_topic.csv    — long table: Topic, eRegulon, TF, overlap_frac, in_topic
  TF_per_topic.csv          — long table: Topic, TF, NES
  eRegulon_topic_matrix.csv — eRegulons × topics overlap-fraction matrix
  TF_topic_matrix.csv       — TFs × topics NES matrix (same as TF_topic_NES_matrix, reformatted)

These files are used by the downstream R Venn-diagram script.
"""

import os, re, pickle, logging
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

logging.basicConfig(level=logging.INFO, format="%(levelname)s  %(message)s")
log = logging.getLogger(__name__)

BASE    = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT_CT  = os.path.join(BASE, "output/cistopic")
OUT_SP  = os.path.join(BASE, "output/scenicplus")
OUT_DT  = os.path.join(BASE, "output/diff_topics")
os.makedirs(OUT_DT, exist_ok=True)

NES_THRESHOLD    = 3.0   # motif enrichment cut-off for TF→topic
OVERLAP_FDR      = 0.05  # hypergeometric FDR for eRegulon→topic
MIN_OVERLAP_FRAC = 0.10  # at least 10 % of eRegulon's regions must land in topic

# ── 1. Load data ──────────────────────────────────────────────────────────────
log.info("Loading region_bin_topics_otsu …")
with open(os.path.join(OUT_CT, "region_bin_topics_otsu.pkl"), "rb") as f:
    rbt = pickle.load(f)  # dict: Topic → DataFrame (index = region names)

log.info("Loading eregulons …")
eregulons = pd.read_csv(os.path.join(OUT_SP, "eregulons.csv"))

log.info("Loading TF_topic_NES_matrix …")
nes_mat = pd.read_csv(os.path.join(OUT_CT, "TF_topic_NES_matrix.csv"), index_col=0)

# ── 2. Build topic region sets ────────────────────────────────────────────────
topic_regions = {}
for topic, df in rbt.items():
    topic_regions[topic] = set(df.index)

all_regions = set()
for s in topic_regions.values():
    all_regions |= s
N_universe = len(all_regions)
log.info(f"Universe: {N_universe} regions across all topics")

# ── 3. TF name extraction ─────────────────────────────────────────────────────
def extract_tf(er_name):
    m = re.match(r"^(.+?)(?:_extended)?_[+-]_[+-]_\(\d+[gr]\)$", er_name)
    return m.group(1) if m else er_name

# ── 4. Per-eRegulon region sets ───────────────────────────────────────────────
log.info("Building per-eRegulon region sets …")
er_regions = (
    eregulons.groupby("Gene_signature_name")["Region"]
    .apply(lambda x: set(x.unique()))
    .to_dict()
)

# ── 5. Hypergeometric test: eRegulon × topic ──────────────────────────────────
log.info("Computing eRegulon–topic overlaps …")
records = []
topics_sorted = sorted(topic_regions.keys(), key=lambda x: int(re.search(r"\d+", x).group()))

for er_name, er_set in er_regions.items():
    tf = extract_tf(er_name)
    k_er = len(er_set)
    for topic in topics_sorted:
        t_set = topic_regions[topic]
        K_topic = len(t_set)
        overlap_count = len(er_set & t_set)
        overlap_frac  = overlap_count / k_er if k_er > 0 else 0.0
        # hypergeometric p-value (probability of observing ≥ overlap_count by chance)
        pval = hypergeom.sf(overlap_count - 1, N_universe, k_er, K_topic)
        records.append({
            "eRegulon": er_name,
            "TF":       tf,
            "Topic":    topic,
            "n_eRegulon_regions":  k_er,
            "n_topic_regions":     K_topic,
            "n_overlap":           overlap_count,
            "overlap_frac":        round(overlap_frac, 4),
            "hypergeom_pval":      pval,
        })

overlap_df = pd.DataFrame(records)

# BH correction per eRegulon
from statsmodels.stats.multitest import multipletests
pvals_all = overlap_df["hypergeom_pval"].values
_, qvals, _, _ = multipletests(pvals_all, method="fdr_bh")
overlap_df["FDR"] = qvals

overlap_df["in_topic"] = (
    (overlap_df["FDR"] < OVERLAP_FDR) &
    (overlap_df["overlap_frac"] >= MIN_OVERLAP_FRAC)
)

log.info(f"eRegulons in ≥1 topic: {overlap_df[overlap_df['in_topic']]['eRegulon'].nunique()}")

# Wide matrix: eRegulons × topics (overlap fraction)
er_topic_matrix = overlap_df.pivot(index="eRegulon", columns="Topic", values="overlap_frac")
er_topic_matrix = er_topic_matrix[topics_sorted]
er_topic_matrix.to_csv(os.path.join(OUT_DT, "eRegulon_topic_matrix.csv"))
log.info(f"Saved eRegulon_topic_matrix.csv ({er_topic_matrix.shape})")

# Long table: only significant assignments
sig_df = overlap_df[overlap_df["in_topic"]].copy()
sig_df.sort_values(["Topic", "overlap_frac"], ascending=[True, False], inplace=True)
sig_df.to_csv(os.path.join(OUT_DT, "eRegulon_per_topic.csv"), index=False)
log.info(f"Saved eRegulon_per_topic.csv ({len(sig_df)} rows, "
         f"{sig_df['eRegulon'].nunique()} unique eRegulons)")

# Count per topic
topic_counts = sig_df.groupby("Topic")["eRegulon"].count().reindex(topics_sorted)
log.info("eRegulons per topic (significant):")
for t, n in topic_counts.items():
    log.info(f"  {t}: {n}")

# ── 6. TF per topic from NES matrix ──────────────────────────────────────────
log.info("Building TF-per-topic table from NES matrix …")
tf_topic_records = []
for topic in topics_sorted:
    if topic not in nes_mat.columns:
        continue
    for tf in nes_mat.index:
        nes = nes_mat.loc[tf, topic]
        if nes >= NES_THRESHOLD:
            tf_topic_records.append({"Topic": topic, "TF": tf, "NES": round(nes, 4)})

tf_topic_df = pd.DataFrame(tf_topic_records)
tf_topic_df.sort_values(["Topic", "NES"], ascending=[True, False], inplace=True)
tf_topic_df.to_csv(os.path.join(OUT_DT, "TF_per_topic.csv"), index=False)
log.info(f"Saved TF_per_topic.csv ({len(tf_topic_df)} rows)")

# ── 7. Also build: per-topic TF list from eRegulon TF names ──────────────────
# (independent of NES matrix — uses all eRegulons assigned to each topic)
er_tf_topic = sig_df[["Topic", "TF", "eRegulon"]].copy()
er_tf_topic.to_csv(os.path.join(OUT_DT, "eRegulon_TF_per_topic.csv"), index=False)
log.info("Saved eRegulon_TF_per_topic.csv")

log.info("Done.")
