#!/usr/bin/env python3
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
03_SCENIC_plus.py — SCENIC+ eGRN inference (pseudomultiome mode)
RNA (WT2/KO3) and ATAC (WT2_ATAC/KO3_ATAC) are separate samples linked by cell type.
Cell types: BMyo, BL, LHS, LASPs
"""

import os, sys, pickle, dill, logging, warnings
import numpy as np
import pandas as pd
import scipy.io
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE     = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
DATA_RNA = os.path.join(BASE, "data/RNA")
DATA_ATC = os.path.join(BASE, "data/ATAC")
OUT      = os.path.join(BASE, "output")
FIG      = os.path.join(BASE, "figures/scenicplus")
TMP      = os.path.join(BASE, "tmp")
for d in [os.path.join(OUT, "scenicplus"), FIG, TMP]:
    os.makedirs(d, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(name)-12s %(levelname)-8s %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger("03_SCENIC_plus")

# ── 1. Load RNA data as AnnData ──────────────────────────────────────────────
log.info("Loading RNA data…")
rna_counts  = scipy.io.mmread(os.path.join(DATA_RNA, "counts.mtx")).tocsr().T
genes       = [l.strip() for l in open(os.path.join(DATA_RNA, "genes.txt"))]
rna_barcodes = [l.strip() for l in open(os.path.join(DATA_RNA, "barcodes.txt"))]
rna_meta    = pd.read_csv(os.path.join(DATA_RNA, "metadata.csv")).set_index("barcode")

rna_adata = ad.AnnData(
    X=rna_counts,
    obs=rna_meta.loc[rna_barcodes],
    var=pd.DataFrame(index=genes),
)
rna_adata.var_names_make_unique()
# Ensure condition column is present (WT2/KO3) — critical for differential analysis
if "condition" not in rna_adata.obs.columns and "orig.ident" in rna_adata.obs.columns:
    rna_adata.obs["condition"] = rna_adata.obs["orig.ident"]
log.info(f"RNA AnnData: {rna_adata.shape[0]} cells × {rna_adata.shape[1]} genes")
log.info(f"Cell types : {rna_adata.obs['cell_type'].value_counts().to_dict()}")
log.info(f"Conditions : {rna_adata.obs['condition'].value_counts().to_dict()}")

# Normalize and log-transform
import scanpy as sc
sc.pp.normalize_total(rna_adata, target_sum=1e4)
sc.pp.log1p(rna_adata)
rna_adata.raw = rna_adata

# ── 2. Load CistopicObject ───────────────────────────────────────────────────
log.info("Loading CistopicObject…")
with open(os.path.join(OUT, "cistopic/cistopic_obj.pkl"), "rb") as f:
    cistopic_obj = pickle.load(f)
with open(os.path.join(OUT, "cistopic/imputed_acc.pkl"), "rb") as f:
    imputed_acc = pickle.load(f)
log.info(f"cisTopic: {len(cistopic_obj.cell_names)} cells × {len(cistopic_obj.region_names)} regions")

# ── 3. Load motif enrichment results ─────────────────────────────────────────
log.info("Loading cisTarget enrichment results…")
combined_menr_path = os.path.join(OUT, "cistarget", "combined_menr.pkl")
if not os.path.exists(combined_menr_path):
    log.error(f"Run 02_pycisTarget.py first: {combined_menr_path}")
    sys.exit(1)
with open(combined_menr_path, "rb") as f:
    menr = dill.load(f)
log.info(f"Loaded {len(menr)} menr entries: {list(menr.keys())[:3]}")

# ── 4. Build cistromes from per-topic PKL files ───────────────────────────────
# get_and_merge_cistromes only handles HDF5; our files are dill PKL.
# We build cistromes directly: motif_enrichment + motif_hits → TF → regions.
log.info("Building cistromes from per-topic PKL files…")
import re
import anndata as ad_mod
from scipy import sparse

def _colon_to_hyphen(r):
    return r.replace(':', '-', 1)  # chr1:1000-2000 → chr1-1000-2000

def _parse_tfs(cell):
    if pd.isna(cell) or not str(cell).strip():
        return []
    return [tf.strip() for tf in str(cell).split(',') if tf.strip()]

scplus_regions = set(cistopic_obj.region_names)
save_dir_ctx = os.path.join(OUT, "cistarget", "screen_v10_regions")
all_topics = [f"Topic{i}" for i in range(1, 31)]

direct_dict   = {}  # TF → set(hyphen-format regions)
extended_dict = {}

for topic in all_topics:
    pkl_path = os.path.join(save_dir_ctx, f"CTX_{topic}_All.pkl")
    if not os.path.exists(pkl_path):
        log.warning(f"Missing PKL: {pkl_path}")
        continue
    with open(pkl_path, "rb") as f:
        menr_t = dill.load(f)
    ctx = menr_t['regions']
    motif_hits = ctx.motif_hits.get('Region_set', {})
    for motif_id, row in ctx.motif_enrichment.iterrows():
        if motif_id not in motif_hits:
            continue
        hit_regions = {_colon_to_hyphen(r) for r in motif_hits[motif_id]} & scplus_regions
        if not hit_regions:
            continue
        for tf in _parse_tfs(row.get('Direct_annot', '')):
            direct_dict.setdefault(tf, set()).update(hit_regions)
        for tf in _parse_tfs(row.get('Orthology_annot', '')):
            extended_dict.setdefault(tf, set()).update(hit_regions)

log.info(f"Direct TFs: {len(direct_dict)}, Extended TFs: {len(extended_dict)}")

def _dict_to_adata(tf_dict, all_regions_sorted, is_extended):
    if not tf_dict:
        return ad_mod.AnnData(
            X=sparse.csc_matrix((len(all_regions_sorted), 0)),
            obs=pd.DataFrame(index=all_regions_sorted),
            var=pd.DataFrame(index=[]),
        )
    all_tfs = sorted(tf_dict.keys())
    region_idx = {r: i for i, r in enumerate(all_regions_sorted)}
    mtx = np.zeros((len(all_regions_sorted), len(all_tfs)), dtype=np.bool_)
    for j, tf in enumerate(all_tfs):
        for r in tf_dict[tf]:
            if r in region_idx:
                mtx[region_idx[r], j] = True
    adata = ad_mod.AnnData(
        X=sparse.csc_matrix(mtx),
        obs=pd.DataFrame(index=all_regions_sorted),
        var=pd.DataFrame(index=all_tfs),
    )
    adata.var['is_extended'] = is_extended
    return adata

all_regions_sorted = sorted(scplus_regions)
cistromes_direct   = _dict_to_adata(direct_dict,   all_regions_sorted, False)
cistromes_extended = _dict_to_adata(extended_dict, all_regions_sorted, True)
log.info(f"Direct cistromes  : {cistromes_direct.shape}")
log.info(f"Extended cistromes: {cistromes_extended.shape}")
with open(os.path.join(OUT, "scenicplus/cistromes_direct.pkl"), "wb") as f:
    pickle.dump(cistromes_direct, f)
with open(os.path.join(OUT, "scenicplus/cistromes_extended.pkl"), "wb") as f:
    pickle.dump(cistromes_extended, f)

# ── 5. Create SCENIC+ object (pseudomultiome) ─────────────────────────────────
log.info("Creating SCENIC+ object (pseudomultiome, multi_ome_mode=False)…")
from scenicplus.scenicplus_class import create_SCENICPLUS_object

scplus_obj = create_SCENICPLUS_object(
    GEX_anndata=rna_adata,
    cisTopic_obj=cistopic_obj,
    menr=menr,
    multi_ome_mode=False,
    key_to_group_by="cell_type",
    nr_cells_per_metacells=10,
    imputed_acc_obj=imputed_acc,
    normalize_imputed_acc=True,
)
log.info(f"SCENIC+ object: {scplus_obj.n_cells} metacells × {scplus_obj.n_genes} genes × {scplus_obj.n_regions} regions")
with open(os.path.join(OUT, "scenicplus/scplus_obj.pkl"), "wb") as f:
    pickle.dump(scplus_obj, f)

# ── 6. Get gene annotation and search space ───────────────────────────────────
log.info("Downloading mm10 gene annotation…")
from scenicplus.data_wrangling.gene_search_space import (
    download_gene_annotation_and_chromsizes,
    get_search_space,
)

annot_path = os.path.join(OUT, "scenicplus/gene_annotation_mm10.pkl")
if os.path.exists(annot_path):
    log.info("  Using cached annotation…")
    with open(annot_path, "rb") as f:
        gene_annotation, chromsizes = pickle.load(f)
else:
    result = download_gene_annotation_and_chromsizes(
        species="mmusculus",
        biomart_host="http://nov2020.archive.ensembl.org",  # mm10 / GRCm38
        use_ucsc_chromosome_style=True,
    )
    if isinstance(result, tuple):
        gene_annotation, chromsizes = result
    else:
        gene_annotation = result
        # mm10 (GRCm38) chromsizes — hardcoded since NCBI UCSC lookup may fail
        chromsizes = pd.DataFrame({
            "Chromosome": ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8",
                           "chr9","chr10","chr11","chr12","chr13","chr14","chr15",
                           "chr16","chr17","chr18","chr19","chrX","chrY"],
            "Start": [0]*21,
            "End": [195471971,182113224,160039680,156508116,151834684,149736546,
                    145441459,129401213,124595110,130694993,122082543,120129022,
                    120421639,124902244,104043685,98207768,94987271,90702639,
                    61431566,171031299,91744698],
        })
        log.info("NCBI UCSC lookup failed — using hardcoded mm10 chromsizes")
    with open(annot_path, "wb") as f:
        pickle.dump((gene_annotation, chromsizes), f)
log.info(f"Gene annotation: {len(gene_annotation)} entries")

# Convert Ensembl-style chromosome names to UCSC style if needed
_sample_chroms = set(gene_annotation["Chromosome"].astype(str).unique()[:10])
if not any(str(c).startswith("chr") for c in _sample_chroms):
    log.info("Converting chromosome names from Ensembl to UCSC style (adding 'chr' prefix)…")
    def _ensembl_to_ucsc(c):
        c = str(c)
        if c == "MT":
            return "chrM"
        elif c.startswith("chr"):
            return c
        else:
            return "chr" + c
    gene_annotation = gene_annotation.copy()
    gene_annotation["Chromosome"] = gene_annotation["Chromosome"].astype(str).map(_ensembl_to_ucsc)
    # Keep only standard chromosomes present in our ATAC regions
    _atac_chroms = set(c.split("-")[0] for c in scplus_obj.region_names if "-" in c)
    gene_annotation = gene_annotation[gene_annotation["Chromosome"].isin(_atac_chroms)]
    log.info(f"Gene annotation after filtering to ATAC chroms: {len(gene_annotation)} entries")

log.info("Computing search space (±150 kb from TSS)…")
search_space = get_search_space(
    scplus_region=set(scplus_obj.region_names),
    scplus_genes=set(scplus_obj.gene_names),
    gene_annotation=gene_annotation,
    chromsizes=chromsizes,
    use_gene_boundaries=False,
    upstream=(1000, 150000),
    downstream=(1000, 150000),
    extend_tss=(10, 10),
)
log.info(f"Search space: {len(search_space)} region–gene pairs")
# get_search_space emits colon-format names (chr1:1000-2000); scplus_obj uses hyphen format
# convert here so downstream filters in calculate_regions_to_genes_relationships match
if 'Name' in search_space.columns:
    search_space['Name'] = search_space['Name'].str.replace(':', '-', n=1, regex=False)
search_space.to_csv(os.path.join(OUT, "scenicplus/search_space.csv"), index=False)

# ── 7. Region-to-gene relationships ──────────────────────────────────────────
from scenicplus.enhancer_to_gene import calculate_regions_to_genes_relationships

df_acc = scplus_obj.to_df("ACC").T  # transpose: metacells × regions (columns = region names)
df_exp = scplus_obj.to_df("EXP")    # metacells × genes (columns = gene names)

r2g_path = os.path.join(OUT, "scenicplus/r2g_adj.csv")
if os.path.exists(r2g_path):
    log.info("Loading cached R2G adjacencies…")
    r2g_adj = pd.read_csv(r2g_path)
else:
    log.info("Computing region-to-gene relationships (GBM regression)…")
    log.info(f"  df_acc shape: {df_acc.shape}, df_exp shape: {df_exp.shape}")
    log.info(f"  df_acc cols sample: {list(df_acc.columns[:3])}")
    r2g_adj = calculate_regions_to_genes_relationships(
        df_exp_mtx=df_exp,
        df_acc_mtx=df_acc,
        search_space=search_space,
        temp_dir=TMP,
        mask_expr_dropout=False,
        importance_scoring_method="GBM",
        correlation_scoring_method="SR",
        n_cpu=4,
        add_distance=True,
    )
    r2g_adj.to_csv(r2g_path, index=False)
log.info(f"R2G adjacencies: {len(r2g_adj)} pairs")

# ── 8. TF-to-gene relationships ───────────────────────────────────────────────
log.info("Computing TF-to-gene relationships…")
from scenicplus.TF_to_gene import calculate_TFs_to_genes_relationships

# TF names: all TFs in cistromes that are also expressed genes
tf_names_direct   = list(cistromes_direct.var_names)
tf_names_extended = list(cistromes_extended.var_names)
all_tfs = list(set(tf_names_direct + tf_names_extended) & set(scplus_obj.gene_names))
log.info(f"TF candidates: {len(all_tfs)}")

tf2g_path = os.path.join(OUT, "scenicplus/tf2g_adj.csv")
if os.path.exists(tf2g_path):
    log.info("Loading cached TF2G adjacencies…")
    tf2g_adj = pd.read_csv(tf2g_path)
else:
    log.info("Computing TF-to-gene relationships (GBM)…")
    tf2g_adj = calculate_TFs_to_genes_relationships(
        df_exp_mtx=df_exp,
        tf_names=all_tfs,
        temp_dir=TMP,
        method="GBM",
        n_cpu=4,
        seed=555,
    )
    tf2g_adj.to_csv(tf2g_path, index=False)
log.info(f"TF2G adjacencies: {len(tf2g_adj)}")

# ── 9. Build GRN (eRegulons) ──────────────────────────────────────────────────
from scenicplus.grn_builder.gsea_approach import build_grn

er_csv_path = os.path.join(OUT, "scenicplus/eregulons.csv")
if os.path.exists(er_csv_path):
    log.info("Loading cached eRegulon DataFrame…")
    er_df = pd.read_csv(er_csv_path)
    eregulons = eregulons_ext = None  # not needed downstream; er_df is the source
    log.info(f"  Loaded {len(er_df)} region–gene links, "
             f"{er_df['TF'].nunique()} TFs, "
             f"{er_df['Region_signature_name'].nunique()} signatures")
else:
    log.info("Building eGRN…")
    eregulons = build_grn(
        tf_to_gene=tf2g_adj,
        region_to_gene=r2g_adj,
        cistromes=cistromes_direct,
        is_extended=False,
        temp_dir=TMP,
        order_regions_to_genes_by="importance",
        order_TFs_to_genes_by="importance",
        gsea_n_perm=1000,
        quantiles=(0.85, 0.90),
        top_n_regionTogenes_per_gene=(5, 10, 15),
        top_n_regionTogenes_per_region=(),
        rho_dichotomize_tf2g=True,
        rho_dichotomize_r2g=True,
        rho_dichotomize_eregulon=True,
        keep_only_activating=False,
        rho_threshold=0.03,
        NES_thr=0,
        adj_pval_thr=1,
        min_target_genes=5,
        n_cpu=4,
        seed=555,
    )
    eregulons_ext = build_grn(
        tf_to_gene=tf2g_adj,
        region_to_gene=r2g_adj,
        cistromes=cistromes_extended,
        is_extended=True,
        temp_dir=TMP,
        order_regions_to_genes_by="importance",
        order_TFs_to_genes_by="importance",
        gsea_n_perm=1000,
        quantiles=(0.85, 0.90),
        top_n_regionTogenes_per_gene=(5, 10, 15),
        rho_dichotomize_tf2g=True,
        rho_dichotomize_r2g=True,
        rho_dichotomize_eregulon=True,
        keep_only_activating=False,
        rho_threshold=0.03,
        NES_thr=0,
        adj_pval_thr=1,
        min_target_genes=5,
        n_cpu=4,
        seed=555,
    )
    log.info(f"Direct eRegulons  : {len(eregulons)}")
    log.info(f"Extended eRegulons: {len(eregulons_ext)}")
    er_df = None  # built below

# Convert eRegulon list to DataFrame (replicating scenicplus.utils.format_egrns logic)
def eregulons_to_df(er_list):
    """Convert eRegulon objects to a DataFrame with Region/Gene signature names."""
    dfs = []
    for er in er_list:
        if not er.regions2genes:
            continue
        df = pd.DataFrame.from_records(
            [tuple(r) for r in er.regions2genes],
            columns=['Region', 'Gene', 'R2G_importance', 'R2G_rho',
                     'R2G_importance_x_rho', 'R2G_importance_x_abs_rho']
        )
        tf = er.transcription_factor
        ext = "_extended" if er.is_extended else ""
        tf2g_sign = "_+" if "positive tf2g" in er.context else "_-"
        r2g_sign  = "_+" if "positive r2g"  in er.context else "_-"
        base = tf + ext + tf2g_sign + r2g_sign
        n_r = len(set(df.Region))
        n_g = len(set(df.Gene))
        df.insert(0, "TF", tf)
        df.insert(1, "is_extended", str(er.is_extended))
        df.insert(0, "Gene_signature_name",   f"{base}_({n_g}g)")
        df.insert(0, "Region_signature_name", f"{base}_({n_r}r)")
        dfs.append(df)
    if dfs:
        return pd.concat(dfs, ignore_index=True)
    return pd.DataFrame(columns=['Region_signature_name', 'Gene_signature_name',
                                  'TF', 'is_extended', 'Region', 'Gene',
                                  'R2G_importance', 'R2G_rho',
                                  'R2G_importance_x_rho', 'R2G_importance_x_abs_rho'])

if er_df is None:
    er_df = eregulons_to_df(eregulons + eregulons_ext)
    er_df.to_csv(er_csv_path, index=False)
log.info(f"eRegulon DataFrame: {len(er_df)} region–gene links, "
         f"{er_df['TF'].nunique()} TFs, "
         f"{er_df['Region_signature_name'].nunique()} signatures")

# ── 10. Score eRegulons (AUC) ─────────────────────────────────────────────────
log.info("Scoring eRegulons…")
from scenicplus.eregulon_enrichment import score_eRegulons

# pyscenic aucell uses fork-based shared memory; macOS spawn default breaks it.
# Force fork start method before AUC scoring (safe here — all joblib work is done).
import multiprocessing as _mp
try:
    _mp.set_start_method("fork", force=True)
except RuntimeError:
    pass

# er_df already has Region_signature_name, Gene_signature_name, Region, Gene columns
er_scores = score_eRegulons(
    eRegulons=er_df,
    gex_mtx=df_exp,
    acc_mtx=df_acc,
    auc_threshold=0.05,
    normalize=False,
    n_cpu=4,
)

for name, df in er_scores.items():
    df.to_csv(os.path.join(OUT, f"scenicplus/eregulon_scores_{name}.csv"))
    log.info(f"  Scores saved: eregulon_scores_{name}.csv")

with open(os.path.join(OUT, "scenicplus/eregulon_scores.pkl"), "wb") as f:
    pickle.dump(er_scores, f)

# ── 11. Regulon Specificity Scores (RSS) ─────────────────────────────────────
log.info("Computing Regulon Specificity Scores…")
try:
    from scenicplus.RSS import regulon_specificity_scores
    from scenicplus.scenicplus_mudata import ScenicPlusMuData

    scplus_mudata = ScenicPlusMuData.from_scenicplus_object(scplus_obj)
    rss = regulon_specificity_scores(
        scplus_mudata=scplus_mudata,
        variable="cell_type",
        modalities=["ACC_direct", "GEX_direct"],
    )
    rss.to_csv(os.path.join(OUT, "scenicplus/RSS.csv"))
    log.info(f"RSS saved: {rss.shape}")
except Exception as e:
    log.warning(f"RSS computation failed: {e}")

log.info("Done. All SCENIC+ outputs saved to:")
log.info(f"  {os.path.join(OUT, 'scenicplus')}")
