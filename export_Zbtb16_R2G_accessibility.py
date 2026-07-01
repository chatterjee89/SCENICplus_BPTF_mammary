#!/usr/bin/env python
"""
export_Zbtb16_R2G_accessibility.py
Extract imputed chromatin accessibility for the 67 Zbtb16 R2G-linked regions,
aggregate by cell_type × condition (mean), and save for locus plotting.
"""
import os, pickle
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
OUT  = os.path.join(BASE, "output/Zbtb16")

print("Loading cisTopic objects...")
with open(os.path.join(BASE, "output/cistopic/cistopic_obj.pkl"), "rb") as f:
    cto = pickle.load(f)
with open(os.path.join(BASE, "output/cistopic/imputed_acc.pkl"), "rb") as f:
    imp = pickle.load(f)

r2g = pd.read_csv(os.path.join(BASE, "output/scenicplus/r2g_adj.csv"))
zbtb_regions = r2g[r2g["target"] == "Zbtb16"]["region"].tolist()

# Extract accessibility rows for the 67 regions
feat_idx = {r: i for i, r in enumerate(imp.feature_names)}
idx = [feat_idx[r] for r in zbtb_regions]

mtx = imp.mtx
sub = mtx[idx, :].toarray() if sp.issparse(mtx) else mtx[idx, :]
# sub shape: (67 regions) × (2681 cells)

acc_df = pd.DataFrame(sub.T, index=imp.cell_names, columns=zbtb_regions)

meta = cto.cell_data[["cell_type", "condition"]].copy()
meta.index = meta.index  # already aligned
acc_df = acc_df.join(meta)

# Mean accessibility per region per cell_type × condition group
groups = acc_df.groupby(["cell_type", "condition"])
rows = []
for (ct, cond), grp in groups:
    means = grp[zbtb_regions].mean()
    for reg, val in means.items():
        rows.append({"cell_type": ct, "condition": cond, "region": reg, "mean_acc": val})

agg = pd.DataFrame(rows)
print(agg.head())
print("Groups:", agg[["cell_type","condition"]].drop_duplicates().values.tolist())

out_path = os.path.join(OUT, "Zbtb16_R2G_region_accessibility_by_group.csv")
agg.to_csv(out_path, index=False)
print(f"Saved: {out_path}  ({len(agg)} rows)")
