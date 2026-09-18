#!/usr/bin/env python
# AI usage note: written with Claude (Anthropic), reviewed and validated by the author — see AI_DISCLOSURE.md for the full disclosure.
"""
00_build_consensus.py
Build a consensus peak set from 8 pseudobulk MACS2 narrowPeak files
(4 cell types × KO + WT).  Pipeline:
  1. Summit-centre each peak to ±250 bp (500 bp final width)
  2. Concatenate all 8 files
  3. bedtools sort → bedtools merge
  4. Keep standard chromosomes (chr1-19, chrX, chrY)
  5. Remove mm10 blacklisted regions
  6. Write data/ATAC/consensus_peaks.bed  (chr, start, end, name)
"""
import os, subprocess, tempfile
import pandas as pd
from tqdm import tqdm

HALF = 250   # half-width around summit → 500 bp peak

BASE      = os.path.expanduser("~/Documents/Coding/BPTF_scDataset")
PEAKS_DIR = os.path.join(BASE, "data/macs2_called_peaks")
BLACKLIST = os.path.join(BASE, "data/references/mm10-blacklist.v2.bed")
OUT_DIR   = os.path.join(BASE, "pySCENIC/data/ATAC")
os.makedirs(OUT_DIR, exist_ok=True)

BEDTOOLS  = os.path.expanduser("~/miniforge3/envs/scenicplus/bin/bedtools")

STANDARD_CHR = {f"chr{i}" for i in list(range(1, 20)) + ["X", "Y"]}

SAMPLES = [
    ("KO", "BL"), ("KO", "BMyo"), ("KO", "LASPs"), ("KO", "LHS"),
    ("WT", "BL"), ("WT", "BMyo"), ("WT", "LASPs"), ("WT", "LHS"),
]

# ── Step 1: Load, summit-centre, concatenate ──────────────────────────────────
print("Step 1/4  Summit-centring peaks (±250 bp)…")
rows = []
for cond, ct in tqdm(SAMPLES, unit="sample"):
    np_file = os.path.join(PEAKS_DIR, cond, f"{cond}_{ct}_peaks.filtered.narrowPeak")
    df = pd.read_csv(np_file, sep="\t", header=None,
                     names=["chr","start","end","name","score","strand",
                             "signalValue","pValue","qValue","summit"])
    df = df[df["chr"].isin(STANDARD_CHR)].copy()
    # Summit position in genome coords
    df["summit_abs"] = df["start"] + df["summit"]
    df["new_start"]  = (df["summit_abs"] - HALF).clip(lower=0)
    df["new_end"]    = df["summit_abs"] + HALF
    rows.append(df[["chr","new_start","new_end"]].rename(
        columns={"new_start":"start","new_end":"end"}))
    print(f"    {cond}_{ct}: {len(df):,} peaks")

all_peaks = pd.concat(rows, ignore_index=True)
print(f"\n  Total before merge: {len(all_peaks):,} intervals")

# ── Step 2: Sort + merge ──────────────────────────────────────────────────────
print("\nStep 2/4  bedtools sort + merge…")
with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp_all:
    all_peaks.to_csv(tmp_all, sep="\t", header=False, index=False)
    tmp_all_path = tmp_all.name

with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp_sorted:
    tmp_sorted_path = tmp_sorted.name

subprocess.run(f"{BEDTOOLS} sort -i {tmp_all_path} > {tmp_sorted_path}",
               shell=True, check=True)

with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp_merged:
    tmp_merged_path = tmp_merged.name

subprocess.run(f"{BEDTOOLS} merge -i {tmp_sorted_path} > {tmp_merged_path}",
               shell=True, check=True)

merged = pd.read_csv(tmp_merged_path, sep="\t", header=None,
                     names=["chr","start","end"])
print(f"  After merge: {len(merged):,} peaks")

# ── Step 3: Remove blacklisted regions ────────────────────────────────────────
print("\nStep 3/4  Removing blacklisted regions…")
with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp_filtered:
    tmp_filtered_path = tmp_filtered.name

subprocess.run(
    f"{BEDTOOLS} intersect -v -a {tmp_merged_path} -b {BLACKLIST} > {tmp_filtered_path}",
    shell=True, check=True)

filtered = pd.read_csv(tmp_filtered_path, sep="\t", header=None,
                        names=["chr","start","end"])
removed = len(merged) - len(filtered)
print(f"  After blacklist filter: {len(filtered):,} peaks  ({removed} removed)")

# ── Step 4: Write output ───────────────────────────────────────────────────────
print("\nStep 4/4  Writing output…")
filtered["name"] = (filtered["chr"].astype(str) + "-"
                    + filtered["start"].astype(str) + "-"
                    + filtered["end"].astype(str))

out_bed = os.path.join(OUT_DIR, "consensus_peaks.bed")
filtered[["chr","start","end","name"]].to_csv(out_bed, sep="\t",
                                               header=False, index=False)

out_txt = os.path.join(OUT_DIR, "peaks.txt")
filtered["name"].to_csv(out_txt, header=False, index=False)

print(f"\n  Saved: {out_bed}  ({len(filtered):,} peaks)")
print(f"  Saved: {out_txt}")

# Cleanup temps
for p in [tmp_all_path, tmp_sorted_path, tmp_merged_path, tmp_filtered_path]:
    os.unlink(p)

print("\nDone.")
