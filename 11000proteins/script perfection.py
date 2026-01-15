#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import numpy as np

IN  = "/Users/Sheva/PDB/11000proteins/interchain_distances_results_with_windows_with_resolution.csv"
OUT = "/Users/Sheva/PDB/11000proteins/interchain_dedup_best_resolution.csv"
AUD = "/Users/Sheva/PDB/11000proteins/interchain_dedup_groups_audit.csv"

# Load
df = pd.read_csv(IN)

# Make sure these columns exist
need = ["pdb_id","chain_desired","residue_desired","window_desired",
        "chain_found","residue_found","window_found","distance","resolution_angstroms"]
missing = [c for c in need if c not in df.columns]
if missing:
    raise SystemExit(f"Missing required columns: {missing}")

# Coerce resolution & distance
df["resolution_angstroms"] = pd.to_numeric(df["resolution_angstroms"], errors="coerce")
df["distance"]             = pd.to_numeric(df["distance"], errors="coerce")

# We treat unknown resolution as worse than any known number
df["_res_rank"] = df["resolution_angstroms"].fillna(np.inf)

# ---- Define the duplicate key (IGNORE residue numbers) ----
# Keep same chain roles and windows; ignore residue_desired/found and pdb_id so we can compare across PDBs
dup_key = ["chain_desired","window_desired","chain_found","window_found"]
df["_dup_key"] = df[dup_key].astype(str).agg(" | ".join, axis=1)

# Audit: which keys have >1 candidates?
grp_sizes = df.groupby("_dup_key").size().rename("n_rows").reset_index()
dups_only = grp_sizes[grp_sizes["n_rows"] > 1]
dups_only.to_csv(AUD, index=False)

# Pick best per group: lowest resolution, then smallest distance, then arbitrary last tie-breaker
df_sorted = df.sort_values(by=["_dup_key","_res_rank","distance","pdb_id"], ascending=[True,True,True,True])

# Take first per group
best = df_sorted.groupby("_dup_key", as_index=False).first()

# Drop helper columns
best = best.drop(columns=["_dup_key","_res_rank"])
df   = df.drop(columns=["_dup_key","_res_rank"])

# Save results
best.to_csv(OUT, index=False)

# Tiny summary
n_in   = len(df)
n_keys = df.groupby(dup_key).ngroups
n_out  = len(best)
print(f"Input rows: {n_in}")
print(f"Unique duplicate groups (by {dup_key}): {n_keys}")
print(f"Kept rows (best per group): {n_out}")
print(f"→ Deduped file: {OUT}")
print(f"→ Groups audit (groups >1 row): {AUD}")
