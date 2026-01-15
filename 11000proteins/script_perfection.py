#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd

# Input/output
infile  = "/Users/Sheva/PDB/11000proteins/interchain_filtered_protein_only_below3.5A.csv"
outfile = "/Users/Sheva/PDB/11000proteins/interchain_collapsed_cleaned.csv"

# --- Helper: collapse residue/distance groups ---
def to_ranges(nums):
    if not nums:
        return ""
    nums = list(nums)
    nums.sort()
    out = []
    start = prev = nums[0]
    for x in nums[1:]:
        if x == prev + 1:
            prev = x
        else:
            out.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = x
    out.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ",".join(out)

def collapse_group(g):
    g = g.copy()
    g["residue_found"] = pd.to_numeric(g["residue_found"], errors="coerce")
    g["distance"] = pd.to_numeric(g["distance"], errors="coerce")
    g = g.dropna(subset=["residue_found"]).sort_values("residue_found")

    residues = g["residue_found"].astype(int).tolist()
    windows  = g["window_found"].astype(str).tolist()
    dists    = g["distance"].round(3).astype(str).tolist()

    dmin, dmax = g["distance"].min(), g["distance"].max()
    n = len(g)

    res = g.get("resolution_angstroms")
    if res is not None:
        try:
            resol = pd.to_numeric(res, errors="coerce").iloc[0]
        except Exception:
            resol = None
    else:
        resol = None

    return pd.Series({
        "residue_found_list": ",".join(map(str, residues)),
        "residue_found_ranges": to_ranges(residues),
        "window_found_list": ",".join(windows),
        "distance_list": ",".join(dists),
        "contacts_in_group": n,
        "min_distance": dmin,
        "max_distance": dmax,
        "resolution_angstroms": resol,
    })

# --- Load and clean ---
df = pd.read_csv(infile, encoding="utf-8", dtype=str)
need = {"pdb_id","chain_desired","residue_desired","window_desired",
        "chain_found","residue_found","window_found","distance"}
missing = need - set(df.columns)
if missing:
    raise SystemExit(f"Missing required columns: {missing}")

# --- Group and collapse ---
group_cols = ["pdb_id","chain_desired","residue_desired","window_desired","chain_found"]
collapsed = (
    df.groupby(group_cols, dropna=False)
      .apply(collapse_group)
      .reset_index()
      .sort_values(group_cols + ["contacts_in_group"], ascending=[True]*6)
)

# --- Save clean UTF-8 CSV ---
collapsed.to_csv(outfile, index=False, encoding="utf-8")
print(f"✅ Clean, collapsed file written → {outfile}")
print(f"📊 Rows before: {len(df)} | after: {len(collapsed)}")
