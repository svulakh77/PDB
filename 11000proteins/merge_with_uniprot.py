#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import os

# --- INPUTS (edit these 2 paths if yours differ) ---
MAPPING = "/Users/Sheva/PDB/11000proteins/final_mapped_pdb_residues_ADAPTIVE.csv"
COLLAPSED = "/Users/Sheva/PDB/11000proteins/interchain_collapsed_cleaned.csv"
OUT = "/Users/Sheva/PDB/11000proteins/interchain_collapsed_with_uniprot_FIRST.csv"

# ---- load files ----
map_df = pd.read_csv(MAPPING, dtype=str)
col_df = pd.read_csv(COLLAPSED, dtype=str)

# mapping file expected cols: pdb_id, pdb_center_residue_number, uniprot_id, uniprot_position, uniprot_window, pdb_window
# collapsed file expected cols: pdb_id, chain_desired, residue_desired, window_desired, chain_found, residue_found_list, distance_list, resolution_angstroms

# --- normalize keys for a safe merge ---
# mapping: split pdb_id like "6T90_D" into code + chain
m = map_df.copy()
m["pdb_id"] = m["pdb_id"].astype(str)
m = m[m["pdb_id"].str.contains("_", na=False)].copy()
m["pdb_code"] = m["pdb_id"].str.split("_").str[0].str.upper()
m["pdb_chain"] = m["pdb_id"].str.split("_").str[1]
m["pdb_center_residue_number"] = pd.to_numeric(m["pdb_center_residue_number"], errors="coerce").astype("Int64")

# collapsed: ensure types & uppercase PDB code
c = col_df.copy()
c["pdb_id"] = c["pdb_id"].astype(str).str.upper()
c["residue_desired"] = pd.to_numeric(c["residue_desired"], errors="coerce").astype("Int64")

# --- merge on (pdb_code, chain_desired, residue_desired == mapped center residue) ---
key_cols_map = ["pdb_code", "pdb_chain", "pdb_center_residue_number"]
key_cols_col = ["pdb_id", "chain_desired", "residue_desired"]

merged = c.merge(
    m.rename(columns={
        "pdb_code": "m_pdb_code",
        "pdb_chain": "m_chain",
        "pdb_center_residue_number": "m_resnum"
    }),
    left_on=key_cols_col,
    right_on=["m_pdb_code", "m_chain", "m_resnum"],
    how="left",
    suffixes=("", "_map")
)

# build the UniProt site text: "POSITION: WINDOW"
merged["uniprot_position"] = pd.to_numeric(merged.get("uniprot_position"), errors="coerce").astype("Int64")
merged["uniprot_site"] = merged.apply(
    lambda r: (f"{int(r['uniprot_position'])}: {r['uniprot_window']}"
               if pd.notna(r["uniprot_position"]) and pd.notna(r.get("uniprot_window"))
               else ""), axis=1
)

# reorder columns: uniprot_id, uniprot_site, then the rest
front = ["uniprot_id", "uniprot_site"]
rest = [c for c in merged.columns if c not in front]
final = merged[front + rest]

# optional: sort for readability (by uniprot_id then pdb_id)
final = final.sort_values(["uniprot_id", "pdb_id", "chain_desired", "residue_desired"], na_position="last")

# write out
os.makedirs(os.path.dirname(OUT), exist_ok=True)
final.to_csv(OUT, index=False)
print(f"✅ wrote: {OUT}\nrows={len(final)} with UniProt annotated first.")
