#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
from pathlib import Path

# ========= FILE PATHS =========
INTERCHAIN = "/Users/Sheva/PDB/11000proteins/pdb_contacts_STRICT.csv"
FINAL_MAPPED = "/Users/Sheva/PDB/11000proteins/final_mapped_pdb_residues_ADAPTIVE.csv"
OUT = "/Users/Sheva/PDB/11000proteins/pdb_contacts_STRICT_with_uniprot.csv"

# Enforce that the structural seed 3-mer equals the final_mapped pdb_window
ENFORCE_SEED_WINDOW_MATCH = True  # set to False if you want to keep mismatches

# ========= LOAD INTERCHAIN RESULTS =========
print(f"Loading interchain contacts from:\n  {INTERCHAIN}")
ic = pd.read_csv(INTERCHAIN, dtype=str)

# Normalize key columns
ic["pdb_id"] = ic["pdb_id"].astype(str).str.strip()
ic["pdb_base"] = ic["pdb_id"].str[:4].str.lower()
ic["chain_desired"] = ic["chain_desired"].astype(str).str.strip()
ic["residue_desired"] = pd.to_numeric(ic["residue_desired"], errors="coerce").astype("Int64")
ic["window_desired"] = ic.get("window_desired", pd.Series([None]*len(ic))).astype(str)

print(f"Interchain contacts: {len(ic):,}")

# ========= LOAD FINAL_MAPPED (UniProt reference) =========
print(f"Loading mapping reference from:\n  {FINAL_MAPPED}")
fm = pd.read_csv(FINAL_MAPPED, dtype=str)

# Case-insensitive column handling
cols_l = {c.lower(): c for c in fm.columns}
need = ["pdb_id", "pdb_center_residue_number", "uniprot_id", "uniprot_position", "uniprot_window", "pdb_window"]
missing = [k for k in need if k not in cols_l]
if missing:
    raise SystemExit(f"❌ Missing required columns in final_mapped: {missing}")

fm = fm.rename(columns={
    cols_l["pdb_id"]: "pdb_id",
    cols_l["pdb_center_residue_number"]: "pdb_center_residue_number",
    cols_l["uniprot_id"]: "uniprot_id",
    cols_l["uniprot_position"]: "uniprot_position",
    cols_l["uniprot_window"]: "uniprot_window",
    cols_l["pdb_window"]: "pdb_window",
})

# Derive merge keys
fm["pdb_id"] = fm["pdb_id"].astype(str).str.strip()
fm = fm[fm["pdb_id"].str.contains("_", na=False)].copy()
fm["pdb_base"] = fm["pdb_id"].str.split("_").str[0].str.lower()
fm["chain_desired"] = fm["pdb_id"].str.split("_").str[1]
fm["residue_desired"] = pd.to_numeric(fm["pdb_center_residue_number"], errors="coerce").astype("Int64")

# Keep only what we need before collapsing duplicates
fm = fm[[
    "pdb_base", "chain_desired", "residue_desired",
    "uniprot_id", "uniprot_position", "uniprot_window", "pdb_window"
]].copy()

# ---------- Collapse duplicates on the seed key ----------
def _uniq_join(series):
    vals = [str(x) for x in series.dropna().astype(str)]
    # keep order-stable uniques
    seen, out = set(), []
    for v in vals:
        if v not in seen:
            seen.add(v)
            out.append(v)
    return ";".join(out) if out else pd.NA

fm_agg = (fm
    .groupby(["pdb_base", "chain_desired", "residue_desired"], dropna=False)
    .agg({
        "uniprot_id": _uniq_join,
        "uniprot_position": _uniq_join,
        "uniprot_window": _uniq_join,
        "pdb_window": _uniq_join,  # may be multiple if the same seed mapped multiple ways
    })
    .reset_index()
    .rename(columns={"pdb_window": "pdb_window_from_final"})
)

print(f"Mapping reference rows (after collapsing duplicates): {len(fm_agg):,}")

# ========= MERGE =========
merged = ic.merge(
    fm_agg,
    how="left",
    on=["pdb_base", "chain_desired", "residue_desired"],  # now many-to-one by construction
    copy=False,
)

# Optional: enforce seed window match (strict)
if ENFORCE_SEED_WINDOW_MATCH:
    # Keep rows where window_desired appears in the final_mapped window(s).
    # (pdb_window_from_final may be a semicolon-joined list)
    def _match_ok(row):
        wd = str(row.get("window_desired") or "").strip()
        wf = str(row.get("pdb_window_from_final") or "").strip()
        if not wd or not wf:
            return False
        # if multiple windows present, accept if any matches
        return any(wd == w.strip() for w in wf.split(";") if w.strip())

    before = len(merged)
    merged = merged[merged.apply(_match_ok, axis=1)].copy()
    print(f"Applied window match filter: kept {len(merged):,} / {before:,}")

# ========= REORDER / SAVE =========
# Put UniProt info up front
col_order = [
    "uniprot_id", "uniprot_position", "uniprot_window",
    "pdb_window_from_final",
    "pdb_id", "pdb_base", "chain_desired", "residue_desired", "window_desired",
    "chain_found", "residue_found", "window_found", "distance"
]
rest = [c for c in merged.columns if c not in col_order]
final = merged[col_order + rest]

Path(OUT).parent.mkdir(parents=True, exist_ok=True)
final.to_csv(OUT, index=False)

print("\n✅ Merge complete!")
print(f"  Contacts in:       {len(ic):,}")
print(f"  Matched to seeds:  {final['uniprot_id'].notna().sum():,}")
print(f"  Unique UniProt IDs:{final['uniprot_id'].fillna('').str.split(';').explode().replace('', pd.NA).dropna().nunique():,}")
print(f"  → Saved to: {OUT}")
