import pandas as pd
import requests

# === Load CSV ===
input_path = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_with_windows_over95.csv"
output_path = "/Users/Sheva/PDB/PDB_point_extraction/grouped_window_matches.csv"
df = pd.read_csv(input_path)

# === 3-letter to 1-letter amino acid map ===
aa3to1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "---": "-", "--": "-", "-": "-"
}

# === Convert 3-letter window to 1-letter window, handling dashes and gaps ===
def convert_window(window):
    if not isinstance(window, str) or len(window) < 3:
        return "XXX"
    parts = [window[i:i+3] for i in range(0, len(window), 3)]
    converted = []
    for res in parts:
        cleaned = res.strip("-").upper()
        if not cleaned:  # just dashes
            converted.append("-")
        else:
            converted.append(aa3to1.get(cleaned, "X"))
    return ''.join(converted)

df["window_desired"] = df["window_desired"].apply(convert_window)
df["window_found"] = df["window_found"].apply(convert_window)

# === Canonical window pair (unordered) ===
def canonical_window_pair(row):
    return tuple(sorted([row["window_desired"], row["window_found"]]))

df["window_pair_key"] = df.apply(canonical_window_pair, axis=1)
df["group_id"] = df.groupby("window_pair_key").ngroup() + 1
df.drop(columns=["window_pair_key"], inplace=True)

# === Fetch metadata from RCSB ===
def fetch_pdb_metadata(pdb_id):
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id.lower()}"
    try:
        r = requests.get(url)
        r.raise_for_status()
        data = r.json()
        resolution = data.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
        name = data.get("struct", {}).get("title", "")
        return resolution, name
    except:
        return None, ""

# === Fetch metadata for all PDBs ===
unique_pdbs = df["pdb_id"].unique()
metadata = {pdb: fetch_pdb_metadata(pdb) for pdb in unique_pdbs}
res_map = {pdb: meta[0] for pdb, meta in metadata.items()}
name_map = {pdb: meta[1] for pdb, meta in metadata.items()}

df["resolution"] = df["pdb_id"].map(res_map)
df["protein_name"] = df["pdb_id"].map(name_map)

# === Clean and filter resolution properly ===
df["resolution"] = pd.to_numeric(df["resolution"], errors="coerce")
df = df[df["resolution"].notnull() & (df["resolution"] <= 3.5)]

# === Keep best-resolution match per group ===
df_best = df.sort_values(by=["group_id", "resolution"]).groupby("group_id", as_index=False).first()
df_best = df_best.sort_values(by="group_id")

# === Save result ===
df_best.to_csv(output_path, index=False)
print(f"✅ Saved: {output_path} — best match per group, resolution ≤ 3.5 Å, and windows in 1-letter format.")
