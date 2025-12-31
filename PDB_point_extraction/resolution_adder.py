import pandas as pd
import requests

input_csv = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_grouped - Sheet1.csv"
output_csv = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_with_resolution.csv"
output_best_csv = "/Users/Sheva/PDB/PDB_point_extraction/best_resolution_per_group.csv"

# Load CSV
df = pd.read_csv(input_csv)

# If your PDB IDs have chain info (e.g. '1ABC_A'), strip to just PDB code
def clean_pdb_id(pdb):
    return pdb.split('_')[0].lower()

df['pdb_id_clean'] = df['spdb_id'].apply(clean_pdb_id)

# Cache to avoid repeated queries
resolution_cache = {}

def get_resolution(pdb_id):
    if pdb_id in resolution_cache:
        return resolution_cache[pdb_id]

    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    try:
        response = requests.get(url)
        response.raise_for_status()
        data = response.json()
        resolution = data.get('rcsb_entry_info', {}).get('resolution_combined')
        if resolution is None:
            resolution = "N/A"
        elif isinstance(resolution, list):
            resolution = resolution[0]
        resolution_cache[pdb_id] = resolution
        return resolution
    except Exception as e:
        print(f"Failed to get resolution for {pdb_id}: {e}")
        resolution_cache[pdb_id] = "Error"
        return "Error"

print("Fetching resolutions for PDBs...")

df['resolution'] = df['pdb_id_clean'].apply(get_resolution)

# Reorder columns: put 'spdb_id' first, 'resolution' second, then the rest
cols = list(df.columns)
cols.remove('spdb_id')
cols.remove('resolution')
new_order = ['spdb_id', 'resolution'] + cols
df = df[new_order]

# Save the full DataFrame with resolutions
df.to_csv(output_csv, index=False)
print(f"Done! Results saved to {output_csv}")

# Convert resolution to numeric, coercing errors to NaN
df['resolution_numeric'] = pd.to_numeric(df['resolution'], errors='coerce')

# Find the index of the row with the lowest resolution per group_id
idx = df.groupby('group_id')['resolution_numeric'].idxmin()

# Select those rows
df_best_res = df.loc[idx].copy()

# Drop the helper numeric column
df_best_res = df_best_res.drop(columns=['resolution_numeric'])

# Save best resolution per group_id
df_best_res.to_csv(output_best_csv, index=False)
print(f"Best resolution entries per group saved to {output_best_csv}")
