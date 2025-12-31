import pandas as pd
import requests
import time

input_csv = "/Users/Sheva/PDB/PDB_point_extraction/final_mapped_filtered_by_resolution.csv"
output_csv = "/Users/Sheva/PDB/PDB_point_extraction/final_best_resolution_per_uniprot_group.csv"

# Load CSV
df = pd.read_csv(input_csv)

# If your PDB IDs have chain info (e.g. '1ABC_A'), strip to just PDB code
def clean_pdb_id(pdb):
    if isinstance(pdb, str):
        return pdb.split('_')[0].lower()
    return pdb

df['pdb_id_clean'] = df['pdb_id'].apply(clean_pdb_id)

# Check if 'resolution' column exists, if not fetch from RCSB
if 'resolution' not in df.columns or df['resolution'].isnull().all():
    print("Fetching missing resolutions from RCSB PDB API...")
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
                resolution = float('nan')
            elif isinstance(resolution, list):
                resolution = resolution[0]
            resolution_cache[pdb_id] = resolution
            return resolution
        except Exception as e:
            print(f"Failed to get resolution for {pdb_id}: {e}")
            resolution_cache[pdb_id] = float('nan')
            return float('nan')

    df['resolution'] = df['pdb_id_clean'].apply(get_resolution)
else:
    print("Resolution column found, skipping fetch.")

# Convert resolution to numeric (NaNs for errors)
df['resolution'] = pd.to_numeric(df['resolution'], errors='coerce')

# Group by uniprot_position and used_window and get row with lowest resolution
group_cols = ['uniprot_position', 'used_window']

def get_best_resolution_group(group):
    idx_min = group['resolution'].idxmin()
    return group.loc[idx_min]

best_res_df = df.groupby(group_cols).apply(get_best_resolution_group).reset_index(drop=True)

# Save filtered CSV
best_res_df.to_csv(output_csv, index=False)
print(f"Saved best resolution per UniProt group to {output_csv}")
