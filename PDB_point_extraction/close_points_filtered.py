import pandas as pd

# File paths
best_res_path = "/Users/Sheva/PDB/PDB_point_extraction/best_resolution_per_group_filtered_3.5.csv"
final_best_path = "/Users/Sheva/PDB/PDB_point_extraction/final_best_resolution_per_uniprot_group.csv"
output_path = "/Users/Sheva/PDB/PDB_point_extraction/best_res_filtered_by_final_best.csv"

# Load dataframes
df_best_res = pd.read_csv(best_res_path)
df_final_best = pd.read_csv(final_best_path)

# Normalize PDB IDs to lowercase to avoid case mismatches
pdbs_to_keep = set(df_final_best['pdb_id_clean'].str.lower())

# Filter best_res dataframe using 'spdb_id' column to keep only rows where pdb_id is in pdbs_to_keep (case-insensitive)
df_filtered = df_best_res[df_best_res['spdb_id'].str.lower().isin(pdbs_to_keep)]

# Save the filtered dataframe to CSV
df_filtered.to_csv(output_path, index=False)

print(f"Filtered {len(df_filtered)} rows with PDB IDs present in final_best. Saved to {output_path}")
