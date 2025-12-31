import pandas as pd

# === File paths ===
best_res_path = "/Users/Sheva/PDB/PDB_point_extraction/grouped_window_matches.csv"
final_mapped_path = "/Users/Sheva/PDB/PDB_point_extraction/final_mapped_filtered_by_resolution.csv"
output_path = "/Users/Sheva/PDB/PDB_point_extraction/merged_with_uniprot_info.csv"

# === Load data ===
df_best = pd.read_csv(best_res_path)
df_final = pd.read_csv(final_mapped_path)

# === Clean PDB ID (remove _A, _B etc.) ===
def clean_pdb_id(pdb_id):
    return pdb_id.split('_')[0].upper() if isinstance(pdb_id, str) else pdb_id

df_best['pdb_id_clean'] = df_best['pdb_id'].apply(clean_pdb_id)
df_final['pdb_id_clean'] = df_final['pdb_id'].apply(clean_pdb_id)

# === Ensure residue columns are numeric ===
df_best['residue_desired'] = pd.to_numeric(df_best['residue_desired'], errors='coerce')
df_final['pdb_center_residue_number'] = pd.to_numeric(df_final['pdb_center_residue_number'], errors='coerce')

# === Merge on pdb_id_clean and residue number ===
merged = pd.merge(
    df_best,
    df_final[['pdb_id_clean', 'pdb_center_residue_number', 'clustal_file', 'uniprot_position', 'uniprot_window']],
    left_on=['pdb_id_clean', 'residue_desired'],
    right_on=['pdb_id_clean', 'pdb_center_residue_number'],
    how='inner'
)

# === Extract UniProt ID from clustal_file ===
def extract_uniprot_id(clustal_file):
    if isinstance(clustal_file, str):
        parts = clustal_file.split('_')
        if len(parts) >= 3:
            uniprot = parts[2]
            return uniprot.replace('.fasta', '')
    return None

merged['uniprot_id'] = merged['clustal_file'].apply(extract_uniprot_id)

# === Drop unnecessary columns ===
cols_to_drop = ['clustal_file', 'pdb_center_residue_number', 'pdb_id_clean', 'group_id']
merged.drop(columns=[col for col in cols_to_drop if col in merged.columns], inplace=True)

# === Reorder columns (UniProt first) ===
first_cols = ['uniprot_id', 'uniprot_position', 'uniprot_window']
remaining_cols = [c for c in merged.columns if c not in first_cols]
merged_final = merged[first_cols + remaining_cols]

# === Save to CSV ===
merged_final.to_csv(output_path, index=False)
print(f"✅ Done! Merged file saved at:\n{output_path}")
