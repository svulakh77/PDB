import os
import pandas as pd
import re

# Paths (UPDATE THESE)
csv_file = "/Users/Sheva/PDB/blast_results.csv"  # BLAST results CSV file
output_directory = "/Users/Sheva/PDB/output_directory"  # Directory containing downloaded PDBs
output_csv = "/Users/Sheva/PDB/matching_pdbs_with_uniprot.csv"  # Output file for matched PDBs

# Step 1: Extract PDB IDs from BLAST results
df = pd.read_csv(csv_file)

pdb_ids_from_csv = set()
uniprot_pdb_mapping = {}

for _, row in df.iterrows():
    uniprot_id = row["UniProt_ID"]
    pdb_hsp_column = str(row["PDB_Hsp"])  # Ensure it's a string
    pdb_ids = {pdb.upper() for pdb in re.findall(r"pdb\|(\w{4})\|", pdb_hsp_column)}  # Extract PDB IDs

    pdb_ids_from_csv.update(pdb_ids)
    uniprot_pdb_mapping[uniprot_id] = pdb_ids

print(f"🔍 Extracted {len(pdb_ids_from_csv)} unique PDB IDs from BLAST results.")

# Step 2: Extract available PDB filenames from output_directory
pdb_files_in_directory = {
    re.sub(r"_updated_combined", "", os.path.splitext(file)[0].split('.')[0].upper())  
    for file in os.listdir(output_directory) if file.endswith(".pdb1.gz")
}

print(f"📂 Found {len(pdb_files_in_directory)} PDB files in output_directory.")

# Step 3: Match PDBs
results = []
for uniprot_id, pdb_ids in uniprot_pdb_mapping.items():
    matching_pdbs = {pdb for pdb in pdb_ids if pdb in pdb_files_in_directory}
    
    results.append({
        "UniProt_ID": uniprot_id,
        "Num_PDBs": len(pdb_ids),
        "Matching_PDBs_Count": len(matching_pdbs),
        "Matching_PDBs": "; ".join(sorted(matching_pdbs)) if matching_pdbs else "None"
    })

# Step 4: Save to CSV
df_results = pd.DataFrame(results)
df_results.to_csv(output_csv, index=False)

print(f"✅ Matching PDBs saved to: {output_csv}")
print("\n🔍 DEBUGGING INFORMATION:")
print(df_results.head(10))  # Show first 10 rows for verification


