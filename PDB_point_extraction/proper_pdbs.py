import os
import requests
from io import StringIO
import pandas as pd
from Bio.PDB import PDBParser
from Bio.Data.IUPACData import protein_letters_3to1

# Input CSV from your upload
input_file = "/Users/Sheva/PDB/blast_with_pdb_sequences.csv"
df = pd.read_csv(input_file, dtype=str)

# Extract PDB IDs
pdb_id_list = df["PDB_ID"].dropna().unique()

# Output folder
output_dir = "pdb_residue_tables"
os.makedirs(output_dir, exist_ok=True)

# Track already processed files
processed = set(f.replace(".csv", "") for f in os.listdir(output_dir) if f.endswith(".csv"))

# Residue mapping (3-letter → 1-letter)
residue_map = {k.upper(): v for k, v in protein_letters_3to1.items()}
residue_map.update({"MSE": "M", "SEC": "U", "PYL": "O"})

# Function to process one ID
def process_pdb_chain(pdb_id_chain):
    try:
        pdb_id, chain_id = pdb_id_chain.split("_")
        url = f"https://files.rcsb.org/download/{pdb_id.lower()}.pdb"
        response = requests.get(url)
        response.raise_for_status()
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, StringIO(response.text))
        
        residues = []
        position = 0
        for model in structure:
            for chain in model:
                if chain.id == chain_id:
                    for residue in chain:
                        if residue.id[0] == " ":
                            three = residue.resname.upper()
                            one = residue_map.get(three, "X")
                            num = residue.id[1]
                            residues.append((position, three, one, num))
                            position += 1
        
        out_df = pd.DataFrame(residues, columns=["Position", "3-letter", "1-letter", "Residue Number"])
        out_df.to_csv(os.path.join(output_dir, f"{pdb_id_chain}.csv"), index=False)
        print(f"✅ Saved: {pdb_id_chain}.csv")
    except Exception as e:
        print(f"❌ Error with {pdb_id_chain}: {e}")

# Process all
for pdb_id_chain in pdb_id_list:
    if pdb_id_chain in processed:
        print(f"⏭️ Skipping already processed: {pdb_id_chain}")
        continue
    process_pdb_chain(pdb_id_chain)



