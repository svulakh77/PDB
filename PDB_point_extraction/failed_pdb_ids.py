import os
import requests
from io import StringIO
import pandas as pd
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.Data.IUPACData import protein_letters_3to1

# List of missing PDB_ID_Chain strings
missing_ids = [
    "5O09_1B", "5O09_2A", "6TF9_hP1", "6U42_0C", "6U42_0F", "6V6S_a", "7AS4_2", "7MIZ_A2", "7MIZ_A3",
    "7QUP_10D", "7RRO_AC", "7RRO_AD", "7TNT_2B", "7TNT_3B", "7XN6_C", "8C5C_b", "8G3D_AC", "8G4L_an",
    "8I7O_AG", "8I7O_AH", "8OTZ_AC", "8Q6T_P", "8RZW_B", "8SNB_AB", "8SNB_AD", "9CPC_AE", "9CPC_AL",
    "9E2G_AC", "9E2G_AD", "9E78_AB", "9E78_AC", "9G3X_h"
]

# Output directory
output_dir = "/Users/Sheva/PDB/PDB_point_extraction/pdb_residue_tables"
os.makedirs(output_dir, exist_ok=True)

# Residue mapping
residue_map = {k.upper(): v for k, v in protein_letters_3to1.items()}
residue_map.update({"MSE": "M", "SEC": "U", "PYL": "O"})

# Already saved
processed = set(f.replace(".csv", "") for f in os.listdir(output_dir) if f.endswith(".csv"))

def process_cif_chain(pdb_id_chain):
    if pdb_id_chain in processed:
        print(f"⏭️ Skipping already processed: {pdb_id_chain}")
        return

    try:
        pdb_id, chain_id = pdb_id_chain.split("_")
        url = f"https://files.rcsb.org/download/{pdb_id.lower()}.cif"
        response = requests.get(url)
        response.raise_for_status()

        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure(pdb_id, StringIO(response.text))

        residues = []
        position = 0
        for model in structure:
            for chain in model:
                if chain.id.strip() == chain_id:
                    for residue in chain:
                        if residue.id[0] == " ":
                            three = residue.resname.upper()
                            one = residue_map.get(three, "X")
                            num = residue.id[1]
                            residues.append((position, three, one, num))
                            position += 1

        if not residues:
            print(f"⚠️ No residues found for {pdb_id_chain}")
            return

        df = pd.DataFrame(residues, columns=["Position", "3-letter", "1-letter", "Residue Number"])
        df.to_csv(os.path.join(output_dir, f"{pdb_id_chain}.csv"), index=False)
        print(f"✅ Saved: {pdb_id_chain}.csv")

    except Exception as e:
        print(f"❌ Error with {pdb_id_chain}: {e}")

# Run for each missing entry
for pdb_id_chain in missing_ids:
    process_cif_chain(pdb_id_chain)

