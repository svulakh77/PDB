import os
import gzip
import pandas as pd
from Bio import PDB
from tqdm import tqdm  # Progress bar

# 📌 Directory where the .pdb1.gz files are stored
pdb_dir = "/Users/Sheva/PDB/output_directory"

# 📌 Output file to store extracted residue coordinates
output_file = "/Users/Sheva/PDB/residue_coordinates.csv"

# 📌 Biopython PDB parser
parser = PDB.PDBParser(QUIET=True)

# 📌 List to store residue coordinates
coordinates = []

# 📌 Loop through all .pdb1.gz files in the directory
pdb_files = [f for f in os.listdir(pdb_dir) if f.endswith(".pdb1.gz")]

for pdb_file in tqdm(pdb_files, desc="Processing PDBs"):
    pdb_id = pdb_file[:4].upper()  # Extract PDB ID
    file_path = os.path.join(pdb_dir, pdb_file)

    with gzip.open(file_path, "rt") as f:  # Open compressed file
        try:
            structure = parser.get_structure(pdb_id, f)

            for model in structure:  # Iterate over models
                for chain in model:  # Iterate over chains
                    for residue in chain:  # Iterate over residues
                        if "CA" in residue:  # Check for Alpha Carbon (CA)
                            ca_atom = residue["CA"]
                            ca_coords = ca_atom.get_coord()
                            coordinates.append([
                                pdb_id, chain.id, residue.id[1],  # Residue Number
                                ca_coords[0], ca_coords[1], ca_coords[2]
                            ])

        except Exception as e:
            print(f"⚠️ Error processing {pdb_id}: {e}")

# 📌 Save results to CSV
df_coords = pd.DataFrame(coordinates, columns=["PDB_ID", "Chain", "Residue_Number", "X", "Y", "Z"])
df_coords.to_csv(output_file, index=False)

print(f"✅ Saved residue coordinates to {output_file}")
