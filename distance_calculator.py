import os
import zipfile
import gzip
import shutil
import pandas as pd
import numpy as np
from Bio import PDB
from tqdm import tqdm

# 📂 **Define Paths**
pdb_dir = "/Users/Sheva/PDB/output_directory"  # Change to the directory with zipped PDBs
csv_file = "/Users/Sheva/PDB/matching_pdbs_with_uniprot.csv"  # UniProt-PDB matching file
output_dir = "/Users/Sheva/PDB/extracted_pdbs"  # Where to extract PDBs
os.makedirs(output_dir, exist_ok=True)

# ✅ **Load CSV File**
df_pdbs = pd.read_csv(csv_file)

# ✅ **Fix Missing Columns**
if "Residue_Number" not in df_pdbs.columns:
    print("❌ ERROR: 'Residue_Number' column is missing from CSV!")
    exit()

# 🏗 **Extract PDB Mapping**
pdb_files = {}  # UniProt_ID -> List of PDB IDs
for _, row in df_pdbs.iterrows():
    uniprot_id = row["UniProt_ID"].split("|")[1]  # Extract UniProt Accession
    pdb_list = str(row["Matching_PDBs"]).replace(" ", "").split(";")
    pdb_files[uniprot_id] = [pdb.upper().strip() for pdb in pdb_list]  # Normalize

# 📂 **Extract PDB Files**
for file in tqdm(os.listdir(pdb_dir), desc="Extracting PDBs"):
    file_path = os.path.join(pdb_dir, file)
    file_name, ext = os.path.splitext(file)
    pdb_id = file_name.upper().strip()

    # 🔍 **Check if this PDB ID is needed**
    if any(pdb_id in v for v in pdb_files.values()):
        if ext in [".zip", ".gz", ".pdb", ".pdb1"]:
            try:
                # 📦 **Extract ZIP Files**
                if ext == ".zip":
                    with zipfile.ZipFile(file_path, "r") as z:
                        for pdb_name in z.namelist():
                            pdb_name_clean = os.path.splitext(pdb_name)[0].upper()
                            if any(pdb_name_clean in v for v in pdb_files.values()):
                                z.extract(pdb_name, output_dir)
                
                # 📦 **Extract GZ Files**
                elif ext == ".gz":
                    with gzip.open(file_path, "rb") as gz_file:
                        out_path = os.path.join(output_dir, f"{pdb_id}.pdb")
                        with open(out_path, "wb") as out_file:
                            shutil.copyfileobj(gz_file, out_file)

                # 📦 **Move PDB/PDB1 Files**
                elif ext in [".pdb", ".pdb1"]:
                    shutil.copy(file_path, os.path.join(output_dir, f"{pdb_id}.pdb"))

            except Exception as e:
                print(f"⚠️ ERROR extracting {file}: {e}")

print("✅ Extraction complete!")

# 🧬 **Initialize PDB Parser**
parser = PDB.PDBParser(QUIET=True)

# 🏗 **Function to Extract Cα Coordinates**
def get_ca_coordinates(pdb_file, uniprot_id, residues):
    """ Extracts the Cα coordinates of the given residue numbers. """
    print(f"🔍 Checking PDB: {pdb_file}")
    try:
        structure = parser.get_structure(uniprot_id, pdb_file)
    except Exception as e:
        print(f"⚠️ ERROR parsing {pdb_file}: {e}")
        return {}

    ca_coords = {}
    for model in structure:
        for chain in model:
            for residue in chain:
                res_id = residue.get_id()[1]  # Extract residue number
                if res_id in residues:
                    ca = residue["CA"] if "CA" in residue else None
                    if ca:
                        ca_coords[res_id] = np.array(ca.coord)
                        print(f"✅ Found Cα for residue {res_id}: {ca.coord}")

    return ca_coords

# 🏗 **Compute Residue Distances**
distance_results = []

for uniprot_id, pdb_list in tqdm(pdb_files.items(), desc="Processing PDBs"):
    for pdb_id in pdb_list:
        pdb_file = os.path.join(output_dir, f"{pdb_id}.pdb")
        if not os.path.exists(pdb_file):
            print(f"⚠️ Missing expected PDB file: {pdb_id}.pdb")
            continue

        # 🔍 **Get Residue Numbers for this UniProt ID**
        residues = df_pdbs[df_pdbs["UniProt_ID"].str.contains(uniprot_id)]["Residue_Number"].dropna()
        
        # ✅ **Ensure Residues Are Integers**
        try:
            residues = residues.astype(int).tolist()
        except ValueError:
            print(f"⚠️ ERROR: Non-integer residues found for {uniprot_id}")
            continue

        print(f"🔢 Residues for {uniprot_id}: {residues}")

        # 🔍 **Extract Cα Coordinates**
        ca_coords = get_ca_coordinates(pdb_file, uniprot_id, residues)

        # ✅ **Compute Pairwise Distances**
        res_ids = list(ca_coords.keys())
        for i in range(len(res_ids)):
            for j in range(i + 1, len(res_ids)):  # Avoid duplicate pairs
                res1, res2 = res_ids[i], res_ids[j]
                dist = np.linalg.norm(ca_coords[res1] - ca_coords[res2])
                distance_results.append([uniprot_id, pdb_id, res1, res2, dist])

# 📂 **Save Results**
df_distances = pd.DataFrame(distance_results, columns=["UniProt_ID", "PDB_ID", "Residue_1", "Residue_2", "Distance"])
output_file = "/Users/Sheva/PDB/residue_distances.csv"
df_distances.to_csv(output_file, index=False)
print(f"✅ Distance calculations saved to {output_file}!")
