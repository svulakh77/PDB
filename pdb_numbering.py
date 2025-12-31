import os
import pandas as pd

# File Paths
alignment_folder = "/Users/Sheva/PDB/clustal_omega_unzipped/clustal_omega_files_short"  # Folder with clustal_aln files
hsm_file = "/Users/Sheva/PDB/HSM_fixed_2.csv"  # HSM file with UniProt numbering
output_file = "/Users/Sheva/PDB/PDB_positions.csv"  # Output file

# Function to extract mappings from a Clustal alignment file
def extract_mappings_from_clustal(file_path, mapping_dict, pdb_dict):
    with open(file_path, "r") as f:
        lines = f.readlines()

    uniprot_id, pdb_id = None, None
    uniprot_seq_accum = ""
    pdb_seq_accum = ""

    for line in lines:
        if line.startswith(" ") or line.startswith("CLUSTAL") or line.strip() == "":
            continue  # skip alignment markers and headers

        parts = line.strip().split()
        if len(parts) != 2:
            continue  # skip bad lines

        name, seq = parts

        # Figure out who is who
        if uniprot_id is None and ("_" not in name):
            uniprot_id = name.split("|")[1] if "|" in name else name
        elif pdb_id is None and ("_" in name):
            pdb_id = name

        # Accumulate sequences
        if name == uniprot_id:
            uniprot_seq_accum += seq
        elif name == pdb_id:
            pdb_seq_accum += seq

    # After reading entire file, build position mapping
    uniprot_pos = 0
    pdb_pos = 0

    for u, p in zip(uniprot_seq_accum, pdb_seq_accum):
        if u != "-":
            uniprot_pos += 1
        if p != "-":
            pdb_pos += 1
        if u != "-" and p != "-":
            mapping_dict[(uniprot_id, uniprot_pos, pdb_id)] = pdb_pos
            if uniprot_id not in pdb_dict:
                pdb_dict[uniprot_id] = []
            if pdb_id not in pdb_dict[uniprot_id]:
                pdb_dict[uniprot_id].append(pdb_id)

# Step 1: Extract all mappings
mapping_dict = {}  # {(UniProt_ID, UniProt_Pos, PDB_ID): PDB_Pos}
pdb_dict = {}      # {UniProt_ID: [PDB_IDs]}

for filename in os.listdir(alignment_folder):
    if filename.endswith(".clustal_aln"):
        file_path = os.path.join(alignment_folder, filename)
        extract_mappings_from_clustal(file_path, mapping_dict, pdb_dict)

print("✅ Total mappings extracted:", len(mapping_dict))
print("✅ Total proteins with PDB structures:", len(pdb_dict))

# Step 2: Load HSM File
hsm_df = pd.read_csv(hsm_file, dtype=str)

# Step 3: Map UniProt HSM positions to PDB positions
output_data = []
processed_rows = set()

for _, row in hsm_df.iterrows():
    uniprot_id = row["0"]
    if uniprot_id not in pdb_dict:
        continue

    for pdb_id in pdb_dict[uniprot_id]:
        if (uniprot_id, pdb_id) in processed_rows:
            continue
        processed_rows.add((uniprot_id, pdb_id))

        mapped_positions = [uniprot_id, pdb_id]

        for col in hsm_df.columns[1:]:
            try:
                uni_pos = int(row[col])
                pdb_pos = mapping_dict.get((uniprot_id, uni_pos, pdb_id), "")
                mapped_positions.append(pdb_pos)
            except ValueError:
                mapped_positions.append("")

        output_data.append(mapped_positions)

# Step 4: Save output
output_columns = ["UniProt ID", "PDB ID"] + list(hsm_df.columns[1:])
output_df = pd.DataFrame(output_data, columns=output_columns)
output_df.to_csv(output_file, index=False)

print(f"🎯 Successfully processed and saved to: {output_file}")
from Bio.PDB import PDBParser
import os

# Paths
pdb_folder = "/Users/Sheva/PDB/pdb_files"  # Folder with .ent files
input_file = "/Users/Sheva/PDB/PDB_positions.csv"  # Output from your previous script
output_file_with_real_numbers = "/Users/Sheva/PDB/PDB_positions_with_real_numbers.csv"

# Load your mapped file
df = pd.read_csv(input_file, dtype=str)

# Helper function to get real residue numbers for a chain
def get_real_residue_numbers(pdb_id_chain, pdb_folder):
    try:
        pdb_id, chain_id = pdb_id_chain.split("_")
        pdb_path = os.path.join(pdb_folder, f"pdb{pdb_id.lower()}.ent")
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, pdb_path)

        for model in structure:
            for chain in model:
                if chain.id == chain_id:
                    residue_numbers = [res.id[1] for res in chain.get_residues() if res.id[0] == ' ']
                    return residue_numbers
    except Exception as e:
        print(f"⚠️ Error processing {pdb_id_chain}: {e}")
    return []

# Step 1: Build a lookup for real residue numbers per PDB ID
pdb_residue_number_lookup = {}
for pdb_id_chain in df["PDB ID"].unique():
    pdb_residue_number_lookup[pdb_id_chain] = get_real_residue_numbers(pdb_id_chain, pdb_folder)

# Step 2: Map alignment-based PDB positions to real residue numbers
def map_to_real_numbers(pdb_id_chain, pdb_alignment_pos):
    try:
        pdb_alignment_pos = int(pdb_alignment_pos) - 1  # Alignment is 1-based, Python is 0-based
        real_residues = pdb_residue_number_lookup.get(pdb_id_chain, [])
        if 0 <= pdb_alignment_pos < len(real_residues):
            return real_residues[pdb_alignment_pos]
    except:
        pass
    return ""

# Step 3: For every position column, map to real residue number
position_columns = df.columns[2:]  # All columns after UniProt ID, PDB ID

for col in position_columns:
    df[f"Real_{col}"] = df.apply(lambda row: map_to_real_numbers(row["PDB ID"], row[col]), axis=1)

# Step 4: Save the output
df.to_csv(output_file_with_real_numbers, index=False)
print(f"✅ Done! Real PDB residue numbers saved to {output_file_with_real_numbers}")

