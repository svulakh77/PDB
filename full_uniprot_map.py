import os
import requests
import pandas as pd

# Load CSV
input_file = "/Users/Sheva/PDB/matching_pdbs_with_uniprot.csv"  # Update if needed
df = pd.read_csv(input_file)

# Show actual column names
print("Columns in CSV file:", df.columns)

# Ensure `Matching_PDBs` exists before processing
if "Matching_PDBs" not in df.columns:
    print("Error: Column 'Matching_PDBs' not found!")
    exit()

# Define API URLs
uniprot_api = "https://rest.uniprot.org/uniprotkb/{}.fasta"
pdb_api = "https://www.rcsb.org/fasta/entry/{}/display"

# Caching to avoid redundant API calls
uniprot_sequences = {}
pdb_sequences = {}

# Function to clean UniProt ID
def clean_uniprot_id(uniprot_id):
    return uniprot_id.split("|")[1] if "|" in uniprot_id else uniprot_id

# Function to fetch UniProt sequence
def fetch_uniprot_sequence(uniprot_id):
    uniprot_id = clean_uniprot_id(uniprot_id)
    if uniprot_id in uniprot_sequences:
        return uniprot_sequences[uniprot_id]
    
    url = uniprot_api.format(uniprot_id)
    response = requests.get(url)
    
    if response.status_code == 200:
        fasta_data = response.text.split("\n")
        sequence = "".join(fasta_data[1:])
        uniprot_sequences[uniprot_id] = sequence
        return sequence
    else:
        print(f"Failed to fetch UniProt sequence for {uniprot_id}")
        return None

# Function to fetch PDB sequence
def fetch_pdb_sequence(pdb_id, chain_id=None):
    if (pdb_id, chain_id) in pdb_sequences:
        return pdb_sequences[(pdb_id, chain_id)]
    
    url = pdb_api.format(pdb_id)
    response = requests.get(url)
    
    if response.status_code == 200:
        fasta_data = response.text.split("\n")
        sequence = []
        capture = False

        for line in fasta_data:
            if line.startswith(">"):
                if chain_id and f"Chain {chain_id}" in line:
                    capture = True
                    sequence = []
                elif not chain_id:  # If no chain is given, capture the full sequence
                    capture = True
                    sequence = []
                else:
                    capture = False
            elif capture:
                sequence.append(line)

        if sequence:
            full_sequence = "".join(sequence)
            pdb_sequences[(pdb_id, chain_id)] = full_sequence
            return full_sequence
    else:
        print(f"Failed to fetch PDB sequence for {pdb_id} Chain {chain_id if chain_id else 'FULL'}")
        return None

# Process UniProt sequences
df["Full_UniProt_Sequence"] = df["UniProt_ID"].apply(fetch_uniprot_sequence)

# Expand Matching PDBs
expanded_rows = []
for _, row in df.iterrows():
    uniprot_id = row["UniProt_ID"]
    full_uniprot_seq = row["Full_UniProt_Sequence"]
    
    if isinstance(row["Matching_PDBs"], str):
        for pdb_entry in row["Matching_PDBs"].split("; "):  # Split multiple PDBs
            pdb_parts = pdb_entry.split("_")
            pdb_id = pdb_parts[0]
            chain_id = pdb_parts[1] if len(pdb_parts) > 1 else None
            
            pdb_seq = fetch_pdb_sequence(pdb_id, chain_id)
            expanded_rows.append([uniprot_id, full_uniprot_seq, pdb_id, chain_id, pdb_seq])
    else:
        expanded_rows.append([uniprot_id, full_uniprot_seq, None, None, None])

# Create the new DataFrame
final_df = pd.DataFrame(expanded_rows, columns=["UniProt_ID", "Full_UniProt_Sequence", "PDB_ID", "Chain_ID", "PDB_Sequence"])

# Save the updated dataframe
output_file = "/Users/Sheva/PDB/matching_uniprot_pdb_full_sequences_fixed.csv"
final_df.to_csv(output_file, index=False)

# Show preview
print("Preview of updated data:")
print(final_df.head())

print(f"\nUpdated file saved: {output_file}")
