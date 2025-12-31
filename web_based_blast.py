import pandas as pd
import os
import time
import requests
from Bio.Blast import NCBIWWW
import ssl

ssl._create_default_https_context = ssl._create_unverified_context

# Load CSV file
csv_file = "/Users/Sheva/PDB/HSM_fixed_2_cleaned.csv"  # Update if needed
df = pd.read_csv(csv_file)

# Ensure the blast results folder exists
blast_results_folder = "/Users/Sheva/PDB/blast_results"
os.makedirs(blast_results_folder, exist_ok=True)

# Get a list of all filenames in the results folder
existing_files = os.listdir(blast_results_folder)

# Define UniProt API URL
uniprot_api = "https://rest.uniprot.org/uniprotkb/{}.fasta"

# Function to fetch UniProt sequence
def fetch_uniprot_sequence(uniprot_id):
    url = uniprot_api.format(uniprot_id)
    response = requests.get(url)
    
    if response.status_code == 200:
        fasta_data = response.text.split("\n")
        sequence = "".join(fasta_data[1:])  # Extract sequence (excluding FASTA header)
        return sequence
    else:
        print(f"❌ Failed to fetch UniProt sequence for {uniprot_id}")
        return None

# Run BLASTp for each sequence
for index, row in df.iterrows():
    uniprot_id = row["UniProt_ID"].split("|")[-1]  # Extract core UniProt ID

    # **Skip if UniProt ID is present in ANY filename**
    if any(uniprot_id in filename for filename in existing_files):
        print(f"⏩ Skipping {uniprot_id} (already processed)")
        continue

    # Fetch full sequence from UniProt
    sequence = fetch_uniprot_sequence(uniprot_id)
    
    if not sequence:
        print(f"⚠️ Skipping {uniprot_id} due to missing sequence")
        continue

    print(f"🔹 Running BLAST for: {uniprot_id}")

    try:
        # Run BLASTp against the PDB database
        result_handle = NCBIWWW.qblast("blastp", "pdb", sequence)

        # Save BLAST results
        output_file = os.path.join(blast_results_folder, f"{uniprot_id}_blast.xml")
        with open(output_file, "w") as save_file:
            save_file.write(result_handle.read())

        print(f"✅ BLAST complete for {uniprot_id}. Saved to {output_file}")

        # Avoid NCBI rate-limiting
        time.sleep(3)

    except Exception as e:
        print(f"❌ Error with {uniprot_id}: {e}")

print("\n✅ All sequences processed!")
