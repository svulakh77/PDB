import pandas as pd
import os
import requests
import subprocess
import time

# Load CSV file
file_path = "/Users/Sheva/PDB/Final_Combined_with_Shortlist_Positions__1_.csv"
df = pd.read_csv(file_path, sep="\t", header=None, names=["Uniprot_ID"])

# Extract only the UniProt ID (without residue numbers)
df["Uniprot_ID"] = df["Uniprot_ID"].apply(lambda x: x.split(",")[0])  # Removes extra residue numbers

# Generate list of UniProt IDs
ID_list = df["Uniprot_ID"].tolist()

# Function to construct UniProt FASTA URL
def get_ID_url(uniprot_id):
    baseUrl = "https://rest.uniprot.org/uniprotkb/"
    return baseUrl + uniprot_id + ".fasta"

# Generate UniProt URLs
ID_url_list = [get_ID_url(id) for id in ID_list]

# Local BLAST database path
blast_db = "/Users/Sheva/PDB/blast_db/pdbaa"
blast_results_folder = "/Users/Sheva/PDB/blast_db_pilot2"
os.makedirs(blast_results_folder, exist_ok=True)

# Store fetched FASTA sequences
fasta_sequences = {}

# 🔹 First Loop: Fetch FASTA sequences with retries
for uniprot_id, url in zip(ID_list, ID_url_list):
    fasta_file = os.path.join(blast_results_folder, f"{uniprot_id}.fasta")

    # Skip if FASTA file already exists and is non-empty
    if os.path.exists(fasta_file) and os.path.getsize(fasta_file) > 0:
        print(f"⏩ Skipping {uniprot_id} (FASTA already downloaded)")
        continue

    retries = 3
    for attempt in range(retries):
        try:
            response = requests.get(url, timeout=10)
            response.raise_for_status()  # Raise an error for failed requests
            fasta_data = response.text

            # Validate the downloaded FASTA format
            if not fasta_data.startswith(">"):
                raise ValueError("Invalid FASTA format received.")

            # Save FASTA file
            with open(fasta_file, "w") as f:
                f.write(fasta_data)

            fasta_sequences[uniprot_id] = fasta_data
            print(f"✅ Downloaded FASTA for {uniprot_id}")
            break  # Success, exit retry loop

        except (requests.RequestException, ValueError) as e:
            print(f"❌ Error fetching {uniprot_id} (Attempt {attempt+1}/{retries}): {e}")
            time.sleep(2)  # Small delay before retrying

# 🔹 Second Loop: Run Local BLAST on each sequence
for uniprot_id in ID_list:
    fasta_file = os.path.join(blast_results_folder, f"{uniprot_id}.fasta")
    output_file = os.path.join(blast_results_folder, f"{uniprot_id}_blast.xml")
    log_file = output_file + ".log"

    # Skip if BLAST results already exist
    if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
        print(f"⏩ Skipping {uniprot_id} (BLAST already processed)")
        continue

    # Skip empty or non-existent FASTA files
    if not os.path.exists(fasta_file) or os.path.getsize(fasta_file) == 0:
        print(f"⚠️ Skipping {uniprot_id} (FASTA file missing or empty)")
        continue

    try:
        # Construct BLAST command
        cmd = f"blastp -query {fasta_file} -db {blast_db} -out {output_file} -evalue 0.001 -outfmt 5 -num_threads 4 2>&1 | tee {log_file}"
        subprocess.run(cmd, shell=True, check=True)
        print(f"✅ BLAST complete for {uniprot_id}. Saved to {output_file}")

    except subprocess.CalledProcessError as e:
        print(f"❌ Error running BLAST for {uniprot_id}: {e}")

print("\n✅ All sequences processed!")
