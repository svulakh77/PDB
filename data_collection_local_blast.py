import os
import re
import time
import requests
import subprocess
import pandas as pd
from Bio.Blast import NCBIXML

# 🔹 File paths
file_path = "/Users/Sheva/PDB/Shortlist.csv"
blast_db = "/Users/Sheva/PDB/blast_db/pdbaa"
blast_results_folder = "/Users/Sheva/PDB/short_blast_list"
output_csv = "/Users/Sheva/PDB/final_blast_results_fixed_short.csv"

# 🔹 Load UniProt IDs
df = pd.read_csv(file_path, header=None, names=["Uniprot_ID"])
df["Uniprot_ID"] = df["Uniprot_ID"].apply(lambda x: x.split(",")[0])  # Remove extra residue numbers
ID_list = df["Uniprot_ID"].tolist()

# 🔹 Function to get UniProt FASTA URL
def get_ID_url(uniprot_id):
    return f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"

# 🔹 Download FASTA sequences
os.makedirs(blast_results_folder, exist_ok=True)
for uniprot_id in ID_list:
    fasta_file = os.path.join(blast_results_folder, f"{uniprot_id}.fasta")
    if os.path.exists(fasta_file):
        print(f"⏩ Skipping {uniprot_id} (FASTA already exists)")
        continue
    try:
        response = requests.get(get_ID_url(uniprot_id))
        response.raise_for_status()
        with open(fasta_file, "w") as f:
            f.write(response.text)
        print(f"✅ Downloaded {uniprot_id}")
        time.sleep(1)  # Avoid UniProt rate-limiting
    except requests.RequestException as e:
        print(f"❌ Error fetching {uniprot_id}: {e}")

# 🔹 Run BLAST locally
for uniprot_id in ID_list:
    fasta_file = os.path.join(blast_results_folder, f"{uniprot_id}.fasta")
    output_file = os.path.join(blast_results_folder, f"{uniprot_id}_blast.xml")
    if os.path.exists(output_file):
        print(f"⏩ Skipping {uniprot_id} (BLAST already done)")
        continue
    try:
        cmd = f"blastp -query {fasta_file} -db {blast_db} -out {output_file} -evalue 0.001 -outfmt 5 -num_threads 4"
        subprocess.run(cmd, shell=True, check=True)
        print(f"✅ BLAST complete for {uniprot_id}")
    except subprocess.CalledProcessError as e:
        print(f"❌ BLAST failed for {uniprot_id}: {e}")

# 🔹 Function to extract clean PDB_ID_Chain
def extract_pdb_id(hit_def):
    """
    Extracts PDB_ID and Chain from BLAST hit_def.
    """
    match = re.search(r"pdb\|(\w{4})\|([A-Za-z0-9]+)", hit_def)  # Fix: Extract only valid PDB_ID_Chain
    if match:
        pdb_id = match.group(1)
        chain_id = match.group(2)
        return f"{pdb_id}_{chain_id}"
    return "Unknown"  # Fallback if no valid PDB ID found

# 🔹 Extract PDB matches from BLAST results
blast_results = []
for file in os.listdir(blast_results_folder):
    if file.endswith("_blast.xml"):
        uniprot_id = file.replace("_blast.xml", "")
        xml_path = os.path.join(blast_results_folder, file)
        with open(xml_path, "r") as f:
            try:
                blast_record = NCBIXML.read(f)
                for alignment in blast_record.alignments:
                    pdb_id = extract_pdb_id(alignment.hit_def)
                    if pdb_id == "Unknown":
                        continue  # Skip invalid PDB matches
                    for hsp in alignment.hsps:
                        blast_results.append({
                            "Uniprot_ID": uniprot_id,
                            "PDB_ID": pdb_id,
                            "PDB_Sequence": hsp.sbjct
                        })
            except Exception as e:
                print(f"❌ Error parsing BLAST XML for {uniprot_id}: {e}")

# 🔹 Merge with full UniProt sequences
fasta_sequences = {}
for uniprot_id in ID_list:
    fasta_file = os.path.join(blast_results_folder, f"{uniprot_id}.fasta")
    if os.path.exists(fasta_file):
        with open(fasta_file, "r") as f:
            lines = f.readlines()
            full_sequence = "".join(line.strip() for line in lines[1:])  # Skip header line
            fasta_sequences[uniprot_id] = full_sequence

# 🔹 Convert to DataFrame
df_blast = pd.DataFrame(blast_results)
df_blast["Full_UniProt_Sequence"] = df_blast["Uniprot_ID"].map(fasta_sequences)

# 🔹 Rearrange Columns
df_blast = df_blast[["Uniprot_ID", "Full_UniProt_Sequence", "PDB_ID", "PDB_Sequence"]]

# 🔹 Save to CSV
df_blast.to_csv(output_csv, index=False)
print(f"\n✅ Results saved to {output_csv}")
