import pandas as pd
import os
import requests
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor
import re

# === CONFIG ===
input_file = "pdb_uniprot_alignment_2.tsv"
output_dir = "fasta_matches"
os.makedirs(output_dir, exist_ok=True)

# === FUNCTIONS ===

def extract_chain_from_header(header_line):
    # Look for common chain patterns in the header
    chains = set()

    # Match formats like "Chains A, B[auth C]"
    chains.update(re.findall(r"Chains?\s+([A-Za-z0-9 ,]+)", header_line))

    # Match [auth X] or Chain X[auth Y]
    auth_matches = re.findall(r"\[auth\s+([A-Za-z0-9]+)\]", header_line)
    chains.update(auth_matches)

    # Match any remaining "|X|" structure
    pipe_match = re.findall(r"\|([A-Za-z0-9]{1,3})\|", header_line)
    chains.update(pipe_match)

    # Flatten comma-separated chains if needed
    final_chains = set()
    for c in chains:
        if isinstance(c, str) and "," in c:
            final_chains.update(x.strip() for x in c.split(","))
        else:
            final_chains.add(c.strip())

    return list(filter(None, final_chains))  # Remove empty strings

def fetch_pdb_fasta(pdb_id):
    url = f"https://www.rcsb.org/fasta/entry/{pdb_id}/display"
    try:
        r = requests.get(url, timeout=10)
        if r.status_code != 200:
            print(f"❌ Failed to fetch PDB {pdb_id} (status {r.status_code})")
            return None

        lines = r.text.strip().splitlines()
        chain_fasta = {}
        current_header = None
        current_seq = []

        for line in lines:
            if line.startswith(">"):
                if current_header and current_seq:
                    chains = extract_chain_from_header(current_header)
                    for c in chains:
                        chain_fasta[c.upper()] = [current_header] + current_seq
                current_header = line
                current_seq = []
            else:
                current_seq.append(line)

        # Final header
        if current_header and current_seq:
            chains = extract_chain_from_header(current_header)
            for c in chains:
                chain_fasta[c.upper()] = [current_header] + current_seq

        return chain_fasta

    except requests.RequestException as e:
        print(f"❌ PDB fetch error for {pdb_id}: {e}")
        return None

def process_row(row):
    pdb_id = str(row["PDB"]).strip().upper()
    chain = str(row["CHAIN"]).strip().upper()
    uniprot_id = str(row["UniProt_ID"]).strip()

    fasta_data = fetch_pdb_fasta(pdb_id)
    if not fasta_data:
        return

    if chain not in fasta_data:
        print(f"❌ Chain {chain} not found in PDB {pdb_id} FASTA headers")
        print(f"   ➜ Available chains: {list(fasta_data.keys())}")
        return

    out_filename = f"{pdb_id}_{chain}_{uniprot_id}.fasta"
    with open(os.path.join(output_dir, out_filename), "w") as f:
        f.write("\n".join(fasta_data[chain]) + "\n")

# === MAIN SCRIPT ===

df = pd.read_csv(input_file, sep="\t", dtype=str)
df[["PDB", "CHAIN"]] = df["PDB_ID_Chain"].str.extract(r"pdb\|([0-9A-Z]{4})\|([A-Za-z0-9]+)")
df = df.dropna(subset=["PDB", "CHAIN"])

print(f"🔁 Processing {len(df)} pairs...\n")
with ThreadPoolExecutor(max_workers=10) as executor:
    list(tqdm(executor.map(process_row, df.to_dict(orient="records")), total=len(df)))
