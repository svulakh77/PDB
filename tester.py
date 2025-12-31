import os
import gzip
import json
import requests
from Bio import PDB, Align, SeqIO
from Bio.PDB import PDBParser, is_aa, Polypeptide

# Input Files & Directories
uniprot_csv = "matching_pdbs_with_uniprot.csv"  # Input CSV with UniProt-PDB mapping
pdb_dir = "pdb_files"  # Directory containing .pdb1.gz files
output_dir = "output"  # Directory to save results

# Ensure output directory exists
os.makedirs(output_dir, exist_ok=True)

# -------------------- Step 1: Download UniProt Sequences -------------------- #
def fetch_uniprot_sequence(uniprot_id):
    """Fetches the full sequence of a UniProt ID."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    response = requests.get(url)
    
    if response.status_code == 200:
        return response.text.strip()
    else:
        print(f"❌ ERROR: Unable to fetch {uniprot_id}")
        return None

# Read UniProt IDs from CSV
uniprot_ids = set()
with open(uniprot_csv, "r") as file:
    next(file)  # Skip header
    for line in file:
        uniprot_id = line.split(",")[0].split("|")[1]  # Extract UniProt ID
        uniprot_ids.add(uniprot_id)

# Fetch sequences and save to FASTA
with open(f"{output_dir}/uniprot_sequences.fasta", "w") as f:
    for uniprot_id in uniprot_ids:
        seq = fetch_uniprot_sequence(uniprot_id)
        if seq:
            f.write(seq + "\n")

print("✅ UniProt sequences saved!")

# -------------------- Step 2: Extract PDB Sequences -------------------- #
pdb_parser = PDBParser(QUIET=True)
pdb_sequences = {}

for pdb_file in os.listdir(pdb_dir):
    if not pdb_file.endswith(".pdb1.gz"):
        continue  # Skip non-PDB files
    
    pdb_id = pdb_file.split(".")[0]
    pdb_path = os.path.join(pdb_dir, pdb_file)

    with gzip.open(pdb_path, "rt") as f:
        try:
            structure = pdb_parser.get_structure(pdb_id, f)

            for model in structure:
                for chain in model:
                    seq = "".join([Polypeptide.three_to_one(res.resname) 
                                   for res in chain.get_residues() if is_aa(res, standard=True)])
                    
                    chain_id = chain.get_id()
                    pdb_sequences[f"{pdb_id}_{chain_id}"] = seq
        except Exception as e:
            print(f"⚠️ Skipping {pdb_file}: {e}")

# Save PDB sequences
with open(f"{output_dir}/pdb_sequences.fasta", "w") as f:
    for key, seq in pdb_sequences.items():
        f.write(f">{key}\n{seq}\n")

print("✅ PDB sequences extracted!")

# -------------------- Step 3: Fetch & Align SIFTS Mappings -------------------- #
sifts_mappings = {}

for pdb_id in pdb_sequences.keys():
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id}"
    response = requests.get(url)

    if response.status_code == 200:
        sifts_mappings[pdb_id] = response.json()
    else:
        print(f"❌ ERROR: SIFTS mapping failed for {pdb_id}")

# Save SIFTS mappings
with open(f"{output_dir}/sifts_mappings.json", "w") as f:
    json.dump(sifts_mappings, f, indent=4)

print("✅ SIFTS mappings saved!")

# -------------------- Step 4: Align UniProt & PDB Sequences -------------------- #
uniprot_seqs = SeqIO.to_dict(SeqIO.parse(f"{output_dir}/uniprot_sequences.fasta", "fasta"))
pdb_seqs = SeqIO.to_dict(SeqIO.parse(f"{output_dir}/pdb_sequences.fasta", "fasta"))

aligner = Align.PairwiseAligner()
aligner.mode = "global"

aligned_results = {}

for pdb_id, mapping in sifts_mappings.items():
    if pdb_id not in pdb_seqs:
        continue  # Skip if no PDB sequence found
    
    for uniprot_id, details in mapping[pdb_id]["UniProt"].items():
        if uniprot_id not in uniprot_seqs:
            continue  # Skip if no UniProt sequence found
        
        for entry in details["mappings"]:
            chain_id = entry["chain_id"]
            if f"{pdb_id}_{chain_id}" not in pdb_seqs:
                continue  # Skip if PDB chain is missing
            
            uniprot_seq = uniprot_seqs[uniprot_id].seq
            pdb_seq = pdb_seqs[f"{pdb_id}_{chain_id}"].seq

            alignment = aligner.align(uniprot_seq, pdb_seq)[0]
            aligned_results[f"{uniprot_id}_{pdb_id}_{chain_id}"] = alignment

            print(f"🔹 Alignment for {uniprot_id} ({pdb_id} Chain {chain_id})")
            print(alignment)

# Save alignments
with open(f"{output_dir}/aligned_results.txt", "w") as f:
    for key, align in aligned_results.items():
        f.write(f"{key}\n{align}\n\n")

print("✅ Sequence alignments complete!")
