import os
import gzip
import json
import requests
from Bio import PDB, Align, SeqIO
from Bio.PDB import PDBParser, is_aa, Polypeptide
import pandas as pd

# 📁 Directories
uniprot_csv = "matching_pdbs_with_uniprot.csv"
pdb_dir = "pdb_files"  # Directory with .pdb1.gz files
output_dir = "output"
os.makedirs(output_dir, exist_ok=True)

# -------------------- STEP 1: Select One UniProt & PDB -------------------- #
df = pd.read_csv(uniprot_csv)

# Pick first UniProt ID with at least one PDB match
test_uniprot_row = df[df["Matching_PDBs"].notna()].iloc[0]  
test_uniprot_id = test_uniprot_row["UniProt_ID"].split("|")[1]
test_pdb_id = test_uniprot_row["Matching_PDBs"].split("; ")[0]  # First PDB match

print(f"🧪 Testing with UniProt: {test_uniprot_id}, PDB: {test_pdb_id}")

# -------------------- STEP 2: Fetch UniProt Sequence -------------------- #
def fetch_uniprot_sequence(uniprot_id):
    """Fetch the full sequence of a UniProt ID."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    response = requests.get(url)
    
    if response.status_code == 200:
        return response.text.strip()
    else:
        print(f"❌ ERROR: Unable to fetch {uniprot_id}")
        return None

uniprot_seq = fetch_uniprot_sequence(test_uniprot_id)

if uniprot_seq:
    with open(f"{output_dir}/test_uniprot.fasta", "w") as f:
        f.write(uniprot_seq + "\n")
    print("✅ UniProt sequence saved!")

# -------------------- STEP 3: Extract PDB Sequence -------------------- #
pdb_parser = PDBParser(QUIET=True)
pdb_sequences = {}

pdb_file_path = os.path.join(pdb_dir, f"{test_pdb_id}.pdb1.gz")

if os.path.exists(pdb_file_path):
    with gzip.open(pdb_file_path, "rt") as f:
        try:
            structure = pdb_parser.get_structure(test_pdb_id, f)
            for model in structure:
                for chain in model:
                    seq = "".join([Polypeptide.three_to_one(res.resname) 
                                   for res in chain.get_residues() if is_aa(res, standard=True)])
                    pdb_sequences[f"{test_pdb_id}_{chain.get_id()}"] = seq
        except Exception as e:
            print(f"⚠️ Skipping {test_pdb_id}: {e}")

# Save PDB sequence
if pdb_sequences:
    with open(f"{output_dir}/test_pdb.fasta", "w") as f:
        for key, seq in pdb_sequences.items():
            f.write(f">{key}\n{seq}\n")
    print("✅ PDB sequence extracted!")

# -------------------- STEP 4: Fetch & Align SIFTS Mappings -------------------- #
url = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{test_pdb_id}"
response = requests.get(url)

if response.status_code == 200:
    sifts_mapping = response.json()
    with open(f"{output_dir}/test_sifts.json", "w") as f:
        json.dump(sifts_mapping, f, indent=4)
    print("✅ SIFTS mapping saved!")
else:
    print(f"❌ ERROR: SIFTS mapping failed for {test_pdb_id}")

# -------------------- STEP 5: Align Sequences -------------------- #
uniprot_seqs = SeqIO.to_dict(SeqIO.parse(f"{output_dir}/test_uniprot.fasta", "fasta"))
pdb_seqs = SeqIO.to_dict(SeqIO.parse(f"{output_dir}/test_pdb.fasta", "fasta"))

aligner = Align.PairwiseAligner()
aligner.mode = "global"

for chain_id, pdb_seq in pdb_seqs.items():
    if test_uniprot_id in uniprot_seqs:
        alignment = aligner.align(uniprot_seqs[test_uniprot_id].seq, pdb_seq)[0]
        print(f"\n🔹 Alignment for {test_uniprot_id} (PDB: {test_pdb_id}, Chain: {chain_id})")
        print(alignment)

print("✅ Test Run Complete! Check 'output' directory.")
