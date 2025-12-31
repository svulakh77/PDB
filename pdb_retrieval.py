from Bio.PDB import PDBList, PDBParser, PPBuilder
import pandas as pd
import os

# Load your CSV
df = pd.read_csv("/Users/Sheva/PDB/final_blast_results_fixed_short.csv")

def fetch_pdb_sequence(pdb_chain_id):
    pdb_id, chain_id = pdb_chain_id.split("_")
    pdb_id = pdb_id.lower()

    pdbl = PDBList()
    try:
        pdb_file = pdbl.retrieve_pdb_file(pdb_id, pdir="./pdb_files", file_format="pdb")

        # Check if the file exists
        if not os.path.isfile(pdb_file):
            print(f"❌ File not found for PDB ID: {pdb_id}")
            return ""

        # Parse the structure
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, pdb_file)

        for model in structure:
            for chain in model:
                if chain.id == chain_id:
                    ppb = PPBuilder()
                    sequence = ''.join(str(pp.get_sequence()) for pp in ppb.build_peptides(chain))
                    return sequence

        print(f"⚠️ Chain {chain_id} not found in PDB ID {pdb_id}")
        return ""

    except Exception as e:
        print(f"⚠️ Error with {pdb_id}_{chain_id}: {e}")
        return ""

# Apply the function
df["Full_PDB_Sequence"] = df["PDB_ID"].apply(fetch_pdb_sequence)

# Save result
df.to_csv("/Users/Sheva/PDB/blast_with_pdb_sequences.csv", index=False)
print("✅ Done! Saved as 'blast_with_pdb_sequences.csv'")

