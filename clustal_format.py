from Bio import pairwise2
import pandas as pd

def clustal_format(pdb_chain, uniprot_id, pdb_seq, uni_seq, line_length=60):
    """Formats sequence alignment in Clustal-like format"""

    # Perform Needleman-Wunsch global alignment with gaps
    alignments = pairwise2.align.globalxx(pdb_seq, uni_seq, one_alignment_only=True)
    aligned_pdb, aligned_uniprot, _, _, _ = alignments[0]

    # Generate match line (`*`, `:`, `.`) based on sequence similarity
    match_line = []
    for a, b in zip(aligned_pdb, aligned_uniprot):
        if a == b:
            match_line.append("*")  # Perfect match
        elif a == "-" or b == "-":
            match_line.append(" ")  # Gap
        else:
            match_line.append(".")  # Mismatch
    match_line = "".join(match_line)

    # Store formatted output
    output = f"\n{pdb_chain}  {uniprot_id}\n"
    for i in range(0, len(aligned_pdb), line_length):
        chunk_pdb = aligned_pdb[i:i+line_length]
        chunk_uni = aligned_uniprot[i:i+line_length]
        chunk_match = match_line[i:i+line_length]

        output += f"{pdb_chain.ljust(10)} {chunk_pdb}\n"
        output += f"{uniprot_id.ljust(10)} {chunk_uni}\n"
        output += f"{' '*10} {chunk_match}\n\n"

    return output

# Load aligned sequences from your MMseqs output
aligned_df = pd.read_csv("aligned_pdb_uniprot_sequences.tsv", sep="\t")

# Generate and save formatted alignment
output_text = ""
for _, row in aligned_df.iterrows():
    pdb_chain = row["PDB_Chain"]
    uniprot_id = row["UniProt_ID"]
    pdb_seq = row["PDB_Aligned_Sequence"]
    uni_seq = row["UniProt_Aligned_Sequence"]

    output_text += clustal_format(pdb_chain, uniprot_id, pdb_seq, uni_seq)

# Save to a text file
with open("formatted_mmseqs_alignment.txt", "w") as f:
    f.write(output_text)

print("\n✅ Alignment saved as 'formatted_mmseqs_alignment.txt'")
