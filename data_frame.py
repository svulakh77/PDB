from Bio import SeqIO
import pandas as pd

# Input FASTA file
fasta_file = "fetched_sequences.fasta"

# Read the sequences from the FASTA file and store them in a list
data = []
for record in SeqIO.parse(fasta_file, "fasta"):
    data.append([record.id, str(record.seq)])

# Convert the list into a DataFrame
df = pd.DataFrame(data, columns=["Sequence_ID", "Sequence"])

# Display first few rows
print(df.head())  # Print to console

# Optionally save to a CSV file
df.to_csv("sequences.csv", index=False)

