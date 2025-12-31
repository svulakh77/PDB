# import os
# from Bio import SeqIO
# from joblib import Parallel, delayed

# # Input/output folders
# input_dir = "/Users/Sheva/PDB/clustal_omega_unzipped/clustal_omega_files_short"
# output_dir = "/Users/Sheva/PDB/clustal_omega_unzipped/clustal_to_text"
# os.makedirs(output_dir, exist_ok=True)

# # Get all .clustal_aln files in input_dir
# clustal_files = [f for f in os.listdir(input_dir) if f.endswith(".clustal_aln")]

# # Function to convert each file to txt
# def convert_to_txt(filename):
#     input_path = os.path.join(input_dir, filename)
#     base_name = os.path.splitext(filename)[0]
#     output_path = os.path.join(output_dir, f"{base_name}_converted.txt")

#     try:
#         with open(input_path, "r") as input_file:
#             records = list(SeqIO.parse(input_file, "clustal"))
#             if len(records) == 0:
#                 print(f"⚠️ Skipped empty file: {filename}")
#                 return

#         with open(output_path, "w") as out_file:
#             for record in records:
#                 out_file.write(f">{record.id}\n{str(record.seq)}\n")

#         print(f"✅ Converted: {filename}")

#     except Exception as e:
#         print(f"❌ Failed to convert {filename}: {e}")

# # Run in parallel
# Parallel(n_jobs=8)(delayed(convert_to_txt)(f) for f in clustal_files)

# print("🎉 All Clustal files converted to text format!")
import os
from Bio import AlignIO
import pandas as pd
from joblib import Parallel, delayed

# Input and output directories
input_dir = "/Users/Sheva/PDB/clustal_omega_unzipped/clustal_omega_files_short"
output_dir = "/Users/Sheva/PDB/clustal_matrices"
os.makedirs(output_dir, exist_ok=True)

# Get all alignment files
clustal_files = [f for f in os.listdir(input_dir) if f.endswith(".clustal_aln")]

def convert_to_matrix(filename):
    input_path = os.path.join(input_dir, filename)
    base_name = os.path.splitext(filename)[0]
    output_path = os.path.join(output_dir, f"{base_name}.csv")

    try:
        alignment = AlignIO.read(input_path, "clustal")
        if len(alignment) != 2:
            print(f"⚠️ Skipping {filename} — alignment does not have exactly 2 sequences.")
            return

        ids = [record.id for record in alignment]
        seqs = [str(record.seq) for record in alignment]

        # Create a DataFrame where each amino acid is in its own cell
        df = pd.DataFrame([list(seqs[0]), list(seqs[1])], index=ids)
        df.to_csv(output_path)
        print(f"✅ Matrix saved: {output_path}")
    except Exception as e:
        print(f"❌ Failed to convert {filename}: {e}")

# Run in parallel
Parallel(n_jobs=10)(delayed(convert_to_matrix)(f) for f in clustal_files)

print("🎉 All matrices generated!")
