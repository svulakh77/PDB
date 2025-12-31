import subprocess
import os

input_dir = "/Users/Sheva/PDB/cleaned_fastas"
output_dir = "/Users/Sheva/PDB/aligned_fastas_pilot2"
os.makedirs(output_dir, exist_ok=True)

for file in os.listdir(input_dir):
    if file.endswith(".fasta"):
        input_path = os.path.join(input_dir, file)
        base = os.path.splitext(file)[0]
        output_path = os.path.join(output_dir, f"{base}_aligned.aln")

        subprocess.run([
            "clustalo",
            "-i", input_path,
            "-o", output_path,
            "--outfmt=clu",
            "--force"
        ])

        print(f"✅ Aligned: {file} → {output_path}")
