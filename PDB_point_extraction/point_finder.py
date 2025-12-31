import pandas as pd
import os
from Bio import AlignIO

# === FILE PATHS ===
hsm_file = "/Users/Sheva/PDB/HSM_fixed_2.csv"
clustal_dir = "/Users/Sheva/PDB/clustal_omega_unzipped/clustal_omega_files_short/"
residue_table_dir = "/Users/Sheva/PDB/PDB_point_extraction/pdb_residue_tables/"
output_file = "/Users/Sheva/PDB/PDB_point_extraction/final_mapped_pdb_residues_ADAPTIVE.csv"

# === LOAD HSM ===
hsm_df = pd.read_csv(hsm_file)
if hsm_df.columns[0] != "uniprot id":
    hsm_df = hsm_df.rename(columns={hsm_df.columns[0]: "uniprot id"})
hsm_df["uniprot id"] = hsm_df["uniprot id"].astype(str).str.strip().str.upper()

# === FLATTEN INTO (uniprot id, position) PAIRS SAFELY ===
position_cols = [col for col in hsm_df.columns if col != "uniprot id" and str(col).isdigit()]
records = []
for _, row in hsm_df.iterrows():
    uid = row["uniprot id"]
    for col in position_cols:
        val = row[col]
        if pd.notna(val):
            try:
                records.append({"uniprot id": uid, "uniprot position": int(val)})
            except:
                pass
hsm_long_df = pd.DataFrame(records).drop_duplicates()

# === CLUSTAL FILES ===
clustal_files = [f for f in os.listdir(clustal_dir) if f.endswith(".clustal_aln")]
print(f"📂 Found {len(clustal_files)} Clustal alignment files.")

# === MAIN LOOP ===
final_results = []

for clustal_file in clustal_files:
    clustal_path = os.path.join(clustal_dir, clustal_file)
    uniprot_id = clustal_file.replace(".fasta_aligned.clustal_aln", "").split("_")[-1]
    positions = hsm_long_df[hsm_long_df["uniprot id"] == uniprot_id]["uniprot position"].tolist()

    if not positions:
        print(f"⚠️ No positions found for UniProt ID {uniprot_id} in {clustal_file}")
        continue

    try:
        alignment = AlignIO.read(clustal_path, "clustal")
        uni_record = alignment[0]
        pdb_record = alignment[1]
    except Exception as e:
        print(f"❌ Skipping {clustal_file} due to alignment error: {e}")
        continue

    uni_counter = -1
    seen = set()

    for i in range(len(uni_record.seq)):
        if uni_record.seq[i] != "-":
            uni_counter += 1
        if uni_counter in positions and uni_counter not in seen:
            seen.add(uni_counter)

            # Skip if near boundaries
            if i < 1 or i > len(uni_record.seq) - 2:
                print(f"⏭ Skipping {uniprot_id} pos {uni_counter} — too close to edge for 3-mer")
                continue

            uni_3mer = str(uni_record.seq[i-1:i+2])
            pdb_3mer = str(pdb_record.seq[i-1:i+2])
            pdb_id = "_".join(clustal_file.split("_")[:2])
            residue_path = os.path.join(residue_table_dir, f"{pdb_id}.csv")
            uniprot_pos = uni_counter

            if not os.path.exists(residue_path):
                print(f"⚠️ Missing residue table: {residue_path}")
                continue

            try:
                pdb_df = pd.read_csv(residue_path)
                pdb_df.columns = [c.lower().strip().replace(" ", "_") for c in pdb_df.columns]
                seq = pdb_df["1-letter"].astype(str).tolist()

                matches = [j+1 for j in range(len(seq)-2) if "".join(seq[j:j+3]) == pdb_3mer]
                if len(matches) == 1:
                    center_res_num = pdb_df.iloc[matches[0]]["residue_number"]
                    final_results.append({
                        "clustal_file": clustal_file,
                        "uniprot_position": uniprot_pos,
                        "used_window": "3-mer",
                        "uniprot_window": uni_3mer,
                        "pdb_window": pdb_3mer,
                        "pdb_id": pdb_id,
                        "pdb_center_residue_number": center_res_num
                    })
                    continue
                else:
                    if i < 2 or i > len(uni_record.seq) - 3:
                        print(f"⏭ Skipping {uniprot_id} pos {uni_counter} — too close to edge for 5-mer")
                        continue
                    uni_5mer = str(uni_record.seq[i-2:i+3])
                    pdb_5mer = str(pdb_record.seq[i-2:i+3])
                    matches_5 = [j+2 for j in range(len(seq)-4) if "".join(seq[j:j+5]) == pdb_5mer]
                    if len(matches_5) == 1:
                        center_res_num = pdb_df.iloc[matches_5[0]]["residue_number"]
                        final_results.append({
                            "clustal_file": clustal_file,
                            "uniprot_position": uniprot_pos,
                            "used_window": "5-mer",
                            "uniprot_window": uni_5mer,
                            "pdb_window": pdb_5mer,
                            "pdb_id": pdb_id,
                            "pdb_center_residue_number": center_res_num
                        })
                    else:
                        print(f"❌ No unique match for UniProt pos {uniprot_pos} in {pdb_id} — "
                              f"3-mer: {pdb_3mer}, 5-mer: {pdb_5mer}")
            except Exception as e:
                print(f"❌ Error with {pdb_id}: {e}")
                continue

# === SAVE RESULTS ===
pd.DataFrame(final_results).to_csv(output_file, index=False)
print(f"✅ Done. {len(final_results)} mappings written to: {output_file}")
