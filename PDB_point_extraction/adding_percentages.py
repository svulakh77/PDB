import os
import xml.etree.ElementTree as ET
import pandas as pd

# Paths (update if needed)
blast_xml_folder = '/Users/Sheva/PDB/blast_db/'
input_csv_path = '/Users/Sheva/PDB/PDB_point_extraction/final_mapped_pdb_residues_ADAPTIVE_with_identity.csv'
output_csv_path = '/Users/Sheva/PDB/PDB_point_extraction/final_mapped_pdb_residues_ADAPTIVE_with_identity_updated.csv'

pdb_to_best_identity = {}

print("Parsing BLAST XML files...")

for xml_file in os.listdir(blast_xml_folder):
    if not xml_file.endswith('.xml'):
        continue
    full_path = os.path.join(blast_xml_folder, xml_file)
    try:
        tree = ET.parse(full_path)
        root = tree.getroot()

        for iteration in root.findall('.//Iteration'):
            for hit in iteration.findall('.//Hit'):
                hit_id_full = hit.find('Hit_accession').text  # e.g., '1FUJ_A'
                pdb_id = hit_id_full[:4].upper()  # Just PDB id, e.g. '1FUJ'

                for hsp in hit.findall('.//Hsp'):
                    identity = int(hsp.find('Hsp_identity').text)
                    align_len = int(hsp.find('Hsp_align-len').text)
                    percent_identity = (identity / align_len) * 100

                    if pdb_id not in pdb_to_best_identity or pdb_to_best_identity[pdb_id] < percent_identity:
                        pdb_to_best_identity[pdb_id] = percent_identity

    except ET.ParseError:
        print(f"Error parsing {xml_file}: file may be empty or corrupted, skipping.")
    except Exception as e:
        print(f"Unexpected error parsing {xml_file}: {e}")

print(f"Parsed {len(pdb_to_best_identity)} unique PDB IDs.")

# Load your CSV
df = pd.read_csv(input_csv_path)

# Extract PDB ID base (first 4 letters before underscore)
df['pdb_id_base'] = df['pdb_id'].apply(lambda x: x.split('_')[0].upper())

# Map percent identity from BLAST XMLs
df['blast_percent_identity'] = df['pdb_id_base'].map(pdb_to_best_identity)

print(f"Matched {df['blast_percent_identity'].notnull().sum()} entries with BLAST percent identity.")

# Save updated CSV
df.to_csv(output_csv_path, index=False)
print(f"Updated CSV saved to: {output_csv_path}")
