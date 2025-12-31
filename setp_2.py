import requests
import json
import pandas as pd
import time

# Read the CSV file
df = pd.read_csv("matching_pdbs_with_uniprot.csv")

# Extract unique PDB IDs
pdb_ids = set()
for pdb_list in df["Matching_PDBs"].dropna():
    pdb_ids.update(pdb_list.split("; "))

# Fetch SIFTS mappings for each PDB
sifts_data = {}

for pdb_id in pdb_ids:
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id.lower()}"
    response = requests.get(url)
    
    if response.status_code == 200:
        sifts_data[pdb_id] = response.json()
    
    time.sleep(0.5)  # Prevent API overload

# Save mappings
with open("sifts_mappings.json", "w") as f:
    json.dump(sifts_data, f, indent=4)
