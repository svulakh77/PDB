import pandas as pd
import requests
import os
import time

# Load the CSV and extract UniProt IDs
df_read = pd.read_csv('/Users/Sheva/PDB/HSM_fixed_2_cleaned.csv', index_col=0)
df_id = df_read.index

# Ensure output directory exists
n = 0
count = []
output_dir = "/Users/Sheva/PDB/AlphaFoldDatabase"
os.makedirs(output_dir, exist_ok=True)

# Start downloading
while n < len(df_id):
    id = df_id[n]
    url = f"https://alphafold.ebi.ac.uk/files/AF-{id}-F1-model_v4.pdb"

    try:
        response = requests.get(url, timeout=10)

        if response.status_code == 200:
            with open(os.path.join(output_dir, f"{id}.pdb"), "wb") as f:
                f.write(response.content)
            print(f"✅ Downloaded: {id}")
        else:
            print(f"❌ Error in {id} (HTTP {response.status_code})")
            count.append(id)  # Keep track of failed downloads

    except Exception as e:
        print(f"⚠️ Error in {id}: {e}")
        count.append(id)  # Track failed downloads in case of exceptions

    n += 1  # Move to the next ID
    time.sleep(0.5)  # (Optional) Prevent API rate-limiting
