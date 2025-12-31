import requests
import os
import time

# Load failed IDs
with open("failed_ids.txt", "r") as f:
    failed_ids = f.read().split()

# Set output directory
output_dir = "/Users/Sheva/PDB/AlphaFoldDatabase"
os.makedirs(output_dir, exist_ok=True)

# Retry downloads
for uniprot_id in failed_ids:
    url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
    
    try:
        response = requests.get(url, timeout=10)
        
        if response.status_code == 200:
            with open(os.path.join(output_dir, f"{uniprot_id}.pdb"), "wb") as f:
                f.write(response.content)
            print(f"✅ Downloaded: {uniprot_id}")
        else:
            print(f"❌ Still Failed: {uniprot_id} (HTTP {response.status_code})")
    
    except requests.exceptions.RequestException as e:
        print(f"⚠️ Error in {uniprot_id}: {e}")
    
    time.sleep(1)  # Small delay to avoid overwhelming the server

print("🔁 Retry process complete!")
