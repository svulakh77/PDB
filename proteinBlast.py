import requests
import time
import pandas as pd

# Load the file containing protein sequences or IDs
file_path = "/Users/Sheva/PDB/HSM_fixed_2.csv"
data = pd.read_csv(file_path)

# Assuming column '0' contains protein IDs or sequences
protein_list = data['0'].dropna().tolist()

# Base URL for NCBI BLAST API
BASE_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

# Function to submit BLAST query
def submit_blast(sequence, database="pdb", program="blastp"):
    params = {
        "CMD": "Put",
        "PROGRAM": program,
        "DATABASE": database,
        "QUERY": sequence,
    }
    response = requests.post(BASE_URL, data=params)
    if response.status_code == 200:
        # Extract RID (Request ID)
        rid = response.text.split("RID = ")[1].split("\n")[0]
        return rid
    else:
        print(f"Error submitting BLAST for sequence: {sequence}")
        return None

# Function to check BLAST results
def check_results(rid):
    params = {"CMD": "Get", "RID": rid, "FORMAT_TYPE": "XML"}
    response = requests.get(BASE_URL, params=params)
    if "Status=WAITING" in response.text:
        return None  # Results not ready yet
    elif "Status=FAILED" in response.text:
        print(f"BLAST failed for RID: {rid}")
        return None
    elif "Status=READY" in response.text:
        return response.text  # BLAST results ready
    else:
        print(f"Unexpected response for RID: {rid}")
        return None

# Loop through proteins, run BLAST, and save results
results = []
for protein in protein_list:
    print(f"Submitting BLAST for: {protein}")
    rid = submit_blast(protein)
    if not rid:
        continue

    # Wait for results
    print(f"Waiting for results for RID: {rid}")
    while True:
        time.sleep(10)  # Check every 10 seconds
        result = check_results(rid)
        if result:
            results.append((protein, result))
            break

# Save results to a file
output_file = "/mnt/data/blast_results.txt"
with open(output_file, "w") as f:
    for protein, result in results:
        f.write(f">Protein: {protein}\n")
        f.write(result + "\n")
    print(f"Results saved to {output_file}")
