import os
import requests
from joblib import Parallel, delayed

# Global counters
valid_count = 0
skipped_count = 0
existing_count = 0

def fetch_pdb_ids():
    """Fetch all PDB IDs from the RCSB API."""
    print("Fetching all PDB IDs from RCSB API...")
    url = "https://search.rcsb.org/rcsbsearch/v2/query"
    query = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                "operator": "exact_match",
                "value": "Homo sapiens"
            }
        },
        "request_options": {"return_all_hits": True},
        "return_type": "entry"
    }

    try:
        response = requests.post(url, json=query)
        response.raise_for_status()
        results = response.json()
        pdb_ids = [entry["identifier"] for entry in results["result_set"]]
        print(f"Found {len(pdb_ids)} PDB IDs.")
        return pdb_ids
    except requests.RequestException as e:
        print(f"Error fetching PDB IDs: {e}")
        return []

def download_pdb(pdb_id, temp_dir):
    """Download a single PDB file."""
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb1"
    file_path = os.path.join(temp_dir, f"{pdb_id}.pdb1")

    try:
        response = requests.get(url, timeout=10)
        response.raise_for_status()
        with open(file_path, "wb") as f:
            f.write(response.content)
        return file_path
    except requests.RequestException as e:
        print(f"PDB ID {pdb_id} | Failed to download: {e}")
        return None

def is_valid_pdb(file_path):
    """Check if a PDB file contains 'human' and has multiple chains or a middle END."""
    try:
        with open(file_path, "r") as file:
            content = file.readlines()

        # Check if 'human' is in HEADER, TITLE, or KEYWDS
        contains_human = any(
            "human" in line.lower() and any(keyword in line.lower() for keyword in ["header", "title", "keywds"])
            for line in content
        )

        # Detect chains
        chains = {line[21] for line in content if line.startswith(("ATOM", "HETATM"))}
        multiple_chains = len(chains) > 1

        # Detect middle ENDMDL
        middle_end_detected = False
        for idx, line in enumerate(content):
            if line.strip() == "ENDMDL":
                # Check if there are ATOM/HETATM records after this ENDMDL
                if any(
                    content[j].startswith(("ATOM", "HETATM"))
                    for j in range(idx + 1, len(content))
                ):
                    middle_end_detected = True
                    break

        # A file is valid if it contains 'human' and either multiple chains or middle ENDMDL
        is_valid = contains_human and (multiple_chains or middle_end_detected)

        print(
            f"PDB ID {os.path.basename(file_path)} | Chains: {chains} | Middle ENDMDL: {middle_end_detected} | "
            f"Contains 'human': {contains_human} | Valid: {is_valid}"
        )
        return is_valid
    except Exception as e:
        print(f"Error reading file {file_path}: {e}")
        return False

def process_pdb(pdb_id, temp_dir, output_dir):
    """Download, validate, and move valid PDB files."""
    global valid_count, skipped_count, existing_count

    output_path = os.path.join(output_dir, f"{pdb_id}.pdb1")

    # Skip if file already exists
    if os.path.exists(output_path):
        print(f"PDB ID {pdb_id} | Already exists. Skipping download.")
        existing_count += 1
        return "skipped_existing"

    file_path = download_pdb(pdb_id, temp_dir)
    if not file_path:
        skipped_count += 1
        return "skipped"

    if is_valid_pdb(file_path):
        os.rename(file_path, output_path)
        valid_count += 1
        print(f"PDB ID {pdb_id} | Valid file downloaded: {output_path}")
        return "downloaded"
    else:
        os.remove(file_path)
        skipped_count += 1
        print(f"PDB ID {pdb_id} | Does not meet criteria.")
        return "skipped"

if __name__ == "__main__":
    # Fetch PDB IDs
    pdb_ids = fetch_pdb_ids()
    if not pdb_ids:
        print("No PDB IDs retrieved. Exiting.")
        exit()

    # Create directories
    temp_dir = "temp_pdb1"
    output_dir = "valid_pdb1_files"
    os.makedirs(temp_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    # Process files in parallel
    print("Processing PDB files in parallel...")
    total_count = len(pdb_ids)

    Parallel(n_jobs=100)(
        delayed(process_pdb)(pdb_id, temp_dir, output_dir)
        for pdb_id in pdb_ids
    )

    # Final Summary
    print("\n--- Summary ---")
    print(f"Total files processed: {total_count}")
    print(f"Total valid files: {valid_count}")
    print(f"Total skipped files: {skipped_count}")
    print(f"Total existing files: {existing_count}")
