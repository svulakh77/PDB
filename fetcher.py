import os
import requests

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
        "request_options": {
            "return_all_hits": True
        },
        "return_type": "entry"
    }

    try:
        response = requests.post(url, json=query)
        if response.status_code == 200:
            results = response.json()
            pdb_ids = [entry["identifier"] for entry in results["result_set"]]
            print(f"Found {len(pdb_ids)} PDB IDs.")
            return pdb_ids
        else:
            print(f"Failed to fetch PDB IDs: HTTP {response.status_code}")
            print(f"Response: {response.text}")
            return []
    except requests.exceptions.RequestException as e:
        print(f"Request failed: {e}")
        return []

def download_pdb1(pdb_id, temp_dir):
    """Download the pdb1 file for a PDB entry."""
    print(f"Downloading pdb1 file for {pdb_id}...")
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb1"
    file_path = os.path.join(temp_dir, f"{pdb_id}.pdb1")
    try:
        response = requests.get(url)
        if response.status_code == 200:
            with open(file_path, "wb") as file:
                file.write(response.content)
            print(f"Downloaded: {file_path}")
            return file_path
        else:
            print(f"Failed to download pdb1 file for {pdb_id}: HTTP {response.status_code}")
            return None
    except requests.exceptions.RequestException as e:
        print(f"Request failed for pdb1 download of {pdb_id}: {e}")
        return None

def is_valid_pdb(file_path):
    """Check if the PDB file contains 'human' and has multiple chains."""
    try:
        with open(file_path, "r") as file:
            content = file.readlines()  # Read the file line-by-line
            
            # Check if "human" is present in HEADER, TITLE, or KEYWDS
            contains_human = any(
                "human" in line.lower() and any(keyword in line.lower() for keyword in ["header", "title", "keywds"])
                for line in content
            )

            # Extract unique chain identifiers from ATOM and HETATM records
            chains = set()
            for line in content:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    chains.add(line[21])  # Chain ID is at position 22 (0-indexed)

            # Detect `END` in the middle of the file
            middle_end_detected = any(
                line.startswith("END") and i < len(content) - 5
                for i, line in enumerate(content)
            )

            # Determine if the file is multi-chain
            multiple_chains = len(chains) > 1 or middle_end_detected

            print(f"Chains detected (unique chains): {chains} | Middle END: {middle_end_detected} | Contains 'human': {contains_human}")
            
            return contains_human and multiple_chains
    except Exception as e:
        print(f"Error reading file {file_path}: {e}")
        return False

if __name__ == "__main__":
    # Step 1: Fetch PDB IDs
    pdb_ids = fetch_pdb_ids()
    if not pdb_ids:
        print("No PDB IDs were retrieved. Exiting.")
        exit()

    # Step 2: Create temporary and output directories
    temp_dir = "temp_pdb1"
    output_dir = "valid_pdb1_files"
    os.makedirs(temp_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    # Step 3: Process and filter entries
    skipped_count = 0
    downloaded_count = 0

    for pdb_id in pdb_ids:
        try:
            pdb_file = download_pdb1(pdb_id, temp_dir)
            if pdb_file and is_valid_pdb(pdb_file):
                # Valid file: move to output directory and increment downloaded_count
                output_path = os.path.join(output_dir, os.path.basename(pdb_file))
                os.rename(pdb_file, output_path)
                print(f"Valid PDB file saved: {output_path}")
                downloaded_count += 1
            else:
                # Invalid file: increment skipped_count
                print(f"PDB ID {pdb_id} does not meet criteria.")
                skipped_count += 1
        except Exception as e:
            # Handle errors gracefully and count as skipped
            print(f"Error processing PDB ID {pdb_id}: {e}")
            skipped_count += 1

        # Debugging count tracking
        print(f"Processed PDB ID {pdb_id}. Downloaded: {downloaded_count}, Skipped: {skipped_count}")

    # Final Summary
    total_processed = downloaded_count + skipped_count
    print("\n--- Summary ---")
    print(f"Total PDB IDs processed: {len(pdb_ids)}")
    print(f"Total valid files downloaded: {downloaded_count}")
    print(f"Total skipped: {skipped_count}")

    # Sanity check: ensure total counts match
    if total_processed != len(pdb_ids):
        print(f"Warning: Total processed ({total_processed}) does not match total PDB IDs ({len(pdb_ids)}).")
