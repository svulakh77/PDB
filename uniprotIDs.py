import csv
import os
import requests

def read_uniprot_ids_from_csv(file_path):
    """Reads UniProt IDs from a given CSV file."""
    uniprot_ids = []
    try:
        with open(file_path, 'r') as csvfile:
            reader = csv.reader(csvfile)
            for row in reader:
                # Assuming UniProt IDs are in the first column
                if row:
                    uniprot_ids.append(row[0].strip())
    except FileNotFoundError:
        print(f"Error: File not found at {file_path}")
    except Exception as e:
        print(f"An error occurred while reading the file: {e}")
    return uniprot_ids

def fetch_and_save_sequence(uniprot_id, output_file):
    """Fetches a sequence for a UniProt ID and appends it to an output FASTA file."""
    try:
        url = f"https://www.uniprot.org/uniprot/{uniprot_id}.fasta"
        response = requests.get(url)
        if response.status_code == 200:
            sequence = response.text
            with open(output_file, 'a') as fasta_file:
                fasta_file.write(sequence)
            print(f"Successfully saved sequence for {uniprot_id}.")
        else:
            print(f"Failed to retrieve sequence for {uniprot_id}. HTTP Status: {response.status_code}")
    except Exception as e:
        print(f"An error occurred while fetching sequence for {uniprot_id}: {e}")

def blast_multiple_uniprot_ids(csv_file_path, output_file):
    """Fetches sequences for multiple UniProt IDs from a CSV file and saves them to a FASTA file."""
    uniprot_ids = read_uniprot_ids_from_csv(csv_file_path)
    if not uniprot_ids:
        print("No UniProt IDs found in the file.")
        return
    
    for uniprot_id in uniprot_ids:
        if uniprot_id:  # Skip empty rows
            fetch_and_save_sequence(uniprot_id, output_file)

if __name__ == "__main__":
    # Update these paths to the correct locations of your input and output files
    csv_file_path = "/Users/Sheva/PDB/HSM_fixed_2.csv"  # Adjust the file path
    output_file = "/Users/Sheva/PDB/fetched_sequences.fasta"  # FASTA file to save sequences

    if not os.path.exists(csv_file_path):
        print(f"File not found: {csv_file_path}. Please check the path.")
    else:
        print(f"Fetching sequences for UniProt IDs from {csv_file_path}...")
        print(f"Sequences will be saved to {output_file}.")
        blast_multiple_uniprot_ids(csv_file_path, output_file)

