import os

def get_protein_code(input_file):
    """
    Extracts the protein code (usually the first 4 characters of the header) from a PDB file.

    Parameters:
        input_file (str): Path to the PDB file.

    Returns:
        str: The protein code extracted from the PDB file.
    """
    with open(input_file, "r") as file:
        first_line = file.readline()
        # Typically, the protein code is the first 4 characters of the first line of the PDB file
        protein_code = first_line[:4].strip()
    return protein_code

def split_pdb_by_end(input_file):
    """
    Splits a PDB file into parts by the keyword "END", and returns a list of parts.

    Parameters:
        input_file (str): Path to the PDB file.

    Returns:
        list: A list where each item is a string representing a part of the PDB file between "END".
    """
    with open(input_file, "r") as file:
        content = file.read()
        
    # Split content by "ENDMDL" keyword, ensuring we include "END" in each part.
    parts = content.split("ENDMDL")
    # Append "END" to the last part since it was split off.
    parts = [part.strip() + " ENDMDL" for part in parts if part.strip()]

    return parts

def assign_chain_letters(parts):
    """
    Assigns chain letters alphabetically (A, B, C, ...) to each part.

    Parameters:
        parts (list): List of PDB parts (strings).

    Returns:
        list: List of PDB parts with updated chain letters.
    """
    updated_parts = []
    
    for i, part in enumerate(parts):
        # Get the new chain letter (A, B, C, etc.)
        new_chain = chr(65 + i)  # A, B, C, ...
        
        # Replace all chain identifiers in the part with the new chain letter
        updated_part = []
        for line in part.splitlines():
            if line.startswith("ATOM") or line.startswith("HETATM") or line.startswith("ANISOU"):
                # Replace the chain letter (located at position 22, index 21)
                line = line[:21] + new_chain + line[22:]
            updated_part.append(line)
        
        # Join the lines back to form the updated part
        updated_parts.append("\n".join(updated_part))
    
    return updated_parts

def save_parts(input_file, updated_parts):
    """
    Saves each part to a separate PDB file.

    Parameters:
        input_file (str): Path to the original PDB file.
        updated_parts (list): List of PDB parts with updated chain letters.
    """
    # Extract protein code from the original file
    protein_code = get_protein_code(input_file)

    # Create an output directory
    output_dir = os.path.splitext(input_file)[0] + "_split"
    os.makedirs(output_dir, exist_ok=True)

    # Save each part to a separate file
    for i, part in enumerate(updated_parts):
        output_filename = os.path.join(output_dir, f"{protein_code}_part_{chr(65 + i)}.pdb")
        with open(output_filename, "w") as out_file:
            out_file.write(part)
        print(f"Saved {output_filename}")

def create_updated_combined_file(input_file, updated_parts):
    """
    Creates a single updated PDB file with all chain letters alphabetically (A, B, C, ...).

    Parameters:
        input_file (str): Path to the original PDB file.
        updated_parts (list): List of PDB parts with updated chain letters.
    """
    # Extract protein code from the original file
    protein_code = get_protein_code(input_file)

    # Create a single updated PDB file
    updated_combined_filename = os.path.splitext(input_file)[0] + "_updated_combined_old.pdb"
    with open(updated_combined_filename, "w") as out_file:
        for part in updated_parts:
            out_file.write(part + "\n")
    
    print(f"Saved combined updated PDB file: {updated_combined_filename}")

def split_pdb_file(input_file):
    """
    Splits a PDB file by the word 'ENDMDL' and assigns chain letters alphabetically (A, B, C, ...) to each part,
    and creates an additional combined PDB file with all updated chain letters.

    Parameters:
        input_file (str): Path to the PDB file.
    """
    parts = split_pdb_by_end(input_file)
    updated_parts = assign_chain_letters(parts)
    save_parts(input_file, updated_parts)
    create_updated_combined_file(input_file, updated_parts)

# Example usage
file_to_split = "/Users/Sheva/PDB/PDBFiles/4h33.pdb1"  
try:
    split_pdb_file(file_to_split)
    print("PDB file has been split and saved.")
except Exception as e:
    print(f"Error: {e}")
