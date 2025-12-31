import pandas as pd

# File paths
input_file = "/Users/Sheva/PDB/HSM_fixed_2.csv"  # Update if needed
output_file = "/Users/Sheva/PDB/HSM_fixed_2_cleaned.csv"

# Step 1: Load CSV file as string type to avoid float conversion issues
df = pd.read_csv(input_file, header=None, dtype=str)

# Step 2: Rename the first column to "UniProt_ID"
df.rename(columns={0: "UniProt_ID"}, inplace=True)

# Step 3: Drop rows where UniProt_ID is NaN
df.dropna(subset=["UniProt_ID"], inplace=True)

# Step 4: Convert UniProt_ID column to string and remove numeric-only rows
df["UniProt_ID"] = df["UniProt_ID"].astype(str)
df = df[~df["UniProt_ID"].str.match(r'^\d+$')]  # Removes rows where UniProt_ID is just a number

# Step 5: Remove empty columns (columns that contain only NaN values)
df.dropna(axis=1, how="all", inplace=True)

# Step 6: Merge multiple residue numbers into a single comma-separated string
df.set_index("UniProt_ID", inplace=True)
df = df.apply(lambda row: ",".join(row.dropna().astype(str)), axis=1).reset_index()

# Step 7: Rename columns correctly
df.columns = ["UniProt_ID", "Residue_Numbers"]

# Step 8: Save cleaned output
df.to_csv(output_file, index=False)
print(f"✅ File saved: {output_file}")
