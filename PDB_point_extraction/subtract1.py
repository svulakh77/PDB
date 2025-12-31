import pandas as pd

# Load the merged file
df = pd.read_csv("/Users/Sheva/PDB/PDB_point_extraction/merged_with_uniprot_info.csv")

# Add 1 to uniprot_position
df["uniprot_position"] = pd.to_numeric(df["uniprot_position"], errors="coerce") + 1

# Save it back
df.to_csv("/Users/Sheva/PDB/PDB_point_extraction/merged_with_uniprot_info.csv", index=False)

print("✅ Updated uniprot_position and saved.")
