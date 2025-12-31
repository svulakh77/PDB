import pandas as pd

# Load your merged file
df = pd.read_csv("/Users/Sheva/PDB/PDB_point_extraction/merged_with_uniprot_info.csv")

# Grouping keys — define what constitutes a "match"
group_cols = [
    "uniprot_id", "uniprot_position", "uniprot_window",
    "pdb_id", "chain_desired", "residue_desired", "window_desired",
    "chain_found", "resolution", "protein_name"
]

# Collapse varying values and clean residue_found
collapsed = df.groupby(group_cols, as_index=False).agg({
    "residue_found": lambda x: ",".join(
        sorted({str(int(float(i))) for i in x if pd.notna(i) and str(i).strip("0") != ""})
    ),
    "window_found": lambda x: ",".join(sorted(set(str(i) for i in x if pd.notna(i)))),
    "distance": lambda x: ",".join(sorted(set(str(i) for i in x if pd.notna(i))))
})

# Save to output
collapsed.to_csv("collapsed_comma_cleaned.csv", index=False)
print("✅ Output saved to collapsed_comma_cleaned.csv")
