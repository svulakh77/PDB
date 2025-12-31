import pandas as pd

# Paths
input_csv = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_sorted_by_protein.csv"
output_csv = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_grouped.csv"

# Load CSV
df = pd.read_csv(input_csv)

# Sort by desired and found 3-mers
df_sorted = df.sort_values(by=['window_desired', 'window_found'])

# Create a combined key of both columns
combined_keys = df_sorted['window_desired'] + "_" + df_sorted['window_found']

# Factorize to assign a unique group number to each unique pair
df_sorted['group_id'] = pd.factorize(combined_keys)[0] + 1  # +1 to start groups from 1 instead of 0

# Save to CSV
df_sorted.to_csv(output_csv, index=False)

print(f"Grouped CSV saved to {output_csv}")
