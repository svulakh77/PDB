import os
import pandas as pd
import numpy as np
from biopandas.pdb import PandasPdb

# Settings
csv_path = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_with_windows_identity_gt_50.csv"
pdb_folder = "/Users/Sheva/PDB/PDB_point_extraction/raw_pdbs/"
distance_cutoff = 4.0
output_file = "/Users/Sheva/PDB/PDB_point_extraction/interchain_distances_results_with_windows_over95.csv"

# Load CSV with points
df_points_all = pd.read_csv(csv_path)
print("CSV Columns found:", list(df_points_all.columns))

# Filter for blast_percent_identity > 95
df_points = df_points_all[df_points_all['blast_percent_identity'] > 95].copy()
print(f"Filtered points count with blast_percent_identity > 95: {len(df_points)}")

# Add columns for chain and pdb base id (lowercase pdb base)
df_points['chain'] = df_points['pdb_id'].apply(lambda x: x.split('_')[1])
df_points['pdb_id_base'] = df_points['pdb_id'].apply(lambda x: x.split('_')[0].lower())

grouped_points = df_points.groupby(['pdb_id_base', 'chain'])

# Helper to build 3-mer window for a residue in a chain sequence (from PDB)
def get_3mer_window(res_num, residues_list):
    idx = None
    for i, (rn, res_name) in enumerate(residues_list):
        if rn == res_num:
            idx = i
            break
    if idx is None:
        return None
    window = []
    for offset in [-1, 0, 1]:
        pos = idx + offset
        if 0 <= pos < len(residues_list):
            window.append(residues_list[pos][1])
        else:
            window.append('-')  # Placeholder for missing residues
    return ''.join(window)

results = []

pdb_files = [f for f in os.listdir(pdb_folder) if f.endswith("_updated_combined_pymol.pdb")]

for pdb_file in pdb_files:
    pdb_id_base = pdb_file[:4]
    print(f"\nProcessing PDB file: {pdb_file}")

    pdb_path = os.path.join(pdb_folder, pdb_file)
    if not os.path.isfile(pdb_path):
        print(f"File not found: {pdb_path}")
        continue

    # Read PDB structure
    structure = PandasPdb().read_pdb(pdb_path)
    atom_df = structure.df['ATOM']

    chains = atom_df['chain_id'].unique()
    print(f"Chains found in PDB: {chains}")

    # Build residue sequence map per chain: dict(chain -> list of tuples (res_num, res_name_3letter))
    chain_resseq = {}
    for chain in chains:
        df_chain = atom_df[atom_df['chain_id'] == chain]
        res_nums = sorted(df_chain['residue_number'].unique())
        res_names = []
        for rn in res_nums:
            resname = df_chain[df_chain['residue_number'] == rn]['residue_name'].iloc[0]
            res_names.append((rn, resname))
        chain_resseq[chain] = res_names

    # Build coordinates dict per chain and residue for fast lookup
    coords_by_chain_res = {}
    for chain in chains:
        df_chain = atom_df[atom_df['chain_id'] == chain]
        coords_by_res = {}
        for rn in df_chain['residue_number'].unique():
            coords = df_chain[df_chain['residue_number'] == rn][['x_coord', 'y_coord', 'z_coord']].to_numpy()
            coords_by_res[rn] = coords
        coords_by_chain_res[chain] = coords_by_res

    # Now compare chains pairwise (different chains)
    for i in range(len(chains)):
        for j in range(i+1, len(chains)):
            chain1 = chains[i]
            chain2 = chains[j]

            # Get desired residues from filtered CSV for chain1 and chain2 (if any)
            try:
                points_chain1 = grouped_points.get_group((pdb_id_base, chain1))['pdb_center_residue_number'].tolist()
            except KeyError:
                points_chain1 = []

            try:
                points_chain2 = grouped_points.get_group((pdb_id_base, chain2))['pdb_center_residue_number'].tolist()
            except KeyError:
                points_chain2 = []

            if len(points_chain1) == 0 and len(points_chain2) == 0:
                # No points of interest on either chain, skip
                continue

            coords_chain1 = coords_by_chain_res.get(chain1, {})
            coords_chain2 = coords_by_chain_res.get(chain2, {})

            all_res_chain1 = list(coords_chain1.keys())
            all_res_chain2 = list(coords_chain2.keys())

            # Compare points_chain1 to all residues on chain2
            for res1 in points_chain1:
                if res1 not in coords_chain1:
                    continue
                coords1 = coords_chain1[res1]
                window1 = get_3mer_window(res1, chain_resseq[chain1])  # from PDB sequence

                for res2 in all_res_chain2:
                    coords2 = coords_chain2[res2]
                    dist_matrix = np.linalg.norm(coords1[:, None, :] - coords2[None, :, :], axis=-1)
                    min_dist = dist_matrix.min()
                    if min_dist <= distance_cutoff:
                        window2 = get_3mer_window(res2, chain_resseq[chain2])  # from PDB sequence
                        results.append({
                            'pdb_id': pdb_id_base.upper(),
                            'chain_desired': chain1,
                            'residue_desired': res1,
                            'window_desired': window1,
                            'chain_found': chain2,
                            'residue_found': res2,
                            'window_found': window2,
                            'distance': min_dist
                        })

            # Compare points_chain2 to all residues on chain1
            for res2 in points_chain2:
                if res2 not in coords_chain2:
                    continue
                coords2 = coords_chain2[res2]
                window2 = get_3mer_window(res2, chain_resseq[chain2])  # from PDB sequence

                for res1 in all_res_chain1:
                    coords1 = coords_chain1[res1]
                    dist_matrix = np.linalg.norm(coords2[:, None, :] - coords1[None, :, :], axis=-1)
                    min_dist = dist_matrix.min()
                    if min_dist <= distance_cutoff:
                        window1 = get_3mer_window(res1, chain_resseq[chain1])  # from PDB sequence
                        results.append({
                            'pdb_id': pdb_id_base.upper(),
                            'chain_desired': chain2,
                            'residue_desired': res2,
                            'window_desired': window2,
                            'chain_found': chain1,
                            'residue_found': res1,
                            'window_found': window1,
                            'distance': min_dist
                        })

print(f"Done! Found {len(results)} close interchain residue pairs within {distance_cutoff} Å")

# Save results
df_results = pd.DataFrame(results)
df_results.to_csv(output_file, index=False)
print(f"Results saved to {output_file}")

