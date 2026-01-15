import pandas as pd, requests, time

file_path = "/Users/Sheva/PDB/11000proteins/interchain_distances_results_with_windows.csv"
out_path  = "/Users/Sheva/PDB/11000proteins/interchain_distances_results_with_windows_with_resolution.csv"

df = pd.read_csv(file_path)
codes = sorted(df["pdb_id"].str[:4].str.upper().unique())

def get_resolution(pdb):
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb}"
    try:
        r = requests.get(url, timeout=10)
        if r.status_code != 200:
            return None
        js = r.json()
        res = js.get("rcsb_entry_info", {}).get("resolution_combined")
        if isinstance(res, list) and res:
            return res[0]
        # fallbacks
        refines = js.get("refine") or []
        if isinstance(refines, list) and refines:
            for blk in refines:
                if "ls_d_res_high" in blk:
                    return blk["ls_d_res_high"]
        return None
    except Exception:
        return None

res_map = {}
for i, pdb in enumerate(codes, 1):
    res_map[pdb] = get_resolution(pdb)
    print(f"[{i}/{len(codes)}] {pdb} → {res_map[pdb]}")
    time.sleep(0.1)  # gentle on API

df["resolution_angstroms"] = df["pdb_id"].str[:4].str.upper().map(res_map)
df.to_csv(out_path, index=False)
print(f"✅ Added resolution column for {len(res_map)} PDBs → {out_path}")
