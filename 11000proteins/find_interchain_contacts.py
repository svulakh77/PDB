#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os, re, gzip, argparse, tempfile
import numpy as np
import pandas as pd
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

# ---------------------------
# 3-letter -> 1-letter map (AA + common mods + nucleic)
# ---------------------------
AA3_TO_1 = {
    # amino acids
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V","SEC":"U","PYL":"O",
    # common modified residues
    "MSE":"M","HYP":"P","SEP":"S","TPO":"T","PTR":"Y",
    # DNA / RNA variants (so windows like DTD become TTT etc.)
    "DA":"A","DT":"T","DG":"G","DC":"C",
    "RA":"A","RU":"U","RG":"G","RC":"C",
    "A":"A","U":"U","G":"G","C":"C","I":"I","DI":"I","RI":"I",
}

# ---------------------------
# helpers
# ---------------------------
def read_pdb_any(path: str):
    """Read .pdb / .pdb1 or their .gz variants into a DataFrame of ATOM/HETATM."""
    if path.lower().endswith(".gz"):
        with gzip.open(path, "rt") as f:
            text = f.read()
    else:
        with open(path, "rt") as f:
            text = f.read()

    atoms = []
    for ln in text.splitlines():
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        try:
            atoms.append({
                "record_name": ln[0:6].strip(),                # ATOM/HETATM
                "atom_number": int(ln[6:11]),
                "atom_name": ln[12:16].strip(),
                "alt_loc": ln[16].strip(),
                "residue_name": ln[17:20].strip().upper(),
                "chain_id": ln[21].strip(),
                "residue_number": int(ln[22:26]),
                "insertion": ln[26].strip(),
                "x_coord": float(ln[30:38]),
                "y_coord": float(ln[38:46]),
                "z_coord": float(ln[46:54]),
                "occupancy": float(ln[54:60] or 0),
                "b_factor": float(ln[60:66] or 0),
                "element_symbol": ln[76:78].strip(),
                "charge": ln[78:80].strip(),
            })
        except Exception:
            pass

    if not atoms:
        raise ValueError("no ATOM/HETATM records parsed")

    return pd.DataFrame(atoms)

def build_chain_maps(atom_df: pd.DataFrame):
    """ATOM df → (coords_by_chain_res, resseq_by_chain)."""
    coords_by_chain_res, resseq_by_chain = {}, {}
    for ch, dfc in atom_df.groupby(atom_df["chain_id"].astype(str)):
        resnums = dfc["residue_number"].astype(int).drop_duplicates().sort_values().to_list()
        coords_by_chain_res[ch] = {
            int(rn): dfc[dfc["residue_number"] == rn][["x_coord","y_coord","z_coord"]].to_numpy()
            for rn in resnums
        }
        seq = []
        for rn in resnums:
            resname = str(dfc[dfc["residue_number"] == rn]["residue_name"].iloc[0]).upper()
            seq.append((int(rn), resname))
        resseq_by_chain[ch] = seq
    return coords_by_chain_res, resseq_by_chain

def one_letter_3mer(res_num: int, residues_list):
    """residues_list: [(resnum, 'ALA'), ...] → 1-letter 'XYZ' with '-' at edges (unknown = 'X')."""
    idx = None
    for i, (rn, _) in enumerate(residues_list):
        if rn == res_num:
            idx = i
            break
    if idx is None:
        return None
    out = []
    for off in (-1, 0, 1):
        j = idx + off
        if 0 <= j < len(residues_list):
            aa3 = residues_list[j][1].upper()
            out.append(AA3_TO_1.get(aa3, "X"))
        else:
            out.append("-")
    return "".join(out)

def norm_cols_case_insensitive(df: pd.DataFrame, want):
    """Return DF with wanted column names (case-insensitive remap)."""
    lowmap = {c.lower(): c for c in df.columns}
    missing = [c for c in want if c.lower() not in lowmap]
    if missing:
        raise SystemExit(f"CSV missing required columns: {missing}")
    return df.rename(columns={lowmap[c.lower()]: c for c in want})

def build_strict_seeds(df_sub: pd.DataFrame):
    """STRICT: only exact (chain_orig, resnum) from CSV."""
    seeds = defaultdict(set)
    for chain_orig, rn in df_sub[["chain_orig","resnum"]].itertuples(index=False, name=None):
        seeds[str(chain_orig)].add(int(rn))
    return {ch: sorted(v) for ch, v in seeds.items()}

# ---------------------------
# worker for one pdb file
# ---------------------------
def process_one(pdb_path, df_sub_for_code, distance_cutoff):
    """
    For a single PDB file:
      - Read structure (updated_combined_pymol or pdb1/pdb.gz/etc.)
      - For each seed row in df_sub_for_code (which has resnum + pdb_window),
        find matching residues in *any chain* whose 1-letter 3-mer == pdb_window.
      - For each such seed, find residues in other chains within distance_cutoff.
    """
    rows = []
    counts = {"seeds_total": 0, "seeds_present": 0, "seeds_window_ok": 0, "hits": 0}

    # parse 4-letter code from filename
    m = re.search(r"([0-9][A-Za-z0-9]{3})", os.path.basename(pdb_path))
    if not m:
        return rows, counts
    pdb_code = m.group(1).lower()

    # read atoms
    try:
        atom_df = read_pdb_any(pdb_path)
    except Exception:
        return rows, counts

    # need at least 2 chains
    chains_present = atom_df["chain_id"].astype(str).unique()
    if len(chains_present) < 2:
        return rows, counts

    coords_by_chain_res, resseq_by_chain = build_chain_maps(atom_df)

    # ---- build "seed patterns" from CSV (ignoring original chain) ----
    # Each seed: residue number + desired 1-letter 3-mer + UniProt info.
    seed_patterns = []
    for _, r in df_sub_for_code.iterrows():
        try:
            rn = int(r["resnum"])
        except Exception:
            continue
        w_csv = str(r.get("pdb_window", "")).upper()
        # skip if window is junk
        if not w_csv or len(w_csv) != 3:
            continue
        uni_tuple = (
            r.get("uniprot_id"),
            r.get("uniprot_position"),
            r.get("uniprot_window"),
        )
        seed_patterns.append({"resnum": rn, "w_csv": w_csv, "uni": uni_tuple})

    counts["seeds_total"] = len(seed_patterns)
    if counts["seeds_total"] == 0:
        return rows, counts

    # ---- find matching seeds in *all chains* of this structure ----
    # seeds_ok: chain -> list of residue numbers that match a pattern
    # seed_meta: (chain, resnum) -> (w_csv, w_struct, uni_tuple)
    seeds_ok = defaultdict(list)
    seed_meta = {}

    for ch, residues_list in resseq_by_chain.items():
        present_resnums = set(coords_by_chain_res[ch].keys())
        for sp in seed_patterns:
            rn = sp["resnum"]
            if rn not in present_resnums:
                continue
            w_struct = one_letter_3mer(rn, residues_list)
            if w_struct is None:
                continue
            if w_struct == sp["w_csv"]:
                seeds_ok[ch].append(rn)
                seed_meta[(ch, rn)] = (sp["w_csv"], w_struct, sp["uni"])

    counts["seeds_present"] = sum(len(v) for v in seeds_ok.values())
    counts["seeds_window_ok"] = counts["seeds_present"]
    if not any(seeds_ok.values()):
        return rows, counts

    chains = list(coords_by_chain_res.keys())

    # ---- search contacts between seeds and all residues in other chains ----
    for i in range(len(chains)):
        for j in range(i + 1, len(chains)):
            ch1, ch2 = chains[i], chains[j]

            # ch1 seeds vs all residues of ch2
            pts1 = seeds_ok.get(ch1, [])
            if pts1:
                coords1 = coords_by_chain_res[ch1]
                coords2 = coords_by_chain_res[ch2]
                all_res2 = list(coords2.keys())
                for r1 in pts1:
                    a1 = coords1[r1]
                    w1_csv, w1_struct, uni_tuple = seed_meta.get((ch1, r1), ("", "", (None, None, None)))
                    for r2 in all_res2:
                        a2 = coords2[r2]
                        dmin = float(np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1).min())
                        if dmin <= distance_cutoff:
                            w2 = one_letter_3mer(r2, resseq_by_chain.get(ch2, []))
                            rows.append({
                                "pdb_id": pdb_code.upper(),
                                "chain_desired": ch1,
                                "residue_desired": int(r1),
                                "window_desired_csv": w1_csv,
                                "window_desired_struct": w1_struct,
                                "chain_found": ch2,
                                "residue_found": int(r2),
                                "window_found": w2,
                                "distance": dmin,
                                "uniprot_id": uni_tuple[0],
                                "uniprot_position": uni_tuple[1],
                                "uniprot_window": uni_tuple[2],
                            })
                            counts["hits"] += 1

            # ch2 seeds vs all residues of ch1
            pts2 = seeds_ok.get(ch2, [])
            if pts2:
                coords1 = coords_by_chain_res[ch1]
                coords2 = coords_by_chain_res[ch2]
                all_res1 = list(coords1.keys())
                for r2 in pts2:
                    a2 = coords2[r2]
                    w2_csv, w2_struct, uni_tuple = seed_meta.get((ch2, r2), ("", "", (None, None, None)))
                    for r1 in all_res1:
                        a1 = coords1[r1]
                        dmin = float(np.linalg.norm(a2[:, None, :] - a1[None, :, :], axis=-1).min())
                        if dmin <= distance_cutoff:
                            w1 = one_letter_3mer(r1, resseq_by_chain.get(ch1, []))
                            rows.append({
                                "pdb_id": pdb_code.upper(),
                                "chain_desired": ch2,
                                "residue_desired": int(r2),
                                "window_desired_csv": w2_csv,
                                "window_desired_struct": w2_struct,
                                "chain_found": ch1,
                                "residue_found": int(r1),
                                "window_found": w1,
                                "distance": dmin,
                                "uniprot_id": uni_tuple[0],
                                "uniprot_position": uni_tuple[1],
                                "uniprot_window": uni_tuple[2],
                            })
                            counts["hits"] += 1

    return rows, counts

# ---------------------------
# main
# ---------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Strict inter-chain contact finder with seed-window verification (1-letter 3-mers), keeping UniProt metadata."
    )
    ap.add_argument("--csv", required=True, help="final_mapped_pdb_residues_ADAPTIVE.csv")
    ap.add_argument("--pdb-folder", required=True, help="Folder with bioassembly files (.pdb/.pdb1/.gz)")
    ap.add_argument("--out", required=True, help="Output CSV path")
    ap.add_argument("--distance-cutoff", type=float, default=5.0, help="Å cutoff (default 5.0)")
    ap.add_argument("--jobs", type=int, default=8, help="Parallel workers (default 8)")
    ap.add_argument("--progress-every", type=int, default=50, help="Progress print frequency (files)")
    args = ap.parse_args()

    # --- load mapping (case-insensitive) and keep required columns + UniProt columns
    pts_all = pd.read_csv(args.csv, dtype=str)
    must_have = ["pdb_id", "pdb_center_residue_number", "pdb_window",
                 "uniprot_id", "uniprot_position", "uniprot_window"]
    pts_all = norm_cols_case_insensitive(pts_all, must_have + [c for c in pts_all.columns if c not in must_have])

    pts = pts_all.copy()
    pts["pdb_id"] = pts["pdb_id"].astype(str).str.strip()
    pts = pts[pts["pdb_id"].str.contains("_", na=False)].copy()
    pts["chain_orig"] = pts["pdb_id"].str.split("_").str[1]
    pts["pdb_base"]   = pts["pdb_id"].str.split("_").str[0].str.lower()
    pts["resnum"]     = pd.to_numeric(pts["pdb_center_residue_number"], errors="coerce").astype("Int64")
    pts = pts[pts["resnum"].notna()].copy()
    pts["resnum"] = pts["resnum"].astype(int)
    pts["pdb_window"] = pts["pdb_window"].astype(str).str.upper()

    whitelist = set(pts["pdb_base"].unique())
    print(f"Seeds in CSV: {len(pts)} rows | Unique PDBs expected: {len(whitelist)}")

    # enumerate assembly files that match whitelist (by code anywhere in filename)
    valid_exts = (".pdb1",".pdb1.gz",".pdb",".pdb.gz")
    code_re = re.compile(r"([0-9][A-Za-z0-9]{3})")
    files = []
    for root, _, fs in os.walk(args.pdb_folder):
        for f in fs:
            if not f.lower().endswith(valid_exts):
                continue
            m = code_re.search(f)
            if not m:
                continue
            code = m.group(1).lower()
            if code in whitelist:
                files.append(os.path.join(root, f))

    present_codes = sorted(set(code_re.search(os.path.basename(p)).group(1).lower() for p in files))
    missing = sorted(whitelist - set(present_codes))
    print(f"Assemblies found for {len(present_codes)}/{len(whitelist)} PDBs ({len(missing)} missing).")

    if not files:
        print("No matching assemblies found. Nothing to do.")
        return

    # split mapping rows by pdb code for quick lookup in workers
    by_code = {code: pts[pts["pdb_base"] == code].copy() for code in whitelist}

    total_hits = 0
    total_seeds = total_present = total_ok = 0
    out_rows = []

    print(f"Dispatching {len(files)} jobs with --jobs={args.jobs} …")
    with ProcessPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = []
        for p in files:
            m = code_re.search(os.path.basename(p))
            code = m.group(1).lower()
            futs.append(ex.submit(process_one, p, by_code.get(code, pts.iloc[0:0]), args.distance_cutoff))

        for i, fut in enumerate(as_completed(futs), 1):
            rows, cnt = fut.result()
            out_rows.extend(rows)
            total_hits += cnt.get("hits", 0)
            total_seeds += cnt.get("seeds_total", 0)
            total_present += cnt.get("seeds_present", 0)
            total_ok += cnt.get("seeds_window_ok", 0)

            if (i % args.progress_every) == 0 or i == 1 or i == len(futs):
                print(f"[{i}/{len(futs)}] files done | hits={total_hits} | "
                      f"seeds: total={total_seeds}, present={total_present}, window_ok={total_ok}")

    # write
    cols = [
        "pdb_id","chain_desired","residue_desired",
        "window_desired_csv","window_desired_struct",
        "chain_found","residue_found","window_found","distance",
        "uniprot_id","uniprot_position","uniprot_window"
    ]
    if not out_rows:
        print("No contacts found (after seed window verification).")
        pd.DataFrame(columns=cols).to_csv(args.out, index=False)
        print(f"→ {args.out}")
        return

    df_out = pd.DataFrame(out_rows)
    df_out["distance"] = df_out["distance"].map(lambda x: f"{x:,.6f}")
    df_out = df_out[cols]
    df_out.to_csv(args.out, index=False)
    print(f"\nDone. Files processed: {len(files)} | Hits: {len(df_out)}")
    print(f"→ {args.out}")

if __name__ == "__main__":
    main()
