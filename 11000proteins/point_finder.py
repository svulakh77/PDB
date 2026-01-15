#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import pandas as pd
from pathlib import Path

# === FILE PATHS (11000proteins) ===
hsm_file          = "/Users/Sheva/PDB/11000proteins/HSM_fixed_2_plus1.csv"
clustal_dir       = "/Users/Sheva/PDB/11000proteins/alignments_fasta"
residue_table_dir = "/Users/Sheva/PDB/11000proteins/pdb_residue_tables"
output_file       = "/Users/Sheva/PDB/11000proteins/final_mapped_pdb_residues_ADAPTIVE.csv"

# === POSITION OFFSET ===
HSM_POSITION_OFFSET = 0

# --- helpers ---
ACC_RE = re.compile(r"sp\|([A-Z0-9]{6,10})\|", re.IGNORECASE)
PDB_TAG_FROM_NAME = re.compile(r"^([0-9A-Za-z]{4}_[A-Za-z0-9])_")  # from filename prefix "1ABC_A_..."

# 3-letter → 1-letter
AA3_TO_1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V","SEC":"U","PYL":"O",
    "MSE":"M","HYP":"P","SEP":"S","TPO":"T","PTR":"Y"
}

def read_qs(path: str):
    """
    Stitch query|... and subject|... sequence fragments from a CLUSTAL .aln file.
    Returns (query_seq, subject_seq). Empty strings if not found.
    """
    qf, sf = [], []
    for ln in Path(path).read_text(errors="ignore").splitlines():
        s = ln.strip()
        # skip headers/consensus lines/blank lines
        if not s or s.startswith("CLUSTAL") or all(ch in " *:." for ch in s):
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        ident, frag = parts[0], parts[-1]
        il = ident.lower()
        if il.startswith("query|"):
            qf.append(frag)
        elif il.startswith("subject|"):
            sf.append(frag)
    return "".join(qf), "".join(sf)

def build_seq_from_residue_table(df: pd.DataFrame):
    """
    Supports both mmCIF-style and tables like:
    ['PDB_ID','Chain','Position','3-letter','1-letter','ResidueNumber']
    Returns (seq_list_one_letter, numbering_column, df_used)
    """
    df_norm = df.copy()
    df_norm.columns = [c.lower().strip().replace(" ", "_") for c in df_norm.columns]

    # ----- identity column -----
    if "1-letter" in df.columns:
        seq_list = df["1-letter"].astype(str).str.upper().tolist()
    elif "1_letter" in df_norm.columns:
        seq_list = df_norm["1_letter"].astype(str).str.upper().tolist()
    elif "3-letter" in df.columns:
        seq_list = [AA3_TO_1.get(str(x).upper(), "X") for x in df["3-letter"].astype(str)]
    elif "3_letter" in df_norm.columns:
        seq_list = [AA3_TO_1.get(str(x).upper(), "X") for x in df_norm["3_letter"].astype(str)]
    elif "comp_id" in df_norm.columns:
        seq_list = [AA3_TO_1.get(str(x).upper(), "X") for x in df_norm["comp_id"].astype(str)]
    else:
        raise ValueError("No residue identity column found (1-letter/3-letter/comp_id).")

    # ----- numbering column (PDB residue number, NOT Position) -----

    # 1) Exact, original-case PDB residue-number columns
    if "ResidueNumber" in df.columns:
        return seq_list, "ResidueNumber", df
    if "Residue Number" in df.columns:
        return seq_list, "Residue Number", df

    # 2) Normalized names (from df_norm)
    for candidate in ("residue_number", "residuenumber", "resnum",
                      "resi", "author_seq_id", "label_seq_id", "residue_no"):
        if candidate in df_norm.columns:
            return seq_list, candidate, df_norm

    # 3) Last-resort fallback: position (only if absolutely nothing else)
    if "position" in df_norm.columns:
        return seq_list, "position", df_norm

    raise ValueError("No residue numbering column found.")

def extract_uniprot_from_name(name: str):
    m = ACC_RE.search(name)
    if m:
        return m.group(1).upper()
    stem = re.sub(r"(\.fasta|\.fa|\.aln|\.clustal_aln)$", "", name, flags=re.IGNORECASE)
    last = stem.split("_")[-1]
    return last.upper() if re.fullmatch(r"[A-Z0-9]{6,10}", last) else None

def main():
   # === LOAD HSM (robust column normalization) ===
    hsm_df = pd.read_csv(hsm_file)

    # normalize column names: lowercase + collapse spaces to single space
    norm = {c: re.sub(r"\s+", " ", str(c)).strip().lower() for c in hsm_df.columns}
    hsm_df.rename(columns=norm, inplace=True)

    # find the UniProt column among common variants
    uid_col = None
    for key in ("uniprot id", "uniprot_id", "uniprotid", "uniprot"):
        if key in hsm_df.columns:
            uid_col = key
            break
    if uid_col is None:
        # fallback: use the first column
        uid_col = hsm_df.columns[0]

    # make a canonical "uniprot id" column
    hsm_df["uniprot id"] = hsm_df[uid_col].astype(str).str.strip().str.upper()

    # collect numeric-position columns (after normalization)
    position_cols = [c for c in hsm_df.columns if c != "uniprot id" and str(c).isdigit()]

    records = []
    for _, row in hsm_df.iterrows():
        uid = row["uniprot id"]
        for col in position_cols:
            val = row[col]
            if pd.notna(val):
                try:
                    pos = int(val) + HSM_POSITION_OFFSET
                    records.append({"uniprot id": uid, "uniprot position": pos})
                except Exception:
                    pass
    hsm_long_df = pd.DataFrame(records).drop_duplicates()


    # === iterate alignments ===
    final_results = []
    clustal_files = [f for f in os.listdir(clustal_dir)
                     if f.lower().endswith(".aln") or f.lower().endswith(".clustal_aln")]
    print(f"📂 Found {len(clustal_files)} alignment files")

    for f in clustal_files:
        path = os.path.join(clustal_dir, f)

        # UniProt from filename
        uniprot_id = extract_uniprot_from_name(f)
        if not uniprot_id:
            continue
        positions = hsm_long_df[hsm_long_df["uniprot id"] == uniprot_id]["uniprot position"].tolist()
        if not positions:
            continue

        # read alignment (parser-free)
        uni_seq, pdb_seq = read_qs(path)
        if not uni_seq or not pdb_seq:
            continue

        # map UniProt (ungapped) index → alignment column
        idx_map, counter = {}, -1
        for i, ch in enumerate(uni_seq):
            if ch != "-":
                counter += 1
                idx_map[counter] = i

        # PDB tag: from filename prefix "1ABC_A_..."
        mtag = PDB_TAG_FROM_NAME.match(f)
        if not mtag:
            continue
        pdb_tag = mtag.group(1)
        # residue table path (allow case variants and gz)
        candidates = [
            os.path.join(residue_table_dir, f"{pdb_tag}.csv"),
            os.path.join(residue_table_dir, f"{pdb_tag.lower()}.csv"),
            os.path.join(residue_table_dir, f"{pdb_tag}.csv.gz"),
            os.path.join(residue_table_dir, f"{pdb_tag.lower()}.csv.gz"),
        ]
        residue_path = next((p for p in candidates if os.path.exists(p)), None)
        if not residue_path:
            continue

        # load residue table → 1-letter seq + numbering column
        try:
            pdb_df_raw = pd.read_csv(residue_path)
            seq_list, num_col, pdb_df = build_seq_from_residue_table(pdb_df_raw)
        except Exception:
            continue

        # map each requested UniProt position
        for upos in positions:
            col = idx_map.get(upos - 1)
            if col is None:
                continue

            # 3-mer
            if 0 <= col - 1 and col + 1 < len(uni_seq):
                u3 = uni_seq[col - 1: col + 2]
                p3 = pdb_seq[col - 1: col + 2]
            else:
                u3 = p3 = None

            matched = False
            if u3 and p3 and "-" not in p3:
                hits = [j + 1 for j in range(len(seq_list) - 2)
                        if "".join(seq_list[j:j + 3]) == p3]
                if len(hits) == 1:
                    num = pdb_df.iloc[hits[0]][num_col]
                    try: num = int(num)
                    except Exception: pass
                    final_results.append({
                        "clustal_file": f,
                        "uniprot_id": uniprot_id,
                        "uniprot_position": upos,
                        "used_window": "3-mer",
                        "uniprot_window": u3,
                        "pdb_window": p3,
                        "pdb_id": pdb_tag,
                        "pdb_center_residue_number": num
                    })
                    matched = True

            # 5-mer fallback
            if not matched and 0 <= col - 2 and col + 2 < len(uni_seq):
                u5 = uni_seq[col - 2: col + 3]
                p5 = pdb_seq[col - 2: col + 3]
                if "-" not in p5:
                    hits5 = [j + 2 for j in range(len(seq_list) - 4)
                             if "".join(seq_list[j:j + 5]) == p5]
                    if len(hits5) == 1:
                        num = pdb_df.iloc[hits5[0]][num_col]
                        try: num = int(num)
                        except Exception: pass
                        final_results.append({
                            "clustal_file": f,
                            "uniprot_id": uniprot_id,
                            "uniprot_position": upos,
                            "used_window": "5-mer",
                            "uniprot_window": u5,
                            "pdb_window": p5,
                            "pdb_id": pdb_tag,
                            "pdb_center_residue_number": num
                        })

    # === SAVE ===
    pd.DataFrame(final_results).to_csv(output_file, index=False)
    print(f"✅ Done. {len(final_results)} mappings written → {output_file}")

if __name__ == "__main__":
    main()
