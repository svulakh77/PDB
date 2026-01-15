#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse, csv, os, re, sys, gzip
from pathlib import Path
from typing import Optional, Dict, Tuple, List
from concurrent.futures import ThreadPoolExecutor, as_completed

# ---------- AA maps ----------
AA3 = {
    "A":"ALA","R":"ARG","N":"ASN","D":"ASP","C":"CYS","Q":"GLN","E":"GLU","G":"GLY",
    "H":"HIS","I":"ILE","L":"LEU","K":"LYS","M":"MET","F":"PHE","P":"PRO","S":"SER",
    "T":"THR","W":"TRP","Y":"TYR","V":"VAL","U":"SEC","O":"PYL","B":"ASX","Z":"GLX",
    "X":"UNK","J":"XLE","*":"***","?":"???","-":"---"
}
AA3_TO_1 = {v: k for k, v in AA3.items() if len(v) == 3}

PDB_SIMPLE_RE = re.compile(r"([0-9][A-Za-z0-9]{3})[_\.\-:]?([A-Za-z0-9])$")
PDB_CODE_RE = re.compile(r"([0-9][A-Za-z0-9]{3})")


def autodetect_delim(p: Path) -> str:
    try:
        first = p.read_text(errors="ignore").splitlines()[0]
    except Exception:
        first = ""
    if "\t" in first:
        return "\t"
    if "," in first:
        return ","
    return "\t"


def to_pc(s: str) -> Optional[str]:
    """
    Map subject ID to a PDB_chain key like 4MSV_A.
    Accepts things like:
      - pdb|4MSV|A
      - 4MSV_A
      - 4msvA
    """
    s = (s or "").strip()
    if not s:
        return None
    if "|" in s:
        parts = s.split("|")
        if len(parts) >= 3 and parts[0].lower() == "pdb":
            return f"{parts[1].upper()}_{parts[2]}"
    m = PDB_SIMPLE_RE.match(s)
    if m:
        pdbid, chain = m.group(1).upper(), m.group(2)
        return f"{pdbid}_{chain}"
    return None


def parse_tsv_for_pdb_chains(tsv: Path):
    """
    Read BLAST-style TSV/CSV, return set of PDB_chain IDs like 4MSV_A.
    Uses sacc if present, else sseqid.
    """
    delim = autodetect_delim(tsv)
    pcs = set()
    with open(tsv, newline="") as f:
        r = csv.reader(f, delimiter=delim)
        header = next(r)
        n2i = {h.strip(): i for i, h in enumerate(header)}
        isacc   = n2i.get("sacc", 13) if len(header) > 13 else None
        isseqid = n2i.get("sseqid", 1)

        for row in r:
            sid = ""
            if isacc is not None and isacc < len(row):
                sid = (row[isacc] or "").strip()
            if not sid and isseqid is not None and isseqid < len(row):
                sid = (row[isseqid] or "").strip()
            if not sid:
                continue
            pc = to_pc(sid)
            if pc:
                pcs.add(pc)
    return pcs


def open_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_pdb_residues(path: Path) -> Dict[str, List[Tuple[int, str]]]:
    """
    Parse a PDB-style file and return:
        { chain_id: [(resseq, resname3), ...] }
    Uses ATOM lines and integer residue_number in cols 23-26.
    """
    chain_residues: Dict[str, List[Tuple[int, str]]] = {}
    seen = set()

    with open_maybe_gz(path) as f:
        for ln in f:
            if not ln.startswith("ATOM"):
                continue
            if len(ln) < 26:
                continue
            chain = ln[21].strip() or "_"
            try:
                resseq = int(ln[22:26])
            except ValueError:
                continue
            resname3 = ln[17:20].strip().upper()
            key = (chain, resseq)
            if key in seen:
                continue
            seen.add(key)
            chain_residues.setdefault(chain, []).append((resseq, resname3))

    # sort residues by residue number (in case file is weirdly ordered)
    for ch in chain_residues:
        chain_residues[ch].sort(key=lambda x: x[0])

    return chain_residues


def pdb_code_from_filename(path: Path) -> Optional[str]:
    m = PDB_CODE_RE.search(path.name)
    if not m:
        return None
    return m.group(1).upper()


def write_chain_table(
    pdb_id: str,
    chain_id: str,
    residues: List[Tuple[int, str]],
    out_csv: Path,
):
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as g:
        w = csv.writer(g)
        w.writerow(["PDB_ID", "Chain", "Position", "3-letter", "1-letter", "ResidueNumber"])
        for pos, (resseq, res3) in enumerate(residues):
            one = AA3_TO_1.get(res3, "X")
            w.writerow([pdb_id, chain_id, pos, res3, one, resseq])


def build_pdb_index(pdb_folder: Path) -> Dict[str, Path]:
    """
    Scan pdb_folder for PDB-like files and build:
        pdbid (e.g. 4MSV) -> Path
    If multiple files share the same code, last one wins.
    """
    idx: Dict[str, Path] = {}
    for root, _, fs in os.walk(pdb_folder):
        for name in fs:
            lname = name.lower()
            if not (lname.endswith(".pdb") or lname.endswith(".pdb1") or
                    lname.endswith(".pdb.gz") or lname.endswith(".pdb1.gz")):
                continue
            p = Path(root) / name
            code = pdb_code_from_filename(p)
            if code:
                idx[code] = p
    return idx


def worker(pc: str, pdb_index: Dict[str, Path], outdir: Path, overwrite: bool):
    """
    pc = PDB_CHAIN like 4MSV_A
    """
    try:
        pdbid, chain = pc.split("_", 1)
    except ValueError:
        return ("bad_pc", pc)

    path = pdb_index.get(pdbid)
    if not path:
        return ("missing_pdb", pc)

    out_csv = outdir / f"{pc}.csv"
    if out_csv.exists() and not overwrite:
        return ("skip_existing", pc)

    chain_map = parse_pdb_residues(path)
    if chain not in chain_map:
        return ("missing_chain", pc)

    write_chain_table(pdbid, chain, chain_map[chain], out_csv)
    return ("ok", pc)


def main():
    ap = argparse.ArgumentParser(
        description="Build residue tables for PDB chains from a BLAST table + real PDB files, using TRUE PDB residue numbers."
    )
    ap.add_argument(
        "-t", "--tsv",
        required=True,
        help="BLAST table (tsv/csv) with header (needs sacc/sseqid to identify PDB chains)",
    )
    ap.add_argument(
        "-p", "--pdb-folder",
        required=True,
        help="Folder with PDB/bioassembly files (.pdb/.pdb1/.gz)",
    )
    ap.add_argument(
        "-o", "--outdir",
        default="pdb_residue_tables_from_pdb",
        help="Output folder (one CSV per chain)",
    )
    ap.add_argument(
        "--jobs",
        type=int,
        default=16,
        help="Parallel workers",
    )
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing chain CSVs",
    )
    args = ap.parse_args()

    tsv = Path(args.tsv)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    pdb_folder = Path(args.pdb_folder)

    pcs = parse_tsv_for_pdb_chains(tsv)
    if not pcs:
        print("No PDB chains detected from TSV (check sacc/sseqid columns).", file=sys.stderr)
        sys.exit(1)

    print(f"[INFO] chains_total_in_tsv={len(pcs)}")

    pdb_index = build_pdb_index(pdb_folder)
    print(f"[INFO] pdb_files_indexed={len(pdb_index)}")

    todo = sorted(pcs)
    ok = skip = missing_pdb = missing_chain = bad_pc = 0

    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = [ex.submit(worker, pc, pdb_index, outdir, args.overwrite) for pc in todo]
        for k, fut in enumerate(as_completed(futs), 1):
            status, pc = fut.result()
            if status == "ok":
                ok += 1
            elif status == "skip_existing":
                skip += 1
            elif status == "missing_pdb":
                missing_pdb += 1
            elif status == "missing_chain":
                missing_chain += 1
            elif status == "bad_pc":
                bad_pc += 1

            if k == 1 or k == len(todo) or (k % 200) == 0:
                print(f"[PROGRESS] {k}/{len(todo)} | ok={ok} skip={skip} "
                      f"missing_pdb={missing_pdb} missing_chain={missing_chain} bad_pc={bad_pc}")

    print(f"\nDone. ok={ok}  skip_existing={skip}  missing_pdb={missing_pdb}  "
          f"missing_chain={missing_chain}  bad_pc={bad_pc}")
    print(f"Output dir: {outdir}")


if __name__ == "__main__":
    main()
