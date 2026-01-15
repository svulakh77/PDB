#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse, csv, gzip, io, os, re, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.request import urlopen, Request
from urllib.error import HTTPError, URLError

PDB_CODE_RE = re.compile(r"^([0-9][A-Za-z0-9]{3})")

def sniff_pdb_col(header):
    """Pick a column name that likely holds '1ABC_X' or '1ABC'."""
    candidates = [c for c in header if "pdb" in c.lower()]
    if candidates:
        # prefer exact keys
        for k in ("pdb_id", "pdb", "pdb tag", "pdbtag"):
            for c in header:
                if c.lower().strip() == k:
                    return c
        return candidates[0]
    # fallback: look for columns with values like 1ABC_X
    return header[0]

def extract_code(val):
    """Return 4-char PDB code from '1ABC_X' / '1ABC' / '1abc_A' strings."""
    if not isinstance(val, str):
        val = str(val)
    val = val.strip()
    # typical: '1ABC_X'
    if "_" in val:
        val = val.split("_", 1)[0]
    m = PDB_CODE_RE.match(val)
    return m.group(1).lower() if m else None

def fetch_url(url, timeout=30):
    try:
        req = Request(url, headers={"User-Agent": "pdb1-fetcher/1.0"})
        with urlopen(req, timeout=timeout) as r:
            data = r.read()
            return data
    except (HTTPError, URLError) as e:
        return None

def is_html(data: bytes) -> bool:
    head = data[:200].lower()
    return b"<html" in head or b"<!doctype html" in head

def write_bytes(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(data)

def try_download_one(code: str, outdir: Path, force: bool=False, sleep_between: float=0.0):
    """
    Download code.pdb1.gz → save as *.pdb1.gz
    If gz not found, try code.pdb1 → save as *.pdb1
    Returns (status, note) where status in {"ok","skip","miss","error"}
    """
    gz_path  = outdir / f"{code}.pdb1.gz"
    raw_path = outdir / f"{code}.pdb1"

    if not force and (gz_path.exists() or raw_path.exists()):
        return "skip", "exists"

    # try gz first
    url_gz = f"https://files.rcsb.org/download/{code.upper()}.pdb1.gz"
    data = fetch_url(url_gz)
    if data and not is_html(data):
        # quick integrity check: gunzip header (1F 8B)
        if data[:2] == b"\x1f\x8b":
            write_bytes(gz_path, data)
            if sleep_between: time.sleep(sleep_between)
            return "ok", "gz"
        # some servers may recompress-on-the-fly; still accept if it looks like PDB
        try:
            txt = gzip.decompress(data).decode("utf-8", errors="ignore")
            if "ATOM" in txt or "HETATM" in txt:
                write_bytes(gz_path, data)
                if sleep_between: time.sleep(sleep_between)
                return "ok", "gz"
        except Exception:
            pass

    # try raw .pdb1
    url_raw = f"https://files.rcsb.org/download/{code.upper()}.pdb1"
    data = fetch_url(url_raw)
    if data and not is_html(data):
        txt = data.decode("utf-8", errors="ignore")
        # minimal sanity
        if "ATOM" in txt or "HETATM" in txt:
            write_bytes(raw_path, data)
            if sleep_between: time.sleep(sleep_between)
            return "ok", "raw"

    return "miss", "not found"

def read_codes_from_csv(csv_path: Path):
    codes = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        header = reader.fieldnames or []
        col = sniff_pdb_col(header)
        for row in reader:
            val = row.get(col, "")
            code = extract_code(val)
            if code:
                codes.append(code)
    return sorted(set(codes))

def main():
    ap = argparse.ArgumentParser(description="Fetch RCSB biological assembly #1 in PDB format (*.pdb1[.gz]) for a list of PDBs from a CSV.")
    ap.add_argument("-i", "--input_csv", required=True, help="CSV with a PDB column (e.g., 'pdb_id' containing tags like 1ABC_A).")
    ap.add_argument("-o", "--outdir", required=True, help="Output directory for downloaded *.pdb1 / *.pdb1.gz files.")
    ap.add_argument("--jobs", type=int, default=12, help="Parallel downloads (default: 12).")
    ap.add_argument("--force", action="store_true", help="Re-download even if file exists.")
    ap.add_argument("--sleep", type=float, default=0.0, help="Sleep seconds between successful downloads (per worker).")
    args = ap.parse_args()

    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    csv_path = Path(args.input_csv)

    codes = read_codes_from_csv(csv_path)
    if not codes:
        print("No PDB codes found in CSV. Check the column names/values.")
        sys.exit(1)

    print(f"[INFO] Unique PDB codes: {len(codes)}")
    ok = skip = miss = err = 0
    futures = []
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        for code in codes:
            futures.append(ex.submit(try_download_one, code, outdir, args.force, args.sleep))
        for i, fut in enumerate(as_completed(futures), 1):
            status, note = fut.result()
            if status == "ok": ok += 1
            elif status == "skip": skip += 1
            elif status == "miss": miss += 1
            else: err += 1
            if i % 100 == 0 or i == len(futures):
                print(f"[PROGRESS] {i}/{len(futures)} (ok={ok}, skip={skip}, miss={miss}, err={err})", flush=True)

    print("\n==== SUMMARY ====")
    print(f"ok:   {ok}")
    print(f"skip: {skip}")
    print(f"miss: {miss}")
    print(f"err:  {err}")
    print(f"Out → {outdir}")

if __name__ == "__main__":
    main()
