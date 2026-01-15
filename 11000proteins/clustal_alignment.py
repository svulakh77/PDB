#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os, re, sys, shutil, tempfile, subprocess
from pathlib import Path
from typing import List, Tuple, Dict
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# ========= CONFIG =========
IN_DIR  = "/Users/Sheva/PDB/11000proteins/combined_fastas"
OUT_DIR = "/Users/Sheva/PDB/11000proteins/alignments_fasta"
LOG_TSV = "/Users/Sheva/PDB/11000proteins/clustalo_batch_log.tsv"

# If clustalo is on your PATH in clustal_env, leave ""; otherwise set full path.
CLUSTALO = ""   # e.g., "/opt/anaconda3/envs/clustal_env/bin/clustalo"
MAFFT    = ""   # optional fallback; "" means “use if found”, "DISABLE" to turn off

THREADS   = 4
OVERWRITE = False          # resume-safe: skip files already aligned
IS_PROTEIN = True
FA_EXTS = {".fasta", ".fa", ".faa"}
RESTORED_LABEL_MAX = 40
GLOB_FILTER = ""           # set e.g. "2J0M_" to align just those files
# =========================

SAFE_CH = re.compile(r"[^A-Za-z0-9_]")
# widen the acceptable alphabets a bit; allow *, ?, and J/U/O in proteins
AA_ALLOWED = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZJUO\-\*\?]+$", re.IGNORECASE)
NT_ALLOWED = re.compile(r"^[ACGTURYSWKMBDHVN\-\.\*]+$", re.IGNORECASE)

def which_or_given(name_or_path: str) -> str:
    if name_or_path:
        return name_or_path if os.path.isfile(name_or_path) or shutil.which(name_or_path) else ""
    return shutil.which(name_or_path) if name_or_path else shutil.which(name_or_path or "")
def autodetect(binary_name: str, preferred: str) -> str:
    # prefer explicit path; else try PATH; else try the common conda env location if running inside conda
    if preferred:
        return preferred if shutil.which(preferred) or os.path.isfile(preferred) else ""
    p = shutil.which(binary_name)
    if p: return p
    # last-chance: try conda env path from sys.executable
    conda_bin = Path(sys.executable).parent / binary_name
    if conda_bin.exists():
        return str(conda_bin)
    return ""

def list_fastas(root: str) -> List[Path]:
    base = Path(root)
    files = [p for p in base.iterdir() if p.is_file() and p.suffix.lower() in FA_EXTS]
    if GLOB_FILTER:
        k = GLOB_FILTER.lower()
        files = [p for p in files if k in p.name.lower()]
    return files

def read_records(path: Path) -> List[SeqRecord]:
    try:
        return list(SeqIO.parse(str(path), "fasta"))
    except Exception:
        return []

def sanitize_ids(records: List[SeqRecord]) -> Tuple[List[SeqRecord], Dict[str, str]]:
    used = {}
    san2pretty, out = {}, []
    for idx, rec in enumerate(records):
        raw = (rec.id or "").strip() or (rec.description or "").strip().split()[0] or f"seq{idx+1}"
        tok = SAFE_CH.sub("_", raw.split()[0])[:24]
        tok = tok.encode("ascii", "ignore").decode() or f"seq{idx+1}"
        base = tok
        k = 1
        while tok in used:
            k += 1
            tok = (base[:22] + f"_{k}")[:24]
        used[tok] = True

        pretty = (rec.description or rec.id or tok)
        pretty = re.sub(r"\s+", " ", pretty).encode("ascii","ignore").decode()
        if len(pretty) > RESTORED_LABEL_MAX:
            pretty = pretty[:RESTORED_LABEL_MAX-1] + "…"

        san2pretty[tok] = pretty

        newrec = rec[:]
        newrec.id = tok; newrec.name = tok; newrec.description = tok
        out.append(newrec)
    return out, san2pretty

def clean_sequences(records: List[SeqRecord]) -> List[SeqRecord]:
    good = []
    for r in records:
        seq = str(r.seq).upper().replace(".", "-").replace("~", "-")
        if IS_PROTEIN:
            if not AA_ALLOWED.match(seq): 
                continue
        else:
            if not NT_ALLOWED.match(seq):
                continue
        if len(seq.replace("-", "")) < 1:
            continue
        r.seq = type(r.seq)(seq)
        good.append(r)
    return good

def run_cmd(cmd: list) -> Tuple[bool, str, str]:
    try:
        p = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return True, (p.stdout.decode() or ""), (p.stderr.decode() or "")
    except subprocess.CalledProcessError as e:
        return False, (e.stdout.decode() or ""), (e.stderr.decode() or "")
    except FileNotFoundError as e:
        return False, "", str(e)

def run_clustalo(bin_path: str, in_fa: Path, out_aln: Path) -> Tuple[bool, str]:
    base = [bin_path, "-i", str(in_fa), "-o", str(out_aln),
            "--outfmt=clu", "--output-order=input-order", "--wrap=80"]
    if OVERWRITE: base.append("--force")
    if IS_PROTEIN: base.append("--seqtype=Protein")

    # try with threads if requested
    cmd = list(base)
    if THREADS and THREADS > 1:
        cmd += [f"--threads={THREADS}"]

    ok, out, err = run_cmd(cmd)
    msg = (err or out)[:1000]

    # if OpenMP not supported, retry without --threads
    if (not ok) and ("without OpenMP support" in msg or "Cannot change number of threads" in msg):
        cmd = list(base)  # drop the threads flag
        ok, out, err = run_cmd(cmd)
        msg = (err or out)[:1000]

    return ok, msg

def run_mafft(bin_path: str, in_fa: Path, out_aln: Path) -> Tuple[bool, str]:
    cmd = [bin_path, "--auto", "--thread", str(THREADS), str(in_fa)]
    ok, out, err = run_cmd(cmd)
    if ok:
        with open(out_aln, "wb") as f: f.write(out.encode())
    return ok, (err or out)[:1000]

def restore_labels_in_clustal(aln_path: Path, san2pretty: Dict[str, str]) -> None:
    lines = aln_path.read_text(errors="ignore").splitlines()
    out_lines = []
    for ln in lines:
        if not ln.strip() or ln.startswith("CLUSTAL"):
            out_lines.append(ln); continue
        m = re.match(r"(\S+)(\s+)([A-Za-z\-\.\*]+.*)$", ln)
        if m:
            name, spaces, rest = m.groups()
            new_name = san2pretty.get(name, name).replace("\t", " ").strip()
            if len(new_name) < len(name):
                new_name = new_name + " " * (len(name) - len(new_name))
            out_lines.append(new_name + spaces + rest)
        else:
            out_lines.append(ln)
    aln_path.write_text("\n".join(out_lines))

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    files = list_fastas(IN_DIR)
    print(f"📂 Found {len(files)} FASTA files in {IN_DIR}" + (f" (filter='{GLOB_FILTER}')" if GLOB_FILTER else ""))

    clo = autodetect("clustalo", CLUSTALO)
    maf = autodetect("mafft", MAFFT) if MAFFT != "DISABLE" else ""
    if not clo:
        print("FATAL: clustalo binary not found. Activate your env or set CLUSTALO to a full path.")
        sys.exit(2)
    if maf:
        print(f"Using clustalo: {clo}\nUsing mafft:    {maf} (fallback)")
    else:
        print(f"Using clustalo: {clo}\nMAFFT fallback: disabled (not found)")

    rows = []
    ok = skipped = failed = 0

    with tempfile.TemporaryDirectory() as tmpd:
        tmpd = Path(tmpd)
        for i, src in enumerate(sorted(files, key=lambda p: p.name), start=1):
            dst = Path(OUT_DIR) / (src.stem + ".aln")

            # Read & sanity
            recs = read_records(src)
            if len(recs) < 2:
                rows.append({"file": src.name, "status": "skipped", "reason": f"{len(recs)} sequence(s)"})
                skipped += 1
                print(f"[skip] {src.name} — {len(recs)} sequence(s)")
                continue

            # Sanitize IDs & clean sequence alphabet
            san_recs, san2pretty = sanitize_ids(recs)
            san_recs = clean_sequences(san_recs)
            if len(san_recs) < 2:
                rows.append({"file": src.name, "status": "skipped", "reason": "after filtering: <2 sequences"})
                skipped += 1
                print(f"[skip] {src.name} — after filtering: <2 sequences")
                continue

            tmp_fa = tmpd / (src.stem + ".san.fasta")
            SeqIO.write(san_recs, str(tmp_fa), "fasta")

            # Run clustalo
            ok1, msg1 = run_clustalo(clo, tmp_fa, dst)
            if ok1 and dst.exists():
                try: restore_labels_in_clustal(dst, san2pretty)
                except Exception: pass
                rows.append({"file": src.name, "status": "aligned", "reason": f"→ {dst.name}"})
                ok += 1
                if i % 20 == 0 or GLOB_FILTER: print(f"[ok]   {src.name} → {dst.name}")
                continue

            # Fallback to MAFFT if available
            if maf:
                ok2, msg2 = run_mafft(maf, tmp_fa, dst)
                if ok2 and dst.exists():
                    try: restore_labels_in_clustal(dst, san2pretty)
                    except Exception: pass
                    rows.append({"file": src.name, "status": "aligned_mafft", "reason": "fallback"})
                    ok += 1
                    if i % 20 == 0 or GLOB_FILTER: print(f"[ok-M] {src.name} → {dst.name}")
                    continue
                else:
                    rows.append({"file": src.name, "status": "failed", "reason": f"clustalo: {msg1} | mafft: {msg2}"})
                    failed += 1
                    print(f"[FAIL] {src.name} — {msg1.splitlines()[-1] if msg1 else msg2.splitlines()[-1] if msg2 else 'unknown'}")
            else:
                rows.append({"file": src.name, "status": "failed", "reason": f"clustalo: {msg1}"})
                failed += 1
                print(f"[FAIL] {src.name} — {msg1.splitlines()[-1] if msg1 else 'unknown'}")

    pd.DataFrame(rows, columns=["file","status","reason"]).to_csv(LOG_TSV, sep="\t", index=False)

    print("\n======= BATCH ALIGN (hardened v2) =======")
    print(f"Inputs:   {len(files)}")
    print(f"Aligned:  {ok}")
    print(f"Skipped:  {skipped}")
    print(f"Failed:   {failed}")
    print(f"Output →  {OUT_DIR}")
    print(f"Log    →  {LOG_TSV}")

if __name__ == "__main__":
    main()
