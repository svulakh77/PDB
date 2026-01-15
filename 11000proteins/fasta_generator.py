#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse, csv, os, re, subprocess, sys, tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

ACC_RE = re.compile(r'(?:sp|tr)\|([A-Z0-9]{6,10})\|', re.IGNORECASE)
PDB_SIMPLE_RE = re.compile(r"([0-9][A-Za-z0-9]{3})[_\.\-:]?([A-Za-z0-9])$")

def autodetect_delim(p: Path) -> str:
    with open(p, "r", newline="") as fh:
        first = fh.readline()
    if "\t" in first: return "\t"
    if "," in first:  return ","
    return "\t"

def to_pc_and_entry(sid: str):
    sid = sid.strip()
    if not sid: return None, None
    if "|" in sid:
        parts = sid.split("|")
        if len(parts) >= 3 and parts[0].lower() == "pdb":
            return f"{parts[1].upper()}_{parts[2]}", sid
    m = PDB_SIMPLE_RE.match(sid)
    if m:
        pdbid, chain = m.group(1).upper(), m.group(2)
        return f"{pdbid}_{chain}", f"pdb|{pdbid}|{chain}"
    return sid, sid

def read_fasta(path: Path):
    by_id, by_acc = {}, {}
    cur, buf = None, []
    with open(path, "r") as f:
        for ln in f:
            if ln.startswith(">"):
                if cur is not None:
                    seq = "".join(buf).replace(" ", "").replace("\n", "")
                    by_id[cur] = seq
                    m = ACC_RE.search(cur)
                    if m: by_acc[m.group(1).upper()] = seq
                cur = ln[1:].strip().split()[0]; buf = []
            else:
                buf.append(ln.strip())
    if cur is not None:
        seq = "".join(buf).replace(" ", "").replace("\n", "")
        by_id[cur] = seq
        m = ACC_RE.search(cur)
        if m: by_acc[m.group(1).upper()] = seq
    for hid, seq in list(by_id.items()):
        if re.fullmatch(r"[A-Z0-9]{6,10}", hid):
            by_acc[hid.upper()] = seq
    return by_id, by_acc

def get_qseq(qid: str, by_id, by_acc):
    if qid in by_id: return by_id[qid]
    m = ACC_RE.search(qid)
    if m:
        acc = m.group(1).upper()
        if acc in by_acc: return by_acc[acc]
        if acc in by_id:  return by_id[acc]
    q = qid.upper()
    return by_acc.get(q) or by_id.get(q)

def parse_fasta_to_dict(text: str):
    d, cur, buf = {}, None, []
    for ln in text.splitlines():
        if ln.startswith(">"):
            if cur is not None:
                d[cur] = "".join(buf).replace(" ", "")
            cur = ln[1:].strip().split()[0]
            buf = []
        else:
            buf.append(ln.strip())
    if cur is not None:
        d[cur] = "".join(buf).replace(" ", "")
    return d

def batch_fetch_subjects(entries, db: str):
    """Return dict mapping both 'pdb|ID|CHAIN' and 'ID_CHAIN' → sequence."""
    if not entries: return {}
    import tempfile
    tmpdir = Path(tempfile.mkdtemp(prefix="batch_pdbaa_"))
    batch_file = tmpdir / "subject_entries.txt"
    with open(batch_file, "w") as f:
        for e in sorted(entries):
            if "|" in e: f.write(e + "\n")
            else:
                pc, ent = to_pc_and_entry(e)
                f.write(ent + "\n")
    res = subprocess.run(
        ["blastdbcmd","-db",db,"-dbtype","prot","-entry_batch",str(batch_file),"-target_only"],
        capture_output=True, text=True
    )
    if res.returncode != 0:
        sys.stderr.write("[ERROR] batch blastdbcmd failed:\n" + res.stdout + "\n" + res.stderr + "\n")
        return {}
    raw = parse_fasta_to_dict(res.stdout)
    cache = {}
    for key, seq in raw.items():
        cache[key] = seq
        pc, _ = to_pc_and_entry(key)
        if pc: cache[pc] = seq
    return cache

def main():
    ap = argparse.ArgumentParser(description="Fill ONLY missing (PDB_CHAIN, qseqid) combined FASTAs, fast & parallel.")
    ap.add_argument("-t","--tsv", required=True, help="BLAST TSV/CSV with header")
    ap.add_argument("-q","--queries", required=True, help="queries.faa")
    ap.add_argument("-o","--outdir", required=True, help="output folder (existing files are kept)")
    ap.add_argument("--db", default="pdbaa")
    ap.add_argument("--jobs", type=int, default=48)
    ap.add_argument("--max", type=int, default=0, help="limit number of TSV rows considered (debug)")
    ap.add_argument("--pdb", help="optional: only process this PDB id (e.g., 2J0M)")
    ap.add_argument("--qid", help="optional: only process this qseqid")
    ap.add_argument("--overwrite", action="store_true", help="rebuild even if file exists")
    args = ap.parse_args()

    tsv = Path(args.tsv)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    by_id, by_acc = read_fasta(Path(args.queries))

    delim = autodetect_delim(tsv)
    with open(tsv, newline="") as f:
        r = csv.reader(f, delimiter=delim)
        header = next(r)
        n2i = {h.strip(): i for i, h in enumerate(header)}
        iq = n2i.get("qseqid", 0)
        isacc = n2i.get("sacc", 13) if len(header) > 13 else None
        isseq = n2i.get("sseqid", 1)

        # Build the TODO list from the filesystem: only pairs that don't exist yet
        pairs = []
        subjects_needed = set()
        seen_pairs = set()  # keep only unique (pc, qid)
        for i, row in enumerate(r, 1):
            if args.max and i > args.max: break
            qid = (row[iq] if iq is not None and iq < len(row) else "").strip()
            sid = ""
            if isacc is not None and isacc < len(row): sid = row[isacc].strip()
            if not sid and isseq is not None and isseq < len(row): sid = row[isseq].strip()
            if not qid or not sid: 
                continue
            pc, entry = to_pc_and_entry(sid)
            if not pc or not entry:
                continue
            if args.pdb and pc.split("_",1)[0].upper() != args.pdb.upper():
                continue
            if args.qid and qid != args.qid:
                continue

            key = (pc, qid)
            if key in seen_pairs:  # unique per pair
                continue
            seen_pairs.add(key)

            out_path = outdir / f"{pc}_{qid}_combined.fasta"
            if (not args.overwrite) and out_path.exists() and out_path.stat().st_size > 0:
                continue  # already have it on disk → skip

            pairs.append((qid, pc, entry, out_path))
            subjects_needed.add(entry)

    sys.stderr.write(f"[INFO] Unique pairs to check: {len(seen_pairs)}\n")
    sys.stderr.write(f"[INFO] Missing pairs to write now: {len(pairs)}\n")

    # Batch-fetch subjects once
    subj_cache = batch_fetch_subjects(subjects_needed, args.db)

    def write_one(qid, pc, entry, out_path: Path):
        # if another worker finished just before us, skip
        if (not args.overwrite) and out_path.exists() and out_path.stat().st_size > 0:
            return "skip_exist", qid, pc

        qseq = get_qseq(qid, by_id, by_acc)
        if not qseq:
            return "missing_query", qid, pc

        sseq = subj_cache.get(entry) or subj_cache.get(pc)
        if not sseq:
            # last-resort single fetch
            try:
                res = subprocess.run(
                    ["blastdbcmd","-db",args.db,"-dbtype","prot","-entry",entry,"-target_only"],
                    capture_output=True, text=True, check=True
                )
                lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
                if not lines: return "missing_subject", qid, pc
                
                if lines[0].startswith(">"):
                    sseq = "".join(lines[1:]).replace(" ", "")
                else:
                    sseq = "".join(lines).replace(" ", "")

            except subprocess.CalledProcessError:
                return "missing_subject", qid, pc

        # atomic write
        fd, tmp = tempfile.mkstemp(prefix=out_path.name + ".", suffix=".tmp", dir=str(outdir))
        os.close(fd)
        try:
            with open(tmp, "w") as out:
                out.write(f">query|{qid}\n")
                for j in range(0, len(qseq), 60):
                    out.write(qseq[j:j+60] + "\n")
                out.write(f">subject|{pc}\n")
                for j in range(0, len(sseq), 60):
                    out.write(sseq[j:j+60] + "\n")
            os.replace(tmp, out_path)
            return "ok", qid, pc
        finally:
            try: os.remove(tmp)
            except OSError: pass

    ok = miss_q = miss_s = skip_exist = 0
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = [ex.submit(write_one, *p) for p in pairs]
        for k, (status, qid, pc) in enumerate((f.result() for f in as_completed(futs)), 1):
            if k % 500 == 0:
                print(f"[PROGRESS] {k}/{len(pairs)}", flush=True)
            if status == "ok": ok += 1
            elif status == "skip_exist": skip_exist += 1
            elif status == "missing_query": miss_q += 1
            elif status == "missing_subject": miss_s += 1

    print(f"Done. wrote={ok} skip_exist={skip_exist} missing_query={miss_q} missing_subject={miss_s}")
    if ok == 0 and len(pairs) == 0:
        print("Nothing to write: all unique (PDB_CHAIN, qseqid) pairs already exist on disk.")

if __name__ == "__main__":
    main()


