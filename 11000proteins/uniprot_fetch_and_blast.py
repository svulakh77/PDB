#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse, pathlib, re, sys, time, json, subprocess, threading, random, os, shutil
from datetime import datetime
from typing import List, Set, Optional
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests

# ========= tiny helpers =========
def ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")

def looks_like_uniprot(acc: str) -> bool:
    acc = acc.strip().upper()
    if acc.startswith("UPI"): return True
    # classic 6-char or 10-char A0A... ; isoforms allowed (P12345-2)
    core = acc.split("-", 1)[0]
    return bool(re.fullmatch(r"[A-Z][0-9][A-Z0-9]{3}[0-9]", core) or re.fullmatch(r"[A-Z0-9]{10}", core))

def parse_fasta_accessions(lines: List[str]) -> Set[str]:
    found = set()
    for ln in lines:
        if not ln.startswith(">"): continue
        m = re.search(r"\|(UPI[^\|]+|[A-Z0-9]{6,10}(?:-\d+)?)\|", ln)
        if m: found.add(m.group(1).upper()); continue
        m2 = re.search(r"([A-Z][A-Z0-9]{5,12})", ln)
        if m2: found.add(m2.group(1).upper())
    return found

def fetch_single_direct(session: requests.Session, uid: str, timeout: int = 20, tries: int = 3) -> Optional[str]:
    """Fast, per-ID fetch: GET /uniprotkb/{acc}.fasta ; returns text or None."""
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
    conn_to, read_to = 5, min(timeout, 15)
    for k in range(tries):
        try:
            r = session.get(url, timeout=(conn_to, read_to))
            if r.status_code == 200 and r.text.startswith(">"):
                return r.text
        except requests.RequestException:
            pass
        time.sleep(0.25 + 0.25*k)
    return None

def count_fasta_headers(fp: pathlib.Path) -> int:
    n = 0
    if fp.exists():
        with fp.open() as f:
            for ln in f:
                if ln.startswith(">"): n += 1
    return n

def split_fasta(fasta_path: pathlib.Path, out_dir: pathlib.Path, chunk_size: int) -> List[pathlib.Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    chunks: List[pathlib.Path] = []
    if not fasta_path.exists() or chunk_size <= 0: return chunks
    idx, cur = 0, 0
    out = None
    with fasta_path.open() as fh:
        for ln in fh:
            if ln.startswith(">"):
                cur += 1
                if cur == 1:
                    idx += 1
                    out = (out_dir / f"chunk_{idx:04d}.fasta").open("w")
                    chunks.append(out.name and pathlib.Path(out.name))
                elif cur > chunk_size:
                    out.close()
                    cur = 1
                    idx += 1
                    out = (out_dir / f"chunk_{idx:04d}.fasta").open("w")
                    chunks.append(out.name and pathlib.Path(out.name))
            if out: out.write(ln)
    if out: out.close()
    return chunks

# ========= main =========
def main():
    ap = argparse.ArgumentParser(description="Fetch UniProt FASTA (resumable, parallel) and optionally BLAST vs pdbaa.")
    ap.add_argument("--workdir", required=True)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--ids-txt")
    src.add_argument("--ids-csv")
    ap.add_argument("--col", default="uniprot id", help="Column name if using --ids-csv")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--timeout", type=int, default=20)
    ap.add_argument("--max-fail-per-id", type=int, default=1)
    ap.add_argument("--sleep", type=float, default=0.15)
    ap.add_argument("--shuffle", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--heartbeat", type=int, default=20, help="Seconds between progress pings (0=off)")

    # BLAST (simple)
    ap.add_argument("--blast", action="store_true")
    ap.add_argument("--blast-db", default=str(pathlib.Path.home() / "ncbi/blastdb/pdbaa"),
                    help="Base path or alias (e.g., pdbaa).")
    ap.add_argument("--threads", type=int, default=2, help="Threads for blastp")
    ap.add_argument("--outfmt", default='6 qacc sacc pident length evalue bitscore qcovs qstart qend sstart send sseqid stitle')
    ap.add_argument("--chunk", type=int, default=0, help="Split queries.faa into chunks of N sequences (0=disable)")
    ap.add_argument("--blast-procs", type=int, default=2, help="Parallel processes if chunking")
    args = ap.parse_args()

    W = pathlib.Path(args.workdir).expanduser()
    W.mkdir(parents=True, exist_ok=True)

    # paths
    ids_txt = W / "uniprot_ids.txt"
    clean_txt = W / "uniprot_ids.clean.txt"
    reject_txt = W / "uniprot_ids.reject.txt"
    fasta = W / "queries.faa"
    missing_txt = W / "uniprot_ids.missing_after_fetch.txt"
    log_tsv = W / "fetch_log.tsv"
    manifest_json = W / "fetch_manifest.json"
    blast_out = W / "pdbaa_results.tsv"

    # logger
    log_lock = threading.Lock()
    def log_line(stage: str, msg: str):
        line = f"{ts()}\t{stage}\t{msg}"
        with log_lock:
            new_file = not log_tsv.exists()
            with log_tsv.open("a") as fp:
                if new_file:
                    fp.write("time\tstage\tmessage\n")
                fp.write(line + "\n")
        if args.verbose:
            print(line, flush=True)

    # 1) load IDs
    log_line("load", "Loading IDs…")
    if args.ids_txt:
        raw = [x.strip() for x in pathlib.Path(args.ids_txt).read_text().splitlines() if x.strip()]
    else:
        import pandas as pd
        df = pd.read_csv(args.ids_csv, dtype=str)
        if args.col not in df.columns:
            log_line("error", f"Column '{args.col}' not found")
            sys.exit(f"Column '{args.col}' not found")
        raw = [str(x).strip() for x in df[args.col].dropna().tolist() if str(x).strip()]
    raw = [s.upper() for s in raw]
    if args.shuffle:
        random.shuffle(raw)

    # 2) validate & dedupe
    seen = set()
    kept, rejected = [], []
    for s in raw:
        if s in seen: continue
        if looks_like_uniprot(s): kept.append(s); seen.add(s)
        else: rejected.append(s)
    ids_txt.write_text("\n".join(raw) + "\n")
    clean_txt.write_text("\n".join(kept) + "\n")
    reject_txt.write_text("\n".join(rejected) + ("\n" if rejected else ""))
    log_line("clean", f"Kept {len(kept)} / {len(raw)}; rejected {len(rejected)} → {reject_txt.name}")

    # 3) resume from queries.faa
    if not fasta.exists():
        fasta.touch()
    with fasta.open() as f:
        already = parse_fasta_accessions(f.readlines())
    log_line("resume", f"Found {len(already)} sequences already in {fasta.name}")

    remaining = [uid for uid in kept if uid not in already]
    log_line("fetch", f"{len(remaining)} remaining to fetch")

    # 4) heartbeat
    start_time = time.time()
    last_progress = {"t": time.time()}

    def _headers() -> int: return count_fasta_headers(fasta)
    stop_evt = threading.Event()
    def heartbeat():
        if args.heartbeat <= 0: return
        last = _headers()
        while not stop_evt.wait(args.heartbeat):
            cur = _headers()
            elapsed = int(time.time() - start_time)
            idle = int(time.time() - last_progress["t"])
            msg = f"progress headers={cur}/{len(kept)} elapsed={elapsed}s since_last={idle}s"
            if idle >= max(60, args.heartbeat*3):
                msg += "  [WARN: no new sequences recently]"
            log_line("heartbeat", msg)
            last = cur
    hb = threading.Thread(target=heartbeat, daemon=True); hb.start()

    # 5) fetch (parallel, per-ID)
    if remaining:
        fasta_lock = threading.Lock()
        missing_all: List[str] = []
        missing_lock = threading.Lock()

        def worker(ids_shard: List[str], idx: int):
            log_line("worker_start", f"worker={idx} n={len(ids_shard)}")
            s = requests.Session()
            s.headers.update({"User-Agent": "Sheva-UniProtFetcher/1.3"})
            done = 0
            for uid in ids_shard:
                ok = fetch_single_direct(s, uid, timeout=args.timeout, tries=3)
                if ok:
                    with fasta_lock:
                        with fasta.open("a") as out: out.write(ok)
                    done += 1
                    last_progress["t"] = time.time()
                    log_line("single", f"worker={idx} ok {uid} total={_headers()}/{len(kept)}")
                    time.sleep(args.sleep)
                else:
                    # retry policy compressed: try again quickly, then skip
                    ok = fetch_single_direct(s, uid, timeout=args.timeout, tries=max(1, args.max_fail_per_id))
                    if ok:
                        with fasta_lock:
                            with fasta.open("a") as out: out.write(ok)
                        done += 1
                        last_progress["t"] = time.time()
                        log_line("single", f"worker={idx} ok {uid} total={_headers()}/{len(kept)}")
                    else:
                        with missing_lock:
                            missing_all.append(uid)
                        log_line("single", f"worker={idx} SKIP {uid}")
            log_line("worker_done", f"worker={idx} wrote={done}")

        WN = max(1, int(args.workers))
        shards = [remaining[i::WN] for i in range(WN)]
        with ThreadPoolExecutor(max_workers=WN) as ex:
            futs = [ex.submit(worker, shard, i) for i, shard in enumerate(shards)]
            for fut in as_completed(futs):
                try:
                    fut.result()
                except Exception as e:
                    log_line("worker_error", f"{type(e).__name__}: {e}")

        # write quick missing set (first pass)
        if missing_all:
            missing_txt.write_text("\n".join(sorted(set(missing_all))) + "\n")
        else:
            missing_txt.write_text("")

    # 6) verify + manifest
    with fasta.open() as f:
        found = parse_fasta_accessions(f.readlines())
    final_missing = sorted(set(kept) - found)
    missing_txt.write_text("\n".join(final_missing) + ("\n" if final_missing else ""))
    log_line("verify", f"Found {len(found)} / {len(kept)}; missing {len(final_missing)} → {missing_txt.name}")

    # stop heartbeat
    stop_evt.set(); hb.join(timeout=1)

    manifest = {
        "workdir": str(W),
        "raw_count": len(raw),
        "kept_count": len(kept),
        "rejected_count": len(rejected),
        "found_in_fasta": len(found),
        "missing_after_fetch": len(final_missing),
        "outputs": {
            "queries.faa": str(fasta),
            "fetch_log.tsv": str(log_tsv),
            "uniprot_ids.txt": str(ids_txt),
            "uniprot_ids.clean.txt": str(clean_txt),
            "uniprot_ids.reject.txt": str(reject_txt),
            "uniprot_ids.missing_after_fetch.txt": str(missing_txt),
            "pdbaa_results.tsv": str(blast_out),
        },
        "timestamp": ts(),
        "settings": {
            "workers": args.workers,
            "timeout": args.timeout,
            "sleep": args.sleep,
            "shuffle": args.shuffle,
            "heartbeat": args.heartbeat,
        }
    }
    pathlib.Path(manifest_json).write_text(json.dumps(manifest, indent=2))

    # 7) BLAST (simple; optional)
    if args.blast:
        if shutil.which("blastp") is None:
            log_line("blast_error", "blastp not found in PATH")
            print("blastp not found in PATH", file=sys.stderr)
        else:
            if args.chunk > 0:
                qsplit = W / "qsplit"; qsplit.mkdir(exist_ok=True)
                parts = split_fasta(fasta, qsplit, args.chunk)
                log_line("blast", f"Split into {len(parts)} chunks of ~{args.chunk}")
                outdir = W / "blast_chunks"; outdir.mkdir(exist_ok=True)

                def run_chunk(p: pathlib.Path) -> pathlib.Path:
                    outp = outdir / (p.stem + ".tsv")
                    cmd = [
                        "blastp", "-db", args.blast_db,
                        "-query", str(p),
                        "-num_threads", str(args.threads),
                        "-max_target_seqs", "20",
                        "-evalue", "1e-5",
                        "-outfmt", args.outfmt,
                        "-out", str(outp),
                    ]
                    try:
                        subprocess.run(cmd, check=True)
                        log_line("blast_chunk", f"ok {p.name}")
                    except subprocess.CalledProcessError as e:
                        log_line("blast_chunk_error", f"{p.name}: {e}")
                    return outp

                with ThreadPoolExecutor(max_workers=max(1, args.blast_procs)) as ex:
                    futs = [ex.submit(run_chunk, p) for p in parts]
                    for fut in as_completed(futs): fut.result()

                with blast_out.open("w") as OUT:
                    for tsv in sorted((W/"blast_chunks").glob("*.tsv")):
                        with tsv.open() as f:
                            for ln in f: OUT.write(ln)
                log_line("blast", f"merged → {blast_out.name}")
            else:
                cmd = [
                    "blastp", "-db", args.blast_db,
                    "-query", str(fasta),
                    "-num_threads", str(args.threads),
                    "-max_target_seqs", "20",
                    "-evalue", "1e-5",
                    "-outfmt", args.outfmt,
                    "-out", str(blast_out),
                ]
                log_line("blast", " ".join(cmd))
                try:
                    subprocess.run(cmd, check=True)
                    log_line("blast", f"done → {blast_out.name}")
                except subprocess.CalledProcessError as e:
                    log_line("blast_error", f"{e}")

    print("\nAll done ✅")
    print(f" • Log:      {log_tsv}")
    print(f" • FASTA:    {fasta}")
    if args.blast:
        print(f" • BLAST:    {blast_out}")

if __name__ == "__main__":
    main()
