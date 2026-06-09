#!/usr/bin/env python3
"""Genome-wide orchestrator.

Splits a gene list (default: genes.txt, 19,296 HGNC protein-coding) into
chunks under Anthropic's batch-request limit and sequentially invokes
scripts/run_batch.py per chunk. Fail-forward: a chunk that errors is logged
and skipped; the human can rerun it later from the written chunk file.

Usage:
    python scripts/run_genome_wide.py                    # default genes.txt, 9000/chunk
    python scripts/run_genome_wide.py --chunk-size 5000  # smaller chunks
    python scripts/run_genome_wide.py --file genes.txt --dry-run
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).parent.parent
DEFAULT_LIST = ROOT / "genes.txt"
CHUNK_DIR = ROOT / "results" / "genome_chunks"
LOG_DIR = ROOT / "results" / "genome_logs"


def read_genes(path: Path) -> list[str]:
    genes: list[str] = []
    with open(path) as f:
        for line in f:
            sym = line.split("#")[0].strip()
            if sym:
                genes.append(sym.upper())
    # Deduplicate while preserving order
    seen = set()
    uniq = []
    for g in genes:
        if g not in seen:
            seen.add(g)
            uniq.append(g)
    return uniq


def write_chunks(genes: list[str], chunk_size: int) -> list[Path]:
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    for i in range(0, len(genes), chunk_size):
        idx = i // chunk_size + 1
        chunk = genes[i : i + chunk_size]
        path = CHUNK_DIR / f"chunk_{idx:02d}.txt"
        path.write_text("\n".join(chunk) + "\n")
        paths.append(path)
    return paths


def run_chunk(
    chunk_path: Path,
    log_path: Path,
    incremental: bool = True,
    refresh_prefetch: bool = False,
) -> int:
    """Invoke run_batch.py --file <chunk>; stream output to log. Returns rc."""
    cmd = [sys.executable, str(ROOT / "scripts" / "run_batch.py"), "--file", str(chunk_path)]
    if incremental:
        cmd.append("--incremental")
    if refresh_prefetch:
        cmd.append("--refresh-prefetch")
    print(f"  CMD: {' '.join(cmd)}")
    print(f"  LOG: {log_path}")
    with open(log_path, "w") as logf:
        proc = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT, cwd=ROOT)
    return proc.returncode


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--file", type=Path, default=DEFAULT_LIST, help=f"Gene list (default: {DEFAULT_LIST})"
    )
    ap.add_argument(
        "--chunk-size",
        type=int,
        default=2000,
        help="Genes per chunk (default: 2000 — the safe operating point under "
        "Anthropic's 256 MB per-batch payload limit; 9000-gene chunks failed at "
        "~731 MB).",
    )
    ap.add_argument(
        "--refresh-prefetch",
        action="store_true",
        help="Re-fetch every gene's corpus through the current precision/alias filter "
        "(REQUIRED for a clean rerun — the default reuses the cached, pre-fix corpus).",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Write chunks + print plan; do not invoke run_batch.py",
    )
    ap.add_argument(
        "--start-at",
        type=int,
        default=1,
        help="Resume from chunk N (1-indexed). Earlier chunks are skipped.",
    )
    ap.add_argument(
        "--no-incremental",
        action="store_true",
        help="Disable per-chunk --incremental (skip-if-no-new-PMIDs).",
    )
    args = ap.parse_args()

    if not args.file.exists():
        sys.exit(f"Gene list not found: {args.file}")

    genes = read_genes(args.file)
    chunks = write_chunks(genes, args.chunk_size)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    print("Genome-wide run")
    print(f"  source list: {args.file} ({len(genes)} unique genes)")
    print(f"  chunk size:  {args.chunk_size}")
    print(f"  chunks:      {len(chunks)} -> {CHUNK_DIR}")
    for p in chunks:
        n = sum(1 for _ in open(p))
        print(f"    {p.name}: {n} genes")

    if args.dry_run:
        print("\n--dry-run set; not invoking run_batch.py. Exiting.")
        return

    ts0 = time.time()
    failures: list[tuple[Path, int]] = []
    for idx, chunk in enumerate(chunks, 1):
        if idx < args.start_at:
            print(f"\n[skip] chunk {idx}/{len(chunks)} ({chunk.name}) — before --start-at")
            continue
        stamp = datetime.now().strftime("%Y-%m-%dT%H%M%S")
        log_path = LOG_DIR / f"{chunk.stem}_{stamp}.log"
        print(f"\n{'=' * 60}")
        print(f"[{idx}/{len(chunks)}] {chunk.name} starting at {stamp}")
        t0 = time.time()
        try:
            rc = run_chunk(
                chunk,
                log_path,
                incremental=not args.no_incremental,
                refresh_prefetch=args.refresh_prefetch,
            )
        except Exception as e:
            rc = -1
            print(f"  ERROR invoking run_batch.py: {e}")
        dt = time.time() - t0
        if rc == 0:
            print(f"  DONE rc=0  ({dt / 60:.1f} min)")
        else:
            print(f"  FAIL rc={rc}  ({dt / 60:.1f} min) — continuing")
            failures.append((chunk, rc))

    total = time.time() - ts0
    print(f"\n{'=' * 60}")
    print(f"Genome-wide chunks finished in {total / 3600:.2f}h")
    print(f"  chunks ok:     {len(chunks) - len(failures) - max(args.start_at - 1, 0)}")
    print(f"  chunks failed: {len(failures)}")

    # Pass 2 (R1∪R2∪R3 retry) is run separately via scripts/run_round2.py
    # after the genome-wide chunks finish; not invoked inline.

    if failures:
        print("  failed chunk files (rerun with run_batch.py --file <path>):")
        for chunk, rc in failures:
            print(f"    {chunk}  (rc={rc})")
        sys.exit(1)


if __name__ == "__main__":
    main()
