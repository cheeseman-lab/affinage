#!/usr/bin/env python3
"""Prefetch-only dry run — no LLM calls, measures per-gene latency.

Usage:
  python scripts/prefetch_dry_run.py --n 500          # random sample of 500 from genes.txt
  python scripts/prefetch_dry_run.py --n 500 --seed 42
  python scripts/prefetch_dry_run.py --genes CDC20 FAM221A  # specific genes
"""

from __future__ import annotations

import argparse
import logging
import random
import sys
import time
from pathlib import Path

_env_file = Path(__file__).parent.parent / ".env"
if _env_file.exists():
    from dotenv import load_dotenv
    load_dotenv(_env_file)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from affinage.batch import prefetch_all


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=500, help="Random sample size from genes.txt")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--genes", nargs="+", help="Explicit gene list (overrides --n)")
    ap.add_argument("--list", type=Path, default=Path("genes.txt"))
    args = ap.parse_args()

    if args.genes:
        genes = [g.upper() for g in args.genes]
    else:
        universe = [l.strip() for l in open(args.list) if l.strip()]
        rng = random.Random(args.seed)
        genes = rng.sample(universe, min(args.n, len(universe)))
        genes.sort()
    print(f"Prefetching {len(genes)} genes (first 10: {genes[:10]})")

    t0 = time.time()
    paths = prefetch_all(genes, source="pubmed")
    elapsed = time.time() - t0

    n_ok = len(paths)
    n_failed = len(genes) - n_ok
    rate = elapsed / max(n_ok, 1)
    print()
    print(f"{'='*60}")
    print(f"Prefetch summary")
    print(f"  Total time:       {elapsed:.1f}s ({elapsed/60:.1f} min)")
    print(f"  Succeeded:        {n_ok}/{len(genes)}")
    print(f"  Failed:           {n_failed}")
    print(f"  Per-gene average: {rate:.2f}s")
    print(f"  Projected 19,296: {rate*19296/3600:.1f}h")

    # Paper count distribution from the cached prep files
    import json as _json
    dist = {"0": 0, "1-4": 0, "5-19": 0, "20-99": 0, "100+": 0}
    for path in paths.values():
        d = _json.loads(path.read_text())
        n = d.get("n_papers", 0)
        if n == 0:
            dist["0"] += 1
        elif n < 5:
            dist["1-4"] += 1
        elif n < 20:
            dist["5-19"] += 1
        elif n < 100:
            dist["20-99"] += 1
        else:
            dist["100+"] += 1
    print(f"\nPaper-count distribution:")
    for bucket, count in dist.items():
        pct = 100 * count / max(n_ok, 1)
        print(f"  {bucket:>6} papers: {count:>4}  ({pct:4.1f}%)")


if __name__ == "__main__":
    main()
