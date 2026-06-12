"""Materialize the web-service projection tables (gene_uniprot,
gene_hgnc_alias, gene_omim) from genes.prefetch_data_json.

Freshly-built pipeline DBs (genome, ablation variants) carry only the
prefetch blob; the web service reads these flat tables. Idempotent — drops
and rebuilds all. Safe to run on a DB being read concurrently (ADD-only).

Run:
  python scripts/build_web_projections.py [--db results/affinage.db]
"""

from __future__ import annotations

import argparse
from pathlib import Path

from affinage.db import materialize_web_projections

REPO = Path(__file__).resolve().parents[1]
DEFAULT_DB = REPO / "results" / "affinage.db"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    args = ap.parse_args()

    summary = materialize_web_projections(args.db)
    print(f"Materialized web projections in {args.db}")
    for table, n in summary.items():
        print(f"  {table + ':':16} {n:,} rows")


if __name__ == "__main__":
    main()
