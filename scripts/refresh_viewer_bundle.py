#!/usr/bin/env python3
"""
Refresh the viewer bundle (prefetch_data_json) for genes in the database
WITHOUT re-running any LLM step.

The viewer bundle is completely decoupled from Stage 1 / Stage 2 — it is
never shown to the LLM. Adding a new field (AlphaFold domain, JAX link,
new HPA column, etc.) only requires running this script; the existing
timeline and narrative are preserved unchanged.

Usage:
    python scripts/refresh_viewer_bundle.py                      # all genes
    python scripts/refresh_viewer_bundle.py --genes CDCA3,KRAS   # subset
    python scripts/refresh_viewer_bundle.py --dry-run            # show plan
    python scripts/refresh_viewer_bundle.py --force              # bypass run cache
"""

from __future__ import annotations

import argparse
import json
import logging
import sqlite3
import sys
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

from affinage.db import DB_PATH, init_db
from affinage.prefetch import fetch_viewer_bundle


def _list_genes(db_path: Path) -> list[str]:
    with sqlite3.connect(db_path) as conn:
        rows = conn.execute("SELECT gene FROM genes ORDER BY gene").fetchall()
    return [r[0] for r in rows]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Refresh viewer bundle (prefetch_data_json) without re-running LLMs"
    )
    parser.add_argument(
        "--genes",
        default="",
        help="Comma-separated gene symbols (default: all genes in DB)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the plan without writing to the DB",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Reserved — clearing the on-disk cache is still a manual step "
             "(delete .cache/genes/{GENE}.json or .cache/alphafold/*.json)",
    )
    parser.add_argument(
        "--db",
        type=Path,
        default=DB_PATH,
        help=f"Path to affinage.db (default: {DB_PATH})",
    )
    args = parser.parse_args()

    if not args.db.exists():
        print(f"No database at {args.db} — nothing to refresh.")
        sys.exit(1)

    init_db(args.db)

    if args.genes:
        genes = [g.strip().upper() for g in args.genes.split(",") if g.strip()]
    else:
        genes = _list_genes(args.db)

    if not genes:
        print("No genes to refresh.")
        return

    print(f"Refreshing viewer bundle for {len(genes)} gene(s): {', '.join(genes)}")
    if args.dry_run:
        print("[dry-run] Would execute for each gene:")
        print(f"  UPDATE genes SET prefetch_data_json = <bundle> WHERE gene = <gene>")
        return

    updated: list[str] = []
    failed: list[tuple[str, str]] = []
    with sqlite3.connect(args.db) as conn:
        for i, gene in enumerate(genes, 1):
            try:
                bundle = fetch_viewer_bundle(gene)
                conn.execute(
                    "UPDATE genes SET prefetch_data_json = ? WHERE gene = ?",
                    (json.dumps(bundle), gene),
                )
                conn.commit()
                updated.append(gene)
                n_dom = len(bundle.get("alphafold", {}).get("domains", []))
                has_seq = bool(bundle.get("sequence", {}).get("accession"))
                print(
                    f"  [{i}/{len(genes)}] {gene}: bundle refreshed "
                    f"(AlphaFold domains: {n_dom}, sequence: {'yes' if has_seq else 'no'})"
                )
            except Exception as e:
                failed.append((gene, str(e)))
                print(f"  [{i}/{len(genes)}] {gene}: FAILED — {e}")

    print(f"\nDone. Refreshed {len(updated)}/{len(genes)} genes.")
    if failed:
        print(f"Failed: {', '.join(g for g, _ in failed)}")


if __name__ == "__main__":
    main()
