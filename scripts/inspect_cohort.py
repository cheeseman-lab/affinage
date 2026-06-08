"""Summarize the precision layer's effect across a cohort — one row per gene:
input / dropped-catalog / dropped-plant / kept / catalog-fraction before→after.

    python scripts/inspect_cohort.py --flagged       # the audit-flagged genes
    python scripts/inspect_cohort.py --file genes.txt --csv results/cohort_precision.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path

from affinage.corpus_filter import (
    build_catalog_denylist,
    catalog_fraction,
    drop_catalog_papers,
    drop_nonhuman_collisions,
    papers_from_db,
)
from affinage.db import DB_PATH

DENYLIST_CACHE = Path(".cache/catalog_denylist.json")


def _denylist(db: Path) -> set[str]:
    if DENYLIST_CACHE.exists():
        return set(json.loads(DENYLIST_CACHE.read_text())["pmids"])
    return build_catalog_denylist(db)


def _flagged_genes(db: Path) -> list[str]:
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    genes = [r[0] for r in con.execute("SELECT gene FROM gene_audit_flag")]
    con.close()
    return genes


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--flagged", action="store_true")
    ap.add_argument("--file", type=Path)
    ap.add_argument("--csv", type=Path)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    args = ap.parse_args()

    genes: list[str] = []
    if args.flagged:
        genes += _flagged_genes(args.db)
    if args.file:
        genes += [x.strip() for x in args.file.read_text().splitlines() if x.strip()]
    if not genes:
        ap.error("use --flagged and/or --file")

    deny = _denylist(args.db)

    fh = open(args.csv, "w", newline="") if args.csv else sys.stdout
    try:
        out = csv.writer(fh)
        # Note: a "catalog_frac_after" column would be tautologically 0 — F1
        # removes every denylist PMID — so we report the removed fraction instead.
        out.writerow(
            [
                "gene",
                "input",
                "dropped_catalog",
                "dropped_plant",
                "kept",
                "catalog_frac_before",
                "removed_frac",
            ]
        )
        for gene in genes:
            papers = papers_from_db(gene, args.db)
            before = catalog_fraction(papers, deny)
            kept, dcat = drop_catalog_papers(papers, deny)
            kept, dplant = drop_nonhuman_collisions(kept)
            removed = (len(dcat) + len(dplant)) / len(papers) if papers else 0.0
            out.writerow(
                [
                    gene,
                    len(papers),
                    len(dcat),
                    len(dplant),
                    len(kept),
                    f"{before:.3f}",
                    f"{removed:.3f}",
                ]
            )
    finally:
        if fh is not sys.stdout:
            fh.close()


if __name__ == "__main__":
    main()
