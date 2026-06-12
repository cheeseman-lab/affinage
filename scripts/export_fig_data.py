"""Export per-gene data and aggregates from results/affinage.db to CSV.

Decouples the slow DB reads (LENGTH() scans on the 2 GB SQLite, table
walks for discoveries / terms) from fast figure rendering. Run once
after a DB refresh; `make_paper_figs.py` then reads the CSVs and
re-plots in seconds.

Outputs (under paper/.figdata/):
- gene_lengths.csv    — one row per HGNC gene; columns: gene,
  n_discoveries, uniprot_len, uniprot_text, affinage_len, affinage_text.
  Drives Fig 1 (length distribution) and Fig 2 (concordance crosstab).
- discovery_years.csv — one row per Stage-1 discovery with a year;
  columns: gene, year. Drives Supplementary Fig S1 (recency).
- top_activities.csv  — pre-aggregated top molecular_activity terms;
  columns: term_label, n_genes. Drives Supplementary Fig S2.
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

from affinage.uniprot_text import load_uniprot_function_text

# CSV uniprot_text fields can run >10k chars on a few well-studied genes
# (e.g. TP53). Lift the per-field limit so readers don't choke.
csv.field_size_limit(sys.maxsize)

REPO = Path(__file__).resolve().parents[1]
DB = REPO / "results" / "affinage.db"
OUT = REPO / "paper" / ".figdata"


def _ro(db_path: Path) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def export_lengths(db_path: Path, out_path: Path) -> int:
    """Per-gene UniProt + Affinage description lengths and full texts."""
    con = _ro(db_path)
    rows = list(
        con.execute(
            """SELECT g.gene,
                      COALESCE(g.n_discoveries, 0)                  AS n_discoveries,
                      COALESCE(m.mechanistic_narrative, '')         AS affinage_text,
                      COALESCE(LENGTH(m.mechanistic_narrative), 0)  AS affinage_len
                 FROM genes g
            LEFT JOIN gene_mechanistic_narrative m  ON m.gene = g.gene
             ORDER BY g.gene"""
        )
    )
    con.close()
    # UniProt text via the shared loader (gene_uniprot table or prefetch fallback),
    # so the concordance crosstab is correct on freshly-built genome/variant DBs.
    uniprot = load_uniprot_function_text(db_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "gene",
                "n_discoveries",
                "uniprot_len",
                "uniprot_text",
                "affinage_len",
                "affinage_text",
            ]
        )
        for r in rows:
            uni_text = uniprot.get(r["gene"], "")
            w.writerow(
                [
                    r["gene"],
                    r["n_discoveries"],
                    len(uni_text),
                    uni_text,
                    r["affinage_len"],
                    r["affinage_text"],
                ]
            )
    return len(rows)


def export_discovery_years(db_path: Path, out_path: Path) -> int:
    con = _ro(db_path)
    rows = list(
        con.execute(
            "SELECT gene, year FROM gene_discovery WHERE year IS NOT NULL ORDER BY year, gene"
        )
    )
    con.close()
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "year"])
        for r in rows:
            w.writerow([r["gene"], r["year"]])
    return len(rows)


def export_top_activities(db_path: Path, out_path: Path, top_n: int = 50) -> int:
    con = _ro(db_path)
    rows = list(
        con.execute(
            """SELECT term_label, COUNT(DISTINCT gene) AS n_genes
                 FROM gene_term
                WHERE axis = 'molecular_activity' AND term_label != ''
             GROUP BY term_label
             ORDER BY n_genes DESC
                LIMIT ?""",
            (top_n,),
        )
    )
    con.close()
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["term_label", "n_genes"])
        for r in rows:
            w.writerow([r["term_label"], r["n_genes"]])
    return len(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DB)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    n = export_lengths(args.db, args.out_dir / "gene_lengths.csv")
    print(f"wrote {args.out_dir / 'gene_lengths.csv'}  ({n:,} rows)")

    n = export_discovery_years(args.db, args.out_dir / "discovery_years.csv")
    print(f"wrote {args.out_dir / 'discovery_years.csv'}  ({n:,} rows)")

    n = export_top_activities(args.db, args.out_dir / "top_activities.csv")
    print(f"wrote {args.out_dir / 'top_activities.csv'}  ({n:,} rows)")


if __name__ == "__main__":
    main()
