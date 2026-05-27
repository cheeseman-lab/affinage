"""Build the pan-gene catalog PMID denylist from the accumulated corpus.

Reads gene_corpus_paper from results/affinage.db, computes per-PMID gene
fan-out, and writes PMIDs above the threshold to .cache/catalog_denylist.json
(with their fan-out + a sample title for auditability).

    python scripts/build_catalog_denylist.py                 # threshold=50
    python scripts/build_catalog_denylist.py --threshold 100
"""

from __future__ import annotations

import argparse
import json
import sqlite3
from pathlib import Path

from affinage.corpus_filter import CATALOG_FANOUT_THRESHOLD
from affinage.db import DB_PATH

OUT = Path(".cache/catalog_denylist.json")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--threshold", type=int, default=CATALOG_FANOUT_THRESHOLD)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    con = sqlite3.connect(f"file:{args.db}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    rows = con.execute(
        "SELECT pmid, COUNT(DISTINCT gene) AS n, MAX(title) AS title "
        "FROM gene_corpus_paper GROUP BY pmid HAVING n > ? ORDER BY n DESC",
        (args.threshold,),
    ).fetchall()
    con.close()

    payload = {
        "threshold": args.threshold,
        "n_pmids": len(rows),
        "pmids": [r["pmid"] for r in rows],
        "detail": [{"pmid": r["pmid"], "fanout": r["n"], "title": r["title"]} for r in rows],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2))
    print(f"Wrote {len(rows)} catalog PMIDs (threshold>{args.threshold}) -> {args.out}")
    for r in rows[:5]:
        print(f"  {r['n']:>5} genes  {str(r['title'])[:70]}")


if __name__ == "__main__":
    main()
