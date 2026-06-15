"""Backfill Stage-2 parse-failures by re-synthesizing with the current (retrying)
pipeline — so the released cohort DBs equal what a fixed rerun would produce.

A gene is a recoverable parse-failure iff its narrative is the ``Parse failed``
stub AND it has a stored Stage-1 timeline with >=1 discovery (so there is
something to synthesize). The degenerate direct_* variants (0 discoveries, no
timeline) are correctly left alone. For each, we reconstruct the GeneRecord from
the DB, re-run ``synthesize_narrative`` (which now resamples on malformed JSON),
and upsert the recovered record. Stage 1 is untouched — only the Stage-2 parse
that failed is redone, which is exactly the fix.

    python scripts/backfill_parse_failures.py --dry-run            # list, no spend
    python scripts/backfill_parse_failures.py --db results/100_gene.db
    python scripts/backfill_parse_failures.py                       # all cohort DBs
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
_env = REPO / ".env"
if _env.exists():
    from dotenv import load_dotenv

    load_dotenv(_env)

from affinage.db import upsert_record  # noqa: E402
from affinage.schemas import GeneRecord, Timeline  # noqa: E402
from affinage.synthesize import OPUS_MODEL, _is_parse_failure, synthesize_narrative  # noqa: E402

DEFAULT_DBS = (
    [REPO / "results" / "100_gene.db"]
    + sorted((REPO / "results" / "ablation").glob("*.db"))
    + [REPO / "results" / "cohort" / "fulltext.db"]
)


def find_recoverable(db: Path) -> list[str]:
    """Genes whose narrative is the parse-failure stub AND have >=1 discovery."""
    con = sqlite3.connect(str(db))
    try:
        rows = con.execute(
            """SELECT g.gene
               FROM genes g JOIN gene_mechanistic_narrative m ON g.gene = m.gene
               WHERE m.mechanistic_narrative LIKE 'Parse failed%'
                 AND (SELECT COUNT(*) FROM gene_discovery d WHERE d.gene = g.gene) > 0
               ORDER BY g.gene"""
        ).fetchall()
    finally:
        con.close()
    return [r[0] for r in rows]


def _load_record_row(db: Path, gene: str) -> dict:
    con = sqlite3.connect(str(db))
    con.row_factory = sqlite3.Row
    try:
        return dict(con.execute("SELECT * FROM genes WHERE gene = ?", (gene,)).fetchone())
    finally:
        con.close()


def backfill_db(db: Path, dry_run: bool = False) -> dict:
    """Re-synthesize recoverable parse-failures in *db*. Returns a summary dict."""
    recoverable = find_recoverable(db)
    out = {"db": str(db), "candidates": recoverable, "recovered": [], "still_failed": []}
    if dry_run or not recoverable:
        return out
    for gene in recoverable:
        row = _load_record_row(db, gene)
        timeline = Timeline.model_validate_json(row["timeline_json"])
        # Re-synthesis hits the live API; a transient 500/overloaded must not
        # crash the whole pass (it previously did, recovering 0). Retry a few
        # times, then leave the gene as a parse-failure stub for a later re-run
        # (the backfill is idempotent — find_recoverable re-selects it).
        narrative = cost2 = raw2 = None
        for attempt in range(3):
            try:
                narrative, cost2, raw2 = synthesize_narrative(gene, timeline, model=OPUS_MODEL)
                break
            except Exception as e:  # noqa: BLE001 — transient API error; retry then skip
                wait = 5 * (attempt + 1)
                print(
                    f"  {gene}: re-synthesis error ({type(e).__name__}); "
                    f"retry {attempt + 1}/3 in {wait}s",
                    file=sys.stderr,
                )
                time.sleep(wait)
        if narrative is None:
            print(
                f"  {gene}: re-synthesis failed after retries; left as parse-failure",
                file=sys.stderr,
            )
            out["still_failed"].append(gene)
            continue
        if _is_parse_failure(narrative):
            out["still_failed"].append(gene)
            continue
        cost = json.loads(row["cost_json"]) if row["cost_json"] else {}
        cost["stage2"] = cost2
        cost["stage2_backfilled"] = True
        cost["total_usd"] = round(
            (cost.get("stage1") or {}).get("sonnet_usd", 0.0) + cost2.get("opus_usd", 0.0), 6
        )
        upsert_record(
            GeneRecord(
                gene=gene,
                timeline=timeline,
                narrative=narrative,
                prefetch_data=json.loads(row["prefetch_data_json"] or "{}"),
                corpus_meta=json.loads(row["corpus_meta_json"] or "[]"),
                cost=cost,
                run_date=row["run_date"],
                stage1_raw=row["stage1_raw"] or "",
                stage2_raw=raw2,
            ),
            db,
        )
        out["recovered"].append(gene)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--db", type=Path, action="append", help="DB(s) to backfill; default = all cohort"
    )
    ap.add_argument("--dry-run", action="store_true", help="list recoverable genes, no API calls")
    args = ap.parse_args()
    dbs = args.db or [p for p in DEFAULT_DBS if p.exists()]
    grand = 0
    for db in dbs:
        if not Path(db).exists():
            continue
        summary = backfill_db(Path(db), dry_run=args.dry_run)
        if summary["candidates"]:
            name = Path(db).name
            if args.dry_run:
                print(f"{name}: would recover {summary['candidates']}")
                grand += len(summary["candidates"])
            else:
                print(
                    f"{name}: recovered {summary['recovered']}"
                    f" still_failed={summary['still_failed']}"
                )
                grand += len(summary["recovered"])
    print(f"{'candidates' if args.dry_run else 'recovered'}: {grand}")


if __name__ == "__main__":
    main()
