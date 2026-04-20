"""SQLite storage layer for GeneRecord persistence."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from .schemas import GeneRecord

DB_PATH = Path("results/affinage.db")

_CREATE_TABLE = """
CREATE TABLE IF NOT EXISTS genes (
    gene               TEXT PRIMARY KEY,
    run_date           TEXT NOT NULL,
    n_discoveries      INTEGER NOT NULL DEFAULT 0,
    total_usd          REAL NOT NULL DEFAULT 0.0,
    timeline_json      TEXT NOT NULL,
    narrative_json     TEXT,
    prefetch_data_json TEXT NOT NULL DEFAULT '{}',
    corpus_meta_json   TEXT NOT NULL DEFAULT '[]',
    cost_json          TEXT NOT NULL DEFAULT '{}',
    stage1_raw         TEXT NOT NULL DEFAULT '',
    stage2_raw         TEXT NOT NULL DEFAULT ''
)
"""


def init_db(db_path: Path = DB_PATH) -> None:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_path) as conn:
        conn.execute(_CREATE_TABLE)


def upsert_record(record: GeneRecord, db_path: Path = DB_PATH) -> None:
    data = record.model_dump()
    with sqlite3.connect(db_path) as conn:
        conn.execute(
            """
            INSERT OR REPLACE INTO genes
              (gene, run_date, n_discoveries, total_usd,
               timeline_json, narrative_json, prefetch_data_json,
               corpus_meta_json, cost_json, stage1_raw, stage2_raw)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                record.gene,
                record.run_date,
                len(record.timeline.discoveries),
                record.cost.get("total_usd", 0.0),
                json.dumps(data["timeline"]),
                json.dumps(data["narrative"]) if data["narrative"] is not None else None,
                json.dumps(data["prefetch_data"]),
                json.dumps(data["corpus_meta"]),
                json.dumps(data["cost"]),
                record.stage1_raw,
                record.stage2_raw,
            ),
        )


def get_record(gene: str, db_path: Path = DB_PATH) -> GeneRecord | None:
    gene = gene.upper()
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        row = conn.execute("SELECT * FROM genes WHERE gene = ?", (gene,)).fetchone()
    if row is None:
        return None
    return _row_to_record(row)


def get_all_records(db_path: Path = DB_PATH) -> list[GeneRecord]:
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute("SELECT * FROM genes ORDER BY gene").fetchall()
    return [_row_to_record(r) for r in rows]


def _row_to_record(row: sqlite3.Row) -> GeneRecord:
    return GeneRecord.model_validate({
        "gene": row["gene"],
        "run_date": row["run_date"],
        "timeline": json.loads(row["timeline_json"]),
        "narrative": json.loads(row["narrative_json"]) if row["narrative_json"] else None,
        "prefetch_data": json.loads(row["prefetch_data_json"]),
        "corpus_meta": json.loads(row["corpus_meta_json"]),
        "cost": json.loads(row["cost_json"]),
        "stage1_raw": row["stage1_raw"] or "",
        "stage2_raw": row["stage2_raw"] or "",
    })
