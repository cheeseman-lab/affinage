#!/usr/bin/env python3
"""One-shot migration: import existing per-gene JSON files into results/affinage.db."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from affinage.db import init_db, upsert_record
from affinage.schemas import GeneRecord

RESULTS_DIR = Path(__file__).parent.parent / "results"
DB_PATH = RESULTS_DIR / "affinage.db"


def main():
    init_db(DB_PATH)
    json_files = sorted(
        p for p in RESULTS_DIR.glob("*.json")
        if not p.name.startswith("viewer")
    )
    if not json_files:
        print("No JSON files found in results/.")
        return

    ok = 0
    for path in json_files:
        try:
            data = json.loads(path.read_text())
            record = GeneRecord.model_validate(data)
            upsert_record(record, DB_PATH)
            print(f"  {record.gene}: {len(record.timeline.discoveries)} disc")
            ok += 1
        except Exception as e:
            print(f"  SKIP {path.name}: {e}", file=sys.stderr)

    print(f"\nMigrated {ok}/{len(json_files)} records → {DB_PATH}")


if __name__ == "__main__":
    main()
