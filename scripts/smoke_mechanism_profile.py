#!/usr/bin/env python3
"""Smoke-test the mechanism_profile Stage 2 changes without re-running Stage 1.

Reads the Timeline from results/affinage.db for the given gene, re-runs ONLY
Stage 2 (Opus), validates the mechanism_profile, and prints the result.
Does NOT write to the DB.

Usage:
  python scripts/smoke_mechanism_profile.py CDC20
  python scripts/smoke_mechanism_profile.py CDC20 CKAP2L C18ORF21 HLA-B FAM221A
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

from affinage.schemas import Timeline
from affinage.synthesize import synthesize_narrative

DB_PATH = Path(__file__).parent.parent / "results" / "affinage.db"


def load_timeline(gene: str) -> Timeline:
    con = sqlite3.connect(DB_PATH)
    row = con.execute("SELECT timeline_json FROM genes WHERE gene = ?", (gene,)).fetchone()
    con.close()
    if not row:
        raise SystemExit(f"Gene {gene} not found in {DB_PATH}")
    return Timeline(**json.loads(row[0]))


def smoke_test(gene: str) -> None:
    tl = load_timeline(gene)
    print(f"\n{'='*60}")
    print(f"{gene}: {len(tl.discoveries)} discoveries in cached Timeline")
    if len(tl.discoveries) == 0:
        print("  (0 discoveries — expecting empty mechanism_profile)")

    narrative, cost, raw = synthesize_narrative(gene, tl)

    print(f"  Cost: ${cost['opus_usd']:.4f}  input={cost['opus_input_tokens']}  output={cost['opus_output_tokens']}")

    mp = narrative.mechanism_profile
    if mp is None:
        print("  mechanism_profile: NONE (missing from Opus output)")
        print(f"\n--- Raw Opus output (first 2000 chars) ---\n{raw[:2000]}")
        return

    def _print_terms(axis: str, terms):
        if not terms:
            print(f"  {axis}: (empty)")
            return
        print(f"  {axis}:")
        for t in terms:
            print(f"    {t.term_id}  {t.term_label}  supporting={t.supporting_discovery_ids}")

    _print_terms("molecular_activity", mp.molecular_activity)
    _print_terms("localization", mp.localization)
    _print_terms("pathway", mp.pathway)
    print(f"  complexes: {mp.complexes}")
    print(f"  partners:  {mp.partners}")
    if mp.other_free_text:
        print(f"  other_free_text: {mp.other_free_text}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("genes", nargs="+", help="Gene symbols")
    args = parser.parse_args()
    for gene in args.genes:
        smoke_test(gene.upper())


if __name__ == "__main__":
    main()
