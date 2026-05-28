"""Run the deterministic post-pass concordance rules (R1–R9) across
every gene in the database and write the result to:
  - the `gene_audit_flag` table in `results/affinage.db`
    (read by the live web service to render audit-flag chips + banners)
  - `results/audit_flags.csv` as a debug-friendly export

This is a pure-Python, regex- and SQL-only detector. It uses no LLM at
any stage. Output is fully reproducible from `results/affinage.db` plus
the `results/.g2p_pmids/` cache populated by the structural-QC layer.

The rule orchestration lives in `affinage.audit_detect.detect_flags`;
this script is the thin CLI that persists the returned rows (CSV +
`gene_audit_flag`) and prints the summary.

Output columns:
  Gene,Tier,Verdict,Subtype,UniProt_Band,Issue,Rules_Fired

  Tier        ∈ {1_REWRITE, 2_RERUN, 3_ALT_PRODUCT, 4_VALIDITY, 5_MIXED}
  Verdict     human-readable tier label
  Subtype     ∈ {alias_collision, cross_species_homonym, paralog,
                 alt_product, recall_miss, fabrication,
                 memorization_empty_corpus, memorization_wrong_corpus}
  UniProt_Band ∈ {empty, sparse, medium, rich}
  Rules_Fired comma-separated list of R-rule IDs that triggered

Run:
  python scripts/detect_audit_flags.py [--db results/affinage.db]
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
from pathlib import Path

from affinage import audit_detect
from affinage.db import replace_audit_flags

REPO = Path(__file__).resolve().parents[1]
DEFAULT_DB = REPO / "results" / "affinage.db"
DEFAULT_OUT = REPO / "results" / "audit_flags.csv"
DEFAULT_PREP_DIR = REPO / "results" / ".prep"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument(
        "--prep-dir",
        type=Path,
        default=DEFAULT_PREP_DIR,
        help="Per-gene prep cache directory for R7 corpus-PMID lookup "
        "(default: results/.prep)",
    )
    args = ap.parse_args()

    rows_out = audit_detect.detect_flags(args.db, prep_dir=args.prep_dir)

    con = sqlite3.connect(args.db)
    n_scanned = con.execute("SELECT COUNT(*) FROM gene_mechanistic_narrative").fetchone()[0]
    con.close()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "Gene",
                "Tier",
                "Verdict",
                "Subtype",
                "UniProt_Band",
                "Rules_Fired",
                "Issue",
            ],
        )
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    db_rows = [
        {
            "gene": r["Gene"],
            "tier": r["Tier"],
            "verdict": r["Verdict"],
            "subtype": r["Subtype"],
            "uniprot_band": r["UniProt_Band"],
            "rules_fired": r["Rules_Fired"],
            "issue": r["Issue"],
        }
        for r in rows_out
    ]
    replace_audit_flags(db_rows, db_path=args.db)

    by_tier: dict[str, int] = {}
    for r in rows_out:
        by_tier[r["Tier"]] = by_tier.get(r["Tier"], 0) + 1

    print(f"Scanned {n_scanned:,} genes; flagged {len(rows_out):,} for review.")
    for t in sorted(by_tier):
        print(f"  {t:20s}  {by_tier[t]}")
    print(f"Wrote {args.out}")
    print(f"Refreshed gene_audit_flag in {args.db} ({len(db_rows):,} rows)")


if __name__ == "__main__":
    main()
