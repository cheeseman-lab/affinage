#!/usr/bin/env python3
"""Deterministically partition the Affinage-vs-UniProt hard-miss cell into its
three causes, from the database and the committed R1-R10 audit flags -- no LLM.

Hard-miss population (Fig-3B): every protein-coding gene where UniProt carries a
substantive FUNCTION field (>= COVERAGE_UNIPROT_MIN chars) but Affinage produced
no usable narrative. Each such gene is assigned one category, in priority order:

  safety_refusal        -- R10 model-safety refusal (no narrative by policy)
  recall_miss           -- R5 deterministic recall miss (experimental UniProt
                           FUNCTION + on-target corpus evidence, nothing extracted)
  no_primary_literature -- neither: UniProt's own FUNCTION is not literature-backed
                           (homology / curator / unattributed) -- a correct non-write

Reads the gene_audit_flag table; refresh it first with detect_audit_flags.py so
the flags match the current rules. Writes results/hard_miss_categories.csv, which
make_paper_figs.py renders into the Fig-3B in-cell breakdown.
"""

import argparse
import csv
import re
import sqlite3
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
COVERAGE_UNIPROT_MIN = 61
NARRATIVE_MIN_CHARS = 100
NARRATIVE_FAIL_PREFIXES = ("Stage 2 failed", "Parse failed")
_PAIRWISE_REFUSAL = re.compile(
    r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I
)


def _usable(n_disc: int, text: str) -> bool:
    return (
        n_disc > 0
        and len(text) >= NARRATIVE_MIN_CHARS
        and not text.startswith(NARRATIVE_FAIL_PREFIXES)
        and not _PAIRWISE_REFUSAL.match(text)
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=REPO / "results" / "affinage.db")
    ap.add_argument("--out", type=Path, default=REPO / "results" / "hard_miss_categories.csv")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    con.row_factory = sqlite3.Row
    flags = {
        r["gene"]: r["rules_fired"]
        for r in con.execute("SELECT gene, rules_fired FROM gene_audit_flag")
    }

    rows = []
    for g in con.execute("SELECT gene, n_discoveries FROM genes"):
        gene = g["gene"]
        nd = g["n_discoveries"] or 0
        nr = con.execute(
            "SELECT mechanistic_narrative FROM gene_mechanistic_narrative WHERE gene=?",
            (gene,),
        ).fetchone()
        text = (nr["mechanistic_narrative"] if nr else "") or ""
        ur = con.execute("SELECT function_text FROM gene_uniprot WHERE gene=?", (gene,)).fetchone()
        ftext = (ur["function_text"] if ur else "") or ""
        if len(ftext) < COVERAGE_UNIPROT_MIN or _usable(nd, text):
            continue  # not a hard miss
        fired = flags.get(gene, "")
        if re.search(r"\bR10\b", fired):
            cat = "safety_refusal"
        elif re.search(r"\bR5\b", fired):
            cat = "recall_miss"
        else:
            cat = "no_primary_literature"
        rows.append((gene, cat))

    rows.sort()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "category"])
        w.writerows(rows)
    cc = Counter(c for _, c in rows)
    print(f"hard-miss population: {len(rows)}")
    for k in ("safety_refusal", "recall_miss", "no_primary_literature"):
        print(f"  {k}: {cc.get(k, 0)}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
