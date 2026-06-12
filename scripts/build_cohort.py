#!/usr/bin/env python3
"""Build the 100-gene validation cohort: 50 prior failures spanning every audit
subtype + over-refusal probes, and 50 clean controls. Persisted to
results/cohort/cohort.txt — the identical set runs through every variant and
comparison.

    python scripts/build_cohort.py                 # writes results/cohort/cohort.txt
    python scripts/build_cohort.py --db results/affinage.db --seed 0
"""

from __future__ import annotations

import argparse
import random
import sqlite3
from pathlib import Path

OUT = Path("results/cohort/cohort.txt")
FORCE_INCLUDE = ["ATR"]  # canonical over-refusal probe (SINGLE_PASS_REDESIGN §2c)


def _ro(db: Path) -> sqlite3.Connection:
    return sqlite3.connect(f"file:{db}?mode=ro", uri=True)


def _subtype(con, subtype: str) -> list[str]:
    return [
        r[0] for r in con.execute("SELECT gene FROM gene_audit_flag WHERE subtype=?", (subtype,))
    ]


def _over_refusal(con) -> list[str]:
    # Over-refusal probes: a refusal ("insufficient") narrative despite a
    # substantial corpus (>= 20 retrieved papers). Corpus size comes from
    # gene_corpus_paper (single-pass); this previously read the two-pass
    # gene_round2.corpus_v1_size, now removed.
    rows = con.execute(
        """SELECT n.gene FROM gene_mechanistic_narrative n
           JOIN (SELECT gene, COUNT(*) AS n_papers
                   FROM gene_corpus_paper GROUP BY gene) c ON c.gene = n.gene
           WHERE n.mechanistic_narrative LIKE '%nsufficient%'
             AND c.n_papers >= 20"""
    ).fetchall()
    return [r[0] for r in rows]


def _clean_controls(con, n: int, rng: random.Random) -> list[str]:
    flagged = {r[0] for r in con.execute("SELECT gene FROM gene_audit_flag")}
    sizes = dict(
        con.execute("SELECT gene, COUNT(*) FROM gene_corpus_paper GROUP BY gene").fetchall()
    )
    clean = [
        r[0]
        for r in con.execute(
            """SELECT gene FROM gene_mechanistic_narrative
           WHERE mechanistic_narrative NOT LIKE '%nsufficient%'"""
        )
        if r[0] not in flagged
    ]
    bins = {"sparse": [], "moderate": [], "rich": []}
    for g in clean:
        s = sizes.get(g, 0)
        bins["sparse" if s < 5 else "moderate" if s <= 20 else "rich"].append(g)
    per = max(1, n // 3)
    out: list[str] = []
    for genes in bins.values():
        rng.shuffle(genes)
        out += genes[:per]
    rng.shuffle(clean)
    for g in clean:  # top up if a bin was thin
        if len(out) >= n:
            break
        if g not in out:
            out.append(g)
    return out[:n]


def build_cohort(db: Path, seed: int = 0) -> tuple[list[str], dict[str, list[str]]]:
    rng = random.Random(seed)
    con = _ro(db)
    try:
        quota = {"recall_miss": 15, "alt_product": 10, "alias_collision": 12, "paralog": 5}
        strata: dict[str, list[str]] = {}
        chosen: list[str] = []
        for sub, k in quota.items():
            pool = [g for g in _subtype(con, sub) if g not in chosen]
            rng.shuffle(pool)
            picked = pool[:k]
            strata[sub] = picked
            chosen += picked

        probes = list(FORCE_INCLUDE)
        pool = [g for g in _over_refusal(con) if g not in chosen and g not in probes]
        rng.shuffle(pool)
        probes += pool[: max(0, 8 - len(probes))]
        strata["over_refusal"] = probes
        chosen += [g for g in probes if g not in chosen]

        # Top up failures to 50 from recall_miss overflow if scarce slices underfilled.
        if len(chosen) < 50:
            extra = [g for g in _subtype(con, "recall_miss") if g not in chosen]
            rng.shuffle(extra)
            top = extra[: 50 - len(chosen)]
            strata["recall_miss"] += top
            chosen += top

        controls = _clean_controls(con, 100 - len(chosen), rng)
        strata["clean_control"] = controls
        chosen += controls
    finally:
        con.close()
    # de-dup preserving order, cap at 100
    seen: set[str] = set()
    cohort: list[str] = []
    for g in chosen:
        if g not in seen:
            seen.add(g)
            cohort.append(g)
    cohort = cohort[:100]
    return cohort, strata


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=Path("results/affinage.db"))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    cohort, strata = build_cohort(args.db, args.seed)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(cohort) + "\n")
    print(f"wrote {len(cohort)} genes -> {args.out}")
    for name, genes in strata.items():
        print(f"  {name:16s} {len(genes)}")


if __name__ == "__main__":
    main()
