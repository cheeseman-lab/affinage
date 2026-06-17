#!/usr/bin/env python3
"""Load per-gene Prometheus evaluation results into the viewer DB.

Three tables, all idempotent (dropped + rebuilt):

  gene_pairwise(gene, verdict)            — head-to-head quality vs UniProt
                                            (win = Affinage preferred, tie, loss)
  gene_faithfulness(gene, n_supported, n_total)
                                          — per-claim corpus-faithfulness tally
  gene_uniprot_evidence(gene, tier)       — UniProt FUNCTION ECO evidence tier
                                            (experimental / curator / by_similarity
                                            / unattributed / none); R5's gate, kept
                                            in the DB so the audit is reproducible
                                            from affinage.db alone.

Sources are the cross-family (Prometheus-8x7b) eval result dirs under results/.
Pairwise unions the genome + recovered + extra30 runs (the same union the paper
and Fig 3 report); faithfulness unions the genome + recovered claim files.
"""

import argparse
import csv
import sqlite3
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PAIRWISE_DIRS = [
    "results/genome/pairwise_genome_vs_uniprot",
    "results/pairwise_recovered",
    "results/pairwise_extra30",
]
FAITH_DIRS = [
    "results/genome/faithfulness_genome",
    "results/faithfulness_recovered",
]
EVIDENCE_CSV = "results/uniprot_evidence.csv"


def load_pairwise() -> dict[str, str]:
    out: dict[str, str] = {}
    for d in PAIRWISE_DIRS:
        p = REPO / d / "verdicts.csv"
        if not p.exists():
            continue
        for r in csv.DictReader(p.open()):
            out.setdefault(r["gene"], r["verdict"])  # first run wins; dirs are disjoint
    return out


def load_faithfulness() -> dict[str, tuple[int, int]]:
    tally: dict[str, list[int]] = defaultdict(lambda: [0, 0])  # [supported, total]
    for d in FAITH_DIRS:
        p = REPO / d / "claims.csv"
        if not p.exists():
            continue
        for r in csv.DictReader(p.open()):
            g = r["gene"]
            tally[g][1] += 1
            if r.get("verdict") == "supported":
                tally[g][0] += 1
    return {g: (s, t) for g, (s, t) in tally.items()}


def load_evidence() -> dict[str, str]:
    p = REPO / EVIDENCE_CSV
    if not p.exists():
        return {}
    return {r["gene"]: r["function_evidence_tier"] for r in csv.DictReader(p.open())}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=REPO / "results" / "affinage.db")
    args = ap.parse_args()

    pw = load_pairwise()
    fa = load_faithfulness()
    ev = load_evidence()

    con = sqlite3.connect(args.db)
    con.execute("DROP TABLE IF EXISTS gene_pairwise")
    con.execute("CREATE TABLE gene_pairwise (gene TEXT PRIMARY KEY, verdict TEXT)")
    con.executemany("INSERT INTO gene_pairwise VALUES (?, ?)", sorted(pw.items()))
    con.execute("DROP TABLE IF EXISTS gene_faithfulness")
    con.execute(
        "CREATE TABLE gene_faithfulness (gene TEXT PRIMARY KEY, n_supported INT, n_total INT)"
    )
    con.executemany(
        "INSERT INTO gene_faithfulness VALUES (?, ?, ?)",
        sorted((g, s, t) for g, (s, t) in fa.items()),
    )
    con.execute("DROP TABLE IF EXISTS gene_uniprot_evidence")
    con.execute("CREATE TABLE gene_uniprot_evidence (gene TEXT PRIMARY KEY, tier TEXT)")
    con.executemany("INSERT INTO gene_uniprot_evidence VALUES (?, ?)", sorted(ev.items()))
    con.commit()
    con.close()
    from collections import Counter

    print(f"gene_pairwise: {len(pw)} genes  {dict(Counter(pw.values()))}")
    print(f"gene_faithfulness: {len(fa)} genes")
    print(f"gene_uniprot_evidence: {len(ev)} genes  {dict(Counter(ev.values()))}")


if __name__ == "__main__":
    main()
