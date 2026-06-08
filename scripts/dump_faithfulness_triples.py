"""Dump (gene, claim, cited-abstract) triples for offline rubric testing.

Rebuilds the exact triples the Prometheus faithfulness judge sees — claim text
paired with the abstract(s) of the PMIDs it cites — and joins each with the
Prometheus score/verdict already on disk, so a human (or a stand-in judge) can
re-grade the same claims under a candidate rubric without launching the GPU job.

  python scripts/dump_faithfulness_triples.py \
      --db results/100_gene.db --prep-dir results/.prep \
      --scores results/cohort/faithfulness_abstract/claims_full.json \
      --out results/cohort/_rubric_test/abstract_triples.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from run_faithfulness_eval import _REFUSAL, load_cohort

from affinage.eval_faithfulness import (
    load_corpus,
    parse_corpus_abstracts,
    split_claims,
)


def build_triples(db: Path, prep_dir: Path) -> list[dict]:
    cohort = load_cohort(db, limit=None, seed=0)
    triples: list[dict] = []
    for gene, narrative in cohort:
        if _REFUSAL.match(narrative):
            continue
        corpus = load_corpus(gene, prep_dir=prep_dir)
        if not corpus:
            continue
        abstracts = parse_corpus_abstracts(corpus)
        for c in split_claims(narrative):
            if not c.pmids:
                continue
            cited = [abstracts[p] for p in c.pmids if p in abstracts]
            if not cited:
                continue
            triples.append(
                {
                    "gene": gene,
                    "claim": c.text,
                    "pmids": list(c.pmids),
                    "reference_abstract": "\n\n".join(cited),
                }
            )
    return triples


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, required=True)
    ap.add_argument("--prep-dir", type=Path, required=True)
    ap.add_argument("--scores", type=Path, help="claims_full.json from Prometheus")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    triples = build_triples(args.db, args.prep_dir)

    if args.scores and args.scores.exists():
        scored = json.load(open(args.scores))
        # match by (gene, claim) — claim text is unique within a gene
        key = {(r["gene"], r["claim"]): r for r in scored}
        for t in triples:
            r = key.get((t["gene"], t["claim"]))
            if r:
                t["prometheus_score"] = r.get("score")
                t["prometheus_verdict"] = r.get("verdict")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(triples, open(args.out, "w"), indent=2)
    print(f"wrote {len(triples)} triples -> {args.out}")


if __name__ == "__main__":
    main()
