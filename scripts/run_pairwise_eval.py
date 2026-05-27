"""Run the Affinage-vs-UniProt pairwise head-to-head with Prometheus-8x7b.

Loads a cohort of genes that have BOTH a real Affinage narrative and a UniProt
function comment, judges each pair in both orderings (blind + position-swapped)
via Prometheus relative grading, adjudicates with the swap-robust rule in
affinage.eval_pairwise, and writes per-gene verdicts + an aggregate win/tie/loss.

GPU only — runs under scripts/eval_prometheus.sbatch (A100 x2, tensor-parallel).
The model is loaded from the in-repo cache (HF_HOME=.cache/huggingface).

    python scripts/run_pairwise_eval.py --limit 500            # sampled baseline
    python scripts/run_pairwise_eval.py --all                  # full cohort
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import re
import sqlite3
import sys
from pathlib import Path

from affinage.db import DB_PATH
from affinage.eval_pairwise import (
    PAIRWISE_RUBRIC,
    TIE,
    adjudicate,
    aggregate,
    build_pairs,
)

# Affinage narratives that are refusals are not annotations — exclude them.
_REFUSAL = re.compile(r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I)

DEFAULT_MODEL = "prometheus-eval/prometheus-8x7b-v2.0"


def load_cohort(db_path: Path, limit: int | None, seed: int) -> list[tuple[str, str, str]]:
    """Genes with both a real Affinage narrative and a UniProt function comment."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    rows = con.execute(
        "SELECT n.gene, n.mechanistic_narrative, u.function_text "
        "FROM gene_mechanistic_narrative n JOIN gene_uniprot u ON u.gene = n.gene "
        "WHERE length(n.mechanistic_narrative) > 100 AND length(u.function_text) > 60"
    ).fetchall()
    con.close()
    cohort = [(g, aff, uni) for (g, aff, uni) in rows if not _REFUSAL.match(aff)]
    if limit and limit < len(cohort):
        random.seed(seed)
        cohort = random.sample(cohort, limit)
    return cohort


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=500, help="sample N genes (0/--all = all)")
    ap.add_argument("--all", action="store_true", help="use the full cohort")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tensor-parallel", type=int, default=2)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument("--out", type=Path, default=Path("results/pairwise_eval"))
    args = ap.parse_args()

    limit = None if args.all else (args.limit or None)
    cohort = load_cohort(args.db, limit, args.seed)
    if not cohort:
        sys.exit("empty cohort — check the DB has narratives + uniprot function_text")
    print(f"cohort: {len(cohort)} genes ({len(cohort) * 2} judgements, both orderings)")

    # Flatten both orderings into one batch; remember which (gene, ordering) each is.
    pairs_by_gene: dict[str, tuple] = {}
    instructions: list[str] = []
    resp_a: list[str] = []
    resp_b: list[str] = []
    index: list[tuple[str, str]] = []  # (gene, "ab"|"ba")
    for gene, aff, uni in cohort:
        ab, ba = build_pairs(gene, aff, uni)
        pairs_by_gene[gene] = (ab, ba)
        for tag, p in (("ab", ab), ("ba", ba)):
            instructions.append(p.instruction)
            resp_a.append(p.response_a)
            resp_b.append(p.response_b)
            index.append((gene, tag))

    # Prometheus batched relative grading (GPU). Imported here so the module
    # imports without the eval stack installed (e.g. on the head node).
    from prometheus_eval import PrometheusEval
    from prometheus_eval.prompts import RELATIVE_PROMPT
    from prometheus_eval.vllm import VLLM

    model = VLLM(model=args.model, tensor_parallel_size=args.tensor_parallel)
    judge = PrometheusEval(model=model, relative_grade_template=RELATIVE_PROMPT)
    feedbacks, scores = judge.relative_grade(
        instructions=instructions,
        responses_A=resp_a,
        responses_B=resp_b,
        rubric=PAIRWISE_RUBRIC,
        reference_answers=None,
    )

    # Map scores back per gene/ordering. Prometheus returns "A"/"B"; anything else -> tie.
    picks: dict[str, dict[str, str]] = {}
    fb: dict[str, dict[str, str]] = {}
    for (gene, tag), score, feedback in zip(index, scores, feedbacks):
        picks.setdefault(gene, {})[tag] = score if score in ("A", "B") else TIE
        fb.setdefault(gene, {})[tag] = feedback

    results = []
    for gene, (ab, ba) in pairs_by_gene.items():
        verdict = adjudicate(picks[gene]["ab"], picks[gene]["ba"], ab, ba)
        results.append(
            {
                "gene": gene,
                "verdict": verdict,
                "pick_ab": picks[gene]["ab"],
                "pick_ba": picks[gene]["ba"],
                "feedback_ab": fb[gene]["ab"],
                "feedback_ba": fb[gene]["ba"],
            }
        )

    agg = aggregate(results)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(agg, indent=2))
    with open(args.out / "verdicts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "verdict", "pick_ab", "pick_ba"])
        for r in results:
            w.writerow([r["gene"], r["verdict"], r["pick_ab"], r["pick_ba"]])
    (args.out / "feedbacks.json").write_text(json.dumps(results, indent=2))

    print(json.dumps(agg, indent=2))
    print(f"wrote -> {args.out}/ (summary.json, verdicts.csv, feedbacks.json)")


if __name__ == "__main__":
    main()
