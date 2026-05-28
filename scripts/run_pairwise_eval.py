"""Run the Affinage-vs-opponent pairwise head-to-head with Prometheus-8x7b.

Loads a cohort of genes that have BOTH a real Affinage narrative and an
opponent text (UniProt function comment or baseline narrative), judges each pair
in both orderings (blind + position-swapped) via Prometheus relative grading,
adjudicates with the swap-robust rule in affinage.eval_pairwise, and writes
per-gene verdicts + an aggregate win/tie/loss.

GPU only — runs under scripts/eval_prometheus.sbatch (A100 x2, tensor-parallel).
The model is loaded from the in-repo cache (HF_HOME=.cache/huggingface).

Two intended invocation patterns:

  (a) Cohort vs UniProt — for the 100-gene gate + the full genome:
        python scripts/run_pairwise_eval.py --db results/100_gene.db \\
            --reference uniprot --reference-db results/affinage.db \\
            --out results/cohort/pairwise_vs_uniprot
                                                       ^ (where gene_uniprot lives)

  (b) Cohort variant vs cohort variant — for ablation comparisons:
        python scripts/run_pairwise_eval.py --db results/ablation/SS.db \\
            --reference baseline --reference-db results/ablation/SO.db \\
            --out results/ablation/pairwise_SS_vs_SO
        (compares SS narrative vs SO narrative; uses gene_mechanistic_narrative on both sides)

    python scripts/run_pairwise_eval.py --limit 500            # sampled run
    python scripts/run_pairwise_eval.py --all                  # full cohort

    # candidate vs UniProt
    python scripts/run_pairwise_eval.py --db results/100_gene.db \
        --reference uniprot --reference-db results/affinage.db \
        --out results/cohort/pairwise_vs_uniprot

    # candidate vs baseline narrative
    python scripts/run_pairwise_eval.py --db results/100_gene.db \
        --reference baseline --reference-db results/affinage.db \
        --out results/cohort/pairwise_vs_baseline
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


def load_cohort(
    db_path: Path,
    reference: str,
    reference_db_path: Path,
    limit: int | None,
    seed: int,
) -> list[tuple[str, str, str]]:
    """Return [(gene, candidate_narrative, opponent_text), ...].

    candidate_narrative: gene_mechanistic_narrative.mechanistic_narrative from
        db_path, length > 100, not a refusal.
    opponent_text:
        - reference="uniprot": gene_uniprot.function_text from reference_db_path,
          length > 60
        - reference="v0":      gene_mechanistic_narrative.mechanistic_narrative
          from reference_db_path, length > 100, NOT a refusal

    Two SELECTs (one per DB), both mode=ro, merged by gene (inner-join in Python).
    """
    cand_con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    cand_rows = cand_con.execute(
        "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
        "WHERE length(mechanistic_narrative) > 100"
    ).fetchall()
    cand_con.close()
    candidates: dict[str, str] = {
        g: n for g, n in cand_rows if not _REFUSAL.match(n)
    }

    ref_con = sqlite3.connect(f"file:{reference_db_path}?mode=ro", uri=True)
    try:
        if reference == "baseline":
            ref_rows = ref_con.execute(
                "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
                "WHERE length(mechanistic_narrative) > 100"
            ).fetchall()
            opponents: dict[str, str] = {
                g: n for g, n in ref_rows if not _REFUSAL.match(n)
            }
        else:
            ref_rows = ref_con.execute(
                "SELECT gene, function_text FROM gene_uniprot "
                "WHERE length(function_text) > 60"
            ).fetchall()
            opponents = dict(ref_rows)
    except sqlite3.OperationalError as exc:
        sys.exit(
            f"reference DB {reference_db_path} missing required table "
            f"(--reference={reference}) — pass --reference-db pointing at a DB "
            f"that has it (e.g. results/affinage.db). underlying error: {exc}"
        )
    finally:
        ref_con.close()

    cohort = [
        (g, candidates[g], opponents[g])
        for g in candidates
        if g in opponents
    ]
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
    ap.add_argument("--reference", choices=["uniprot", "baseline"], default="uniprot")
    ap.add_argument("--reference-db", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("results/pairwise_eval"))
    args = ap.parse_args()

    reference_db = args.reference_db if args.reference_db is not None else args.db
    limit = None if args.all else (args.limit or None)
    cohort = load_cohort(args.db, args.reference, reference_db, limit, args.seed)
    if not cohort:
        if args.reference == "baseline":
            sys.exit(
                "empty cohort — check --db has narratives and "
                "--reference-db has baseline narratives (gene_mechanistic_narrative)"
            )
        else:
            sys.exit(
                "empty cohort — check --db has narratives and "
                "--reference-db has gene_uniprot.function_text"
            )
    print(f"cohort: {len(cohort)} genes ({len(cohort) * 2} judgements, both orderings)")

    # Flatten both orderings into one batch; remember which (gene, ordering) each is.
    pairs_by_gene: dict[str, tuple] = {}
    instructions: list[str] = []
    resp_a: list[str] = []
    resp_b: list[str] = []
    index: list[tuple[str, str]] = []  # (gene, "ab"|"ba")
    for gene, aff, uni in cohort:
        # build_pairs' second param is named uniprot_text but is source-blind;
        # uni carries whichever reference (uniprot or v0) was selected.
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
