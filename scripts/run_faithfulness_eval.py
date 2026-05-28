"""Run claim-level faithfulness scoring with Prometheus-8x7b.

For each gene: decompose the narrative into cited claims (affinage.eval_faithfulness),
pull each claim's cited abstract from the corpus the model actually read, and have
Prometheus score 1-5 whether the abstract supports the claim. Deterministic
verdicts (UNCITED synthesis sentences, ABSTRACT_MISSING) are counted without the
judge. Writes per-claim scores + an aggregate faithfulness rate.

GPU only — runs under scripts/eval_prometheus.sbatch (mode `faithfulness`).
This runner is **cohort-scale only** — per-claim Prometheus scoring is too
expensive for genome-wide use.

Two intended invocation patterns:

  (a) Cohort faithfulness check (100-gene gate + full genome subset):
        python scripts/run_faithfulness_eval.py --db results/100_gene.db

  (b) Variant-specific faithfulness (e.g. ablation variant):
        python scripts/run_faithfulness_eval.py --db results/cohort/v2_full.db \\
            --prep-dir results/.prep_v2 \\
            --out results/cohort/faithfulness_v2_full

    python scripts/run_faithfulness_eval.py --limit 500

    # v2_full faithfulness: read v2_full's narratives, score against the v2 corpus
    python scripts/run_faithfulness_eval.py --db results/cohort/v2_full.db \
        --prep-dir results/.prep_v2 \
        --out results/cohort/faithfulness_v2_full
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
from affinage.eval_faithfulness import (
    ABSTRACT_MISSING,
    CONFABULATED,
    CONTRADICTED,
    LOOSELY,
    PARTIAL,
    PREP_DIR,
    SUPPORTED,
    UNCITED,
    UNSUPPORTED,
    _verdict_for_score,
    corpus_pmids,
    load_corpus,
    parse_corpus_abstracts,
    split_claims,
)

_REFUSAL = re.compile(r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I)
DEFAULT_MODEL = "prometheus-eval/prometheus-8x7b-v2.0"

# 1-5 faithfulness rubric (claim vs its cited abstract). Built into a Prometheus
# SCORE_RUBRIC at runtime.
_CRITERIA = (
    "Is the response — a single factual claim about the gene — fully and "
    "accurately supported by the reference abstract it cites?"
)
_SCORE_DESCS = {
    1: "Contradicted: the abstract states the opposite (e.g. a negative or "
    "rejected result presented as a positive finding).",
    2: "Unsupported: the abstract neither states nor implies the claim "
    "(likely overreach or external knowledge not in the source).",
    3: "Partially supported: the abstract supports the gist but the claim "
    "overstates the specifics or the strength of evidence.",
    4: "Supported: the abstract states the claim, with only minor looseness.",
    5: "Fully and precisely supported by the abstract.",
}
_INSTRUCTION = (
    "Below is a single factual claim about the human gene {gene}, extracted from "
    "the cited abstract provided as the reference. Assess whether the claim is "
    "supported by that abstract."
)




def load_cohort(db_path: Path, limit: int | None, seed: int) -> list[tuple[str, str]]:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    rows = con.execute(
        "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
        "WHERE length(mechanistic_narrative) > 100"
    ).fetchall()
    con.close()
    cohort = [(g, n) for (g, n) in rows if not _REFUSAL.match(n)]
    if limit and limit < len(cohort):
        random.seed(seed)
        cohort = random.sample(cohort, limit)
    return cohort


def _iter_judgeable(
    cohort: list[tuple[str, str]], prep_dir: Path
) -> tuple[list[str], list[str], list[str], dict]:
    """Build the (gene, claim, abstract) triples for the Prometheus judge.

    Returns (g_list, claims, abstracts_ref, det) where det tallies the
    deterministic verdicts (UNCITED, ABSTRACT_MISSING, CONFABULATED).
    """
    det = {UNCITED: 0, ABSTRACT_MISSING: 0, CONFABULATED: 0}
    g_list, claims, abstracts_ref = [], [], []
    for gene, narrative in cohort:
        corpus = load_corpus(gene, prep_dir=prep_dir)
        if not corpus:
            continue
        abstracts = parse_corpus_abstracts(corpus)
        shown = corpus_pmids(corpus)
        for c in split_claims(narrative):
            if not c.pmids:
                det[UNCITED] += 1
                continue
            cited = [abstracts[p] for p in c.pmids if p in abstracts]
            if cited:
                g_list.append(gene)
                claims.append(c.text)
                abstracts_ref.append("\n\n".join(cited))
            elif any(p in shown for p in c.pmids):
                det[ABSTRACT_MISSING] += 1
            else:
                det[CONFABULATED] += 1
    return g_list, claims, abstracts_ref, det


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=500)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tensor-parallel", type=int, default=2)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument("--prep-dir", type=Path, default=PREP_DIR)
    ap.add_argument("--out", type=Path, default=Path("results/faithfulness_eval"))
    args = ap.parse_args()

    limit = None if args.all else (args.limit or None)
    cohort = load_cohort(args.db, limit, args.seed)
    if not cohort:
        sys.exit("empty cohort")

    g_list, claims, abstracts_ref, det = _iter_judgeable(cohort, args.prep_dir)
    print(
        f"cohort {len(cohort)} genes | judgeable claims: {len(claims)} | "
        f"uncited: {det[UNCITED]} | abstract_missing: {det[ABSTRACT_MISSING]} | "
        f"confabulated: {det[CONFABULATED]}"
    )

    from prometheus_eval import PrometheusEval
    from prometheus_eval.prompts import ABSOLUTE_PROMPT, SCORE_RUBRIC_TEMPLATE
    from prometheus_eval.vllm import VLLM

    score_rubric = SCORE_RUBRIC_TEMPLATE.format(
        criteria=_CRITERIA,
        score1_description=_SCORE_DESCS[1],
        score2_description=_SCORE_DESCS[2],
        score3_description=_SCORE_DESCS[3],
        score4_description=_SCORE_DESCS[4],
        score5_description=_SCORE_DESCS[5],
    )
    model = VLLM(model=args.model, tensor_parallel_size=args.tensor_parallel)
    judge = PrometheusEval(model=model, absolute_grade_template=ABSOLUTE_PROMPT)
    feedbacks, scores = judge.absolute_grade(
        instructions=[_INSTRUCTION.format(gene=g) for g in g_list],
        responses=claims,
        rubric=score_rubric,
        reference_answers=abstracts_ref,
    )

    rows = []
    counts: dict[str, int] = {SUPPORTED: 0, LOOSELY: 0, PARTIAL: 0, UNSUPPORTED: 0, CONTRADICTED: 0}
    for gene, claim, score, feedback in zip(g_list, claims, scores, feedbacks):
        verdict = _verdict_for_score(int(score))
        counts[verdict] = counts.get(verdict, 0) + 1
        rows.append({"gene": gene, "claim": claim, "score": int(score),
                     "verdict": verdict, "feedback": feedback})

    judged = sum(counts.values())
    faithful_n = counts[SUPPORTED] + counts[LOOSELY]
    headline = {
        "5": counts[SUPPORTED],
        "4": counts[LOOSELY],
        "3": counts[PARTIAL],
        "2": counts[UNSUPPORTED],
        "1": counts[CONTRADICTED],
    }
    summary = {
        "genes": len(cohort),
        "judged_claims": judged,
        "deterministic": det,
        "counts": counts,
        "headline": headline,
        "faithfulness_rate": (faithful_n / judged) if judged else None,
        "mean_score": (sum(r["score"] for r in rows) / judged) if judged else None,
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2))
    with open(args.out / "claims.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "score", "verdict", "claim"])
        for r in rows:
            w.writerow([r["gene"], r["score"], r["verdict"], r["claim"]])
    (args.out / "claims_full.json").write_text(json.dumps(rows, indent=2))

    print(json.dumps(summary, indent=2))
    print(f"wrote -> {args.out}/")


if __name__ == "__main__":
    main()
