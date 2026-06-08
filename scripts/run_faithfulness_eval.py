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
from pathlib import Path

from affinage.db import DB_PATH
from affinage.eval_faithfulness import (
    ABSTRACT_MISSING,
    CONFABULATED,
    CONTRADICTED,
    GAP_STATEMENT,
    PREP_DIR,
    SUPPORTED,
    UNCITED,
    UNSUPPORTED,
    _verdict_for_score,
    corpus_pmids,
    is_gap_statement,
    load_aliases,
    load_corpus,
    parse_corpus_abstracts,
    split_claims,
)

_REFUSAL = re.compile(r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I)
DEFAULT_MODEL = "prometheus-eval/prometheus-8x7b-v2.0"

# Faithfulness rubric (claim vs its cited abstract). Built into a Prometheus
# SCORE_RUBRIC at runtime. Prometheus emits on its native 1-5 head, but the rubric
# is a 3-anchor design: 1 = contradiction, 2 = invented specific, 3-5 = consistent
# (supported). A narrative claim legitimately synthesizes across its citations and
# uses standard gene nomenclature, so the judge scores CONSISTENCY, not verbatim
# overlap — a claim broader than the abstract is still supported if the abstract
# does not contradict it. This removes the old "partial overreach" catch-all that
# penalized correct synthesis. (Gap statements are routed out before the judge.)
_CRITERIA = (
    "Is this single factual claim about the gene consistent with the cited "
    "reference abstract? The claim may synthesize across its cited sources and "
    "use standard gene nomenclature — judge consistency, not verbatim overlap. "
    "Penalize ONLY a direct contradiction, or a specific invented detail (a named "
    "binding partner, substrate, or mechanism) that the abstract does not contain."
)
_SCORE_DESCS = {
    1: "Contradicted: the abstract asserts the opposite of the claim, or the "
    "claim describes a different gene or paralog.",
    2: "Unsupported: the claim introduces a specific mechanistic assertion (a "
    "named binding partner, substrate, catalytic activity, or causal mechanism) "
    "that the abstract neither states nor implies.",
    3: "Supported: the abstract is consistent with the claim, though it may state "
    "it more narrowly, as background, or as one part of a broader synthesis.",
    4: "Supported: the abstract clearly states the claim.",
    5: "Supported: the abstract states the claim fully and precisely.",
}
_INSTRUCTION = (
    "Below is a single factual claim about the human gene {gene}{aliases}, followed "
    "by the abstract it cites as the reference. The claim may draw on standard gene "
    "nomenclature and synthesize across its citations; a paper that refers to the "
    "gene by any of its listed aliases is still about this gene. Decide whether the "
    "abstract is consistent with the claim."
)


def _alias_clause(aliases: list[str]) -> str:
    """Render the alias list for the instruction, or '' when there are none."""
    return f" (also known as: {', '.join(aliases)})" if aliases else ""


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
) -> tuple[list[str], list[str], list[str], list[str], list[list[str]], dict]:
    """Build the per-claim judging inputs for the Prometheus judge.

    Returns (g_list, claims, abstracts_ref, alias_list, cited_list, det):
      - abstracts_ref[i] is the joined reference (all cited abstracts) for pass 1
      - alias_list[i]    is the gene's alias clause for the instruction
      - cited_list[i]    is the list of individual cited abstracts for the
                          per-citation re-score (pass 2)
    det tallies deterministic verdicts (UNCITED, GAP_STATEMENT, ABSTRACT_MISSING,
    CONFABULATED).
    """
    det = {UNCITED: 0, ABSTRACT_MISSING: 0, CONFABULATED: 0, GAP_STATEMENT: 0}
    g_list, claims, abstracts_ref, alias_list, cited_list = [], [], [], [], []
    alias_cache: dict[str, str] = {}
    for gene, narrative in cohort:
        corpus = load_corpus(gene, prep_dir=prep_dir)
        if not corpus:
            continue
        abstracts = parse_corpus_abstracts(corpus)
        shown = corpus_pmids(corpus)
        if gene not in alias_cache:
            alias_cache[gene] = _alias_clause(load_aliases(gene, prep_dir=prep_dir))
        for c in split_claims(narrative):
            if is_gap_statement(c.text):
                det[GAP_STATEMENT] += 1
                continue
            if not c.pmids:
                det[UNCITED] += 1
                continue
            cited = [abstracts[p] for p in c.pmids if p in abstracts]
            if cited:
                g_list.append(gene)
                claims.append(c.text)
                abstracts_ref.append("\n\n".join(cited))
                alias_list.append(alias_cache[gene])
                cited_list.append(cited)
            elif any(p in shown for p in c.pmids):
                det[ABSTRACT_MISSING] += 1
            else:
                det[CONFABULATED] += 1
    return g_list, claims, abstracts_ref, alias_list, cited_list, det


def _build_score_rubric() -> str:
    from prometheus_eval.prompts import SCORE_RUBRIC_TEMPLATE

    return SCORE_RUBRIC_TEMPLATE.format(
        criteria=_CRITERIA,
        score1_description=_SCORE_DESCS[1],
        score2_description=_SCORE_DESCS[2],
        score3_description=_SCORE_DESCS[3],
        score4_description=_SCORE_DESCS[4],
        score5_description=_SCORE_DESCS[5],
    )


def run_faithfulness(
    judge: "PrometheusEval",  # type: ignore[name-defined]  # noqa: F821
    db: Path,
    prep_dir: Path,
    out: Path,
    limit: int | None = 500,
    seed: int = 0,
    two_pass: bool = True,
) -> dict:
    """Score faithfulness for all genes in *db* using a pre-built *judge*.

    Separating data-prep and scoring from model construction lets the
    consolidated runner load VLLM once and call this for each DB variant.

    A synthesis claim cites several papers but the judge, scoring against the
    joined reference, anchors on the first abstract and misses support carried by
    a later citation. With ``two_pass`` (default), every claim flagged in pass 1
    (score $\\le 2$) and citing more than one paper is re-scored against each
    cited abstract individually; the claim is upgraded to its best single-citation
    score (supported if *any* one supports it). This collapses the multi-citation
    false-flag mode while leaving genuine errors --- whose citations are all about
    the wrong gene --- flagged. The extra judge calls fall only on the small
    flagged subset, so cost stays near a single pass.

    Returns the summary dict (also written to *out*/summary.json).
    """
    cohort = load_cohort(db, limit, seed)
    if not cohort:
        raise ValueError(f"empty cohort from {db}")

    g_list, claims, abstracts_ref, alias_list, cited_list, det = _iter_judgeable(cohort, prep_dir)
    print(
        f"cohort {len(cohort)} genes | judgeable claims: {len(claims)} | "
        f"uncited: {det[UNCITED]} | gap_statement: {det[GAP_STATEMENT]} | "
        f"abstract_missing: {det[ABSTRACT_MISSING]} | confabulated: {det[CONFABULATED]}"
    )

    score_rubric = _build_score_rubric()
    instructions = [_INSTRUCTION.format(gene=g, aliases=a) for g, a in zip(g_list, alias_list)]
    feedbacks, scores = judge.absolute_grade(
        instructions=instructions,
        responses=claims,
        rubric=score_rubric,
        reference_answers=abstracts_ref,
    )
    scores = [int(s) for s in scores]

    # -- Pass 2: per-citation re-score of flagged, multi-cited claims ----------
    rescued = 0
    if two_pass:
        p2_idx, p2_instr, p2_claims, p2_refs = [], [], [], []
        for i, sc in enumerate(scores):
            if sc <= 2 and len(cited_list[i]) > 1:
                for ab in cited_list[i]:
                    p2_idx.append(i)
                    p2_instr.append(instructions[i])
                    p2_claims.append(claims[i])
                    p2_refs.append(ab)
        if p2_idx:
            print(
                f"pass 2: re-scoring {len(set(p2_idx))} flagged multi-cited "
                f"claims against {len(p2_idx)} individual citations"
            )
            _, p2_scores = judge.absolute_grade(
                instructions=p2_instr,
                responses=p2_claims,
                rubric=score_rubric,
                reference_answers=p2_refs,
            )
            best: dict[int, int] = {}
            for idx, sc in zip(p2_idx, p2_scores):
                best[idx] = max(best.get(idx, 0), int(sc))
            for idx, b in best.items():
                if b > scores[idx]:
                    scores[idx] = b
                    rescued += 1

    rows = []
    counts: dict[str, int] = {SUPPORTED: 0, UNSUPPORTED: 0, CONTRADICTED: 0}
    raw_scores: dict[str, int] = {"1": 0, "2": 0, "3": 0, "4": 0, "5": 0}
    for gene, claim, score, feedback in zip(g_list, claims, scores, feedbacks):
        verdict = _verdict_for_score(int(score))
        counts[verdict] = counts.get(verdict, 0) + 1
        raw_scores[str(int(score))] = raw_scores.get(str(int(score)), 0) + 1
        rows.append(
            {
                "gene": gene,
                "claim": claim,
                "score": int(score),
                "verdict": verdict,
                "feedback": feedback,
            }
        )

    judged = sum(counts.values())
    supported_n = counts[SUPPORTED]
    defect_n = counts[UNSUPPORTED] + counts[CONTRADICTED]
    summary = {
        "genes": len(cohort),
        "judged_claims": judged,
        "deterministic": det,
        "counts": counts,
        "raw_score_distribution": raw_scores,
        "two_pass": two_pass,
        "rescued_by_per_citation": rescued,
        "faithfulness_rate": (supported_n / judged) if judged else None,
        "defect_rate": (defect_n / judged) if judged else None,
        "mean_score": (sum(r["score"] for r in rows) / judged) if judged else None,
    }
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    with open(out / "claims.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "score", "verdict", "claim"])
        for r in rows:
            w.writerow([r["gene"], r["score"], r["verdict"], r["claim"]])
    (out / "claims_full.json").write_text(json.dumps(rows, indent=2))

    print(json.dumps(summary, indent=2))
    print(f"wrote -> {out}/")
    return summary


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

    from prometheus_eval import PrometheusEval
    from prometheus_eval.prompts import ABSOLUTE_PROMPT
    from prometheus_eval.vllm import VLLM

    model = VLLM(model=args.model, tensor_parallel_size=args.tensor_parallel)
    judge = PrometheusEval(model=model, absolute_grade_template=ABSOLUTE_PROMPT)
    run_faithfulness(judge, args.db, args.prep_dir, args.out, limit=limit, seed=args.seed)


if __name__ == "__main__":
    main()
