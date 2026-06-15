"""Genome-scale claim-level faithfulness scoring with Prometheus-8x7b.

The cohort runner (scripts/run_faithfulness_eval.py :: run_faithfulness) scores a
whole DB in a single monolithic batch with no checkpointing — fine for 100–500
genes, but a ~19k-gene genome run is a multi-hour job that must survive
preemption/requeue. This runner wraps the *exact* cohort scoring logic
(imported from run_faithfulness_eval — no reimplementation, so verdicts stay
identical) in a sorted, chunked, resumable loop, mirroring run_pairwise's
--chunk-size design: sort genes, recover already-scored genes from the on-disk
checkpoint, judge the rest one chunk at a time, and rewrite all outputs after
every chunk.

The per-gene granularity matters: chunking by gene (not by claim) keeps each
gene's deterministic verdicts and the two-pass per-citation re-score intact
within a chunk, and lets resume skip only fully-scored genes.

GPU only — runs under scripts/eval_prometheus_genome_faith.sbatch (A100 x2,
bf16, tensor-parallel=2), the same judge config as the genome pairwise job so
the faithfulness numbers are directly comparable.

    python scripts/run_faithfulness_genome.py --all --chunk-size 2000
    python scripts/run_faithfulness_genome.py --limit 200 --chunk-size 100   # smoke
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from run_faithfulness_eval import (
    _INSTRUCTION,
    DEFAULT_MODEL,
    _build_score_rubric,
    _iter_judgeable,
)

from affinage.db import DB_PATH
from affinage.eval.cohort import read_narratives
from affinage.eval_faithfulness import (
    CONTRADICTED,
    PREP_DIR,
    SUPPORTED,
    UNSUPPORTED,
    _verdict_for_score,
)

# Deterministic-verdict keys accumulated across chunks (match _iter_judgeable's det).
_DET_KEYS = ("uncited", "abstract_missing", "confabulated", "gap_statement")


def load_genes(db_path: Path) -> list[tuple[str, str]]:
    """All (gene, narrative) with a real narrative (>100 chars, not a refusal),
    sorted by gene for a stable, resumable chunk order."""
    return sorted(read_narratives(db_path), key=lambda t: t[0])


def _score_chunk(
    judge: "PrometheusEval",  # type: ignore[name-defined]  # noqa: F821
    chunk: list[tuple[str, str]],
    prep_dir: Path,
    score_rubric: str,
    two_pass: bool,
) -> tuple[list[dict], dict, int]:
    """Score one chunk of genes. Returns (rows, det_counts, rescued).

    This is the cohort pass-1 + pass-2 logic from run_faithfulness, applied to a
    chunk so the whole genome does not have to live in one judge batch. Genes
    with no judgeable cited claims contribute only deterministic counts (no rows).
    """
    g_list, claims, abstracts_ref, alias_list, cited_list, det = _iter_judgeable(chunk, prep_dir)
    if not claims:
        return [], det, 0

    instructions = [_INSTRUCTION.format(gene=g, aliases=a) for g, a in zip(g_list, alias_list)]
    _feedbacks, scores = judge.absolute_grade(
        instructions=instructions,
        responses=claims,
        rubric=score_rubric,
        reference_answers=abstracts_ref,
    )
    scores = [int(s) for s in scores]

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

    rows = [
        {"gene": g, "claim": c, "score": int(s), "verdict": _verdict_for_score(int(s))}
        for g, c, s in zip(g_list, claims, scores)
    ]
    return rows, det, rescued


def _aggregate(rows: list[dict], det_total: dict, rescued_total: int, n_genes: int) -> dict:
    """Same summary shape as the cohort runner, computed over all accumulated rows."""
    counts: dict[str, int] = {SUPPORTED: 0, UNSUPPORTED: 0, CONTRADICTED: 0}
    raw_scores: dict[str, int] = {"1": 0, "2": 0, "3": 0, "4": 0, "5": 0}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
        raw_scores[str(r["score"])] = raw_scores.get(str(r["score"]), 0) + 1
    judged = sum(counts.values())
    supported_n = counts[SUPPORTED]
    defect_n = counts[UNSUPPORTED] + counts[CONTRADICTED]
    return {
        "genes": n_genes,
        "judged_claims": judged,
        "deterministic": det_total,
        "counts": counts,
        "raw_score_distribution": raw_scores,
        "two_pass": True,
        "rescued_by_per_citation": rescued_total,
        "faithfulness_rate": (supported_n / judged) if judged else None,
        "defect_rate": (defect_n / judged) if judged else None,
        "mean_score": (sum(r["score"] for r in rows) / judged) if judged else None,
    }


def _write_outputs(
    out: Path, rows: list[dict], det_total: dict, rescued_total: int, n_genes: int
) -> dict:
    """Checkpoint claims_full.json (resume source) + claims.csv + summary.json."""
    out.mkdir(parents=True, exist_ok=True)
    summary = _aggregate(rows, det_total, rescued_total, n_genes)
    # claims_full.json is the resume source-of-truth; it also carries the running
    # deterministic tallies so a resumed run does not double-count or lose them.
    (out / "claims_full.json").write_text(
        json.dumps({"rows": rows, "deterministic": det_total, "rescued": rescued_total}, indent=2)
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    with open(out / "claims.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "score", "verdict", "claim"])
        for r in rows:
            w.writerow([r["gene"], r["score"], r["verdict"], r["claim"]])
    return summary


def _load_checkpoint(out: Path) -> tuple[list[dict], dict, int, set[str]]:
    """Recover (rows, det_total, rescued_total, done_genes) from a prior run."""
    path = out / "claims_full.json"
    rows: list[dict] = []
    det_total = {k: 0 for k in _DET_KEYS}
    rescued_total = 0
    if not path.exists():
        return rows, det_total, rescued_total, set()
    try:
        data = json.loads(path.read_text())
    except (json.JSONDecodeError, OSError):
        return [], {k: 0 for k in _DET_KEYS}, 0, set()
    rows = [r for r in data.get("rows", []) if isinstance(r, dict) and "gene" in r]
    for k in _DET_KEYS:
        det_total[k] = int(data.get("deterministic", {}).get(k, 0))
    rescued_total = int(data.get("rescued", 0))
    done = {r["gene"] for r in rows}
    return rows, det_total, rescued_total, done


def run_genome_faithfulness(
    judge: "PrometheusEval",  # type: ignore[name-defined]  # noqa: F821
    db: Path,
    prep_dir: Path,
    out: Path,
    limit: int | None,
    chunk_size: int,
    two_pass: bool = True,
    genes_subset: set[str] | None = None,
) -> dict:
    genes = load_genes(db)
    if not genes:
        raise ValueError(f"no narratives in {db}")
    if genes_subset is not None:
        genes = [(g, n) for (g, n) in genes if g in genes_subset]
    if limit and limit < len(genes):
        genes = genes[:limit]
    n_genes = len(genes)

    rows, det_total, rescued_total, done = _load_checkpoint(out)
    # Resume guard: a checkpoint row whose gene is not in this run's gene set
    # (e.g. limit shrank) is dropped from the done-set so the set is consistent.
    valid_genes = {g for g, _ in genes}
    if done - valid_genes:
        rows = [r for r in rows if r["gene"] in valid_genes]
        done = {r["gene"] for r in rows}
    if done:
        print(f"resume: {len(done)} genes already scored, {len(rows)} claim-rows recovered")

    remaining = [(g, n) for (g, n) in genes if g not in done]
    chunks = [remaining[i : i + chunk_size] for i in range(0, len(remaining), chunk_size)]
    print(
        f"genome faithfulness: {n_genes} genes total | {len(remaining)} to score "
        f"in {len(chunks)} chunk(s) of {chunk_size}"
    )

    score_rubric = _build_score_rubric()
    for k, chunk in enumerate(chunks, 1):
        c_rows, c_det, c_rescued = _score_chunk(judge, chunk, prep_dir, score_rubric, two_pass)
        rows.extend(c_rows)
        for key in _DET_KEYS:
            det_total[key] = det_total.get(key, 0) + c_det.get(key, 0)
        rescued_total += c_rescued
        summary = _write_outputs(out, rows, det_total, rescued_total, n_genes)
        print(
            f"chunk {k}/{len(chunks)}: +{len(chunk)} genes (+{len(c_rows)} claims) | "
            f"judged so far {summary['judged_claims']} | "
            f"defect_rate {summary['defect_rate']}"
        )

    summary = _write_outputs(out, rows, det_total, rescued_total, n_genes)
    print(json.dumps(summary, indent=2))
    print(f"wrote -> {out}/ (summary.json, claims.csv, claims_full.json)")
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--limit", type=int, default=500, help="first N genes (0/--all = all)")
    ap.add_argument("--all", action="store_true", help="score every gene in the DB")
    ap.add_argument("--chunk-size", type=int, default=2000, help="genes per checkpoint")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tensor-parallel", type=int, default=2)
    ap.add_argument("--quantization", default=None, help="vLLM quant (e.g. fp8); None = bf16")
    ap.add_argument("--gpu-memory-utilization", type=float, default=None)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument("--prep-dir", type=Path, default=PREP_DIR)
    ap.add_argument("--out", type=Path, default=Path("results/genome/faithfulness_genome"))
    ap.add_argument(
        "--gene-file",
        type=Path,
        default=None,
        help="score only the genes listed (one per line) in this file",
    )
    args = ap.parse_args()

    limit = None if args.all else (args.limit or None)
    subset = None
    if args.gene_file:
        subset = {ln.strip() for ln in args.gene_file.read_text().splitlines() if ln.strip()}
        limit = None  # score every gene in the subset

    from prometheus_eval import PrometheusEval
    from prometheus_eval.prompts import ABSOLUTE_PROMPT
    from prometheus_eval.vllm import VLLM

    vllm_kwargs: dict = {"tensor_parallel_size": args.tensor_parallel}
    if args.quantization:
        vllm_kwargs["quantization"] = args.quantization
    if args.gpu_memory_utilization is not None:
        vllm_kwargs["gpu_memory_utilization"] = args.gpu_memory_utilization
    model = VLLM(model=args.model, **vllm_kwargs)
    judge = PrometheusEval(model=model, absolute_grade_template=ABSOLUTE_PROMPT)

    try:
        run_genome_faithfulness(
            judge,
            args.db,
            args.prep_dir,
            args.out,
            limit=limit,
            chunk_size=args.chunk_size,
            genes_subset=subset,
        )
    except ValueError as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()
