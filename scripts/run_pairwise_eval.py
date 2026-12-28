"""Run the Affinage-vs-opponent pairwise and mechanistic evaluation with Qwen3.

Loads a cohort of genes that have BOTH a real Affinage narrative and an
opponent text (UniProt function comment or baseline narrative), judges each pair
in both orderings (blind + position-swapped) via Qwen3 (vLLM with prefix caching),
adjudicates with the swap-robust rule in affinage.eval_pairwise, and writes
per-gene verdicts + an aggregate win/tie/loss.

GPU only — runs under scripts/eval_qwen_pairwise.sbatch (single L40S / 48 GB GPU).

Two intended invocation patterns:

  (a) Cohort vs UniProt — for the 100-gene gate + the full genome:
        python scripts/run_pairwise_eval.py --db results/100_gene.db \\
            --reference uniprot --reference-db results/affinage.db \\
            --out results/cohort/pairwise_vs_uniprot

  (b) Length-matched control or mechanism-only claim decomposition:
        python scripts/run_pairwise_eval.py --all --chunk-size 500 \\
            --length-match --out results/pairwise_lenmatch
        python scripts/run_pairwise_eval.py --all --chunk-size 500 \\
            --mechanistic --out results/pairwise_mech
"""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path

from affinage.db import DB_PATH

# Affinage narratives that are refusals are not annotations — exclude them.
from affinage.eval.cohort import is_refusal, sample_cohort
from affinage.eval_pairwise import (
    PAIRWISE_RUBRIC,
    TIE,
    adjudicate,
    aggregate,
    build_pairs,
)
from affinage.eval_qwen import DEFAULT_QWEN_MODEL, length_match_pair
from affinage.uniprot_text import load_uniprot_function_text

DEFAULT_MODEL = DEFAULT_QWEN_MODEL


def _load_uniprot_text(uni_path: Path) -> dict[str, str]:
    """UniProt function text by gene, length > 60 (gene_uniprot or prefetch fallback)."""
    return load_uniprot_function_text(uni_path, min_len=61)


def load_cohort(
    db_path: Path,
    reference: str,
    reference_db_path: Path,
    limit: int | None,
    seed: int,
    uniprot_db: Path | None = None,
) -> list[tuple[str, str, str]]:
    """Return [(gene, candidate_narrative, opponent_text), ...].

    candidate_narrative: gene_mechanistic_narrative.mechanistic_narrative from
        db_path, length > 100, not a refusal.
    opponent_text:
        - reference="uniprot": gene_uniprot.function_text from *uniprot_db*
          (falls back to reference_db_path when uniprot_db is None), length > 60
        - reference="baseline": gene_mechanistic_narrative.mechanistic_narrative
          from reference_db_path, length > 100, NOT a refusal

    The uniprot_db split lets ablation variant DBs (which lack gene_uniprot)
    borrow UniProt text from the main genome-wide DB (e.g. results/affinage.db)
    without having to copy the table into every variant DB.

    Two SELECTs (one per DB), both mode=ro, merged by gene (inner-join in Python).
    """
    cand_con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    cand_rows = cand_con.execute(
        "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
        "WHERE length(mechanistic_narrative) > 100"
    ).fetchall()
    cand_con.close()
    candidates: dict[str, str] = {g: n for g, n in cand_rows if not is_refusal(n)}

    if reference == "baseline":
        ref_con = sqlite3.connect(f"file:{reference_db_path}?mode=ro", uri=True)
        try:
            ref_rows = ref_con.execute(
                "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
                "WHERE length(mechanistic_narrative) > 100"
            ).fetchall()
            opponents: dict[str, str] = {g: n for g, n in ref_rows if not is_refusal(n)}
        except sqlite3.OperationalError as exc:
            sys.exit(
                f"reference DB {reference_db_path} missing required table "
                f"(--reference={reference}) — pass --reference-db pointing at a DB "
                f"that has it (e.g. results/affinage.db). underlying error: {exc}"
            )
        finally:
            ref_con.close()
    else:
        # "uniprot": function text from uniprot_db (or reference_db_path),
        # gene_uniprot table preferred, prefetch_data_json fallback.
        uni_path = uniprot_db if uniprot_db is not None else reference_db_path
        opponents = _load_uniprot_text(uni_path)
        if not opponents:
            sys.exit(
                f"reference DB {uni_path} has no UniProt text (no gene_uniprot table "
                "and no prefetch_data_json -> uniprot.function) — pass --reference-db "
                "pointing at a DB that has it (e.g. results/affinage.db)."
            )

    cohort = [(g, candidates[g], opponents[g]) for g in candidates if g in opponents]
    return sample_cohort(cohort, limit, seed)


def _judge_chunk(judge, chunk: list[tuple[str, str, str]]) -> list[dict]:
    """Grade one list of (gene, aff, uni) -> per-gene result dicts.

    Shared by the chunked and non-chunked paths so adjudication never diverges.
    """
    pairs_by_gene: dict[str, tuple] = {}
    instructions: list[str] = []
    resp_a: list[str] = []
    resp_b: list[str] = []
    index: list[tuple[str, str]] = []
    for gene, aff, uni in chunk:
        ab, ba = build_pairs(gene, aff, uni)
        pairs_by_gene[gene] = (ab, ba)
        for tag, p in (("ab", ab), ("ba", ba)):
            instructions.append(p.instruction)
            resp_a.append(p.response_a)
            resp_b.append(p.response_b)
            index.append((gene, tag))

    feedbacks, scores = judge.relative_grade(
        instructions=instructions,
        responses_A=resp_a,
        responses_B=resp_b,
        rubric=PAIRWISE_RUBRIC,
        reference_answers=None,
    )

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
    return results


def _write_outputs(out: Path, results: list[dict]) -> dict:
    """Write summary.json/verdicts.csv/feedbacks.json; return the aggregate."""
    agg = aggregate(results)
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(agg, indent=2))
    with open(out / "verdicts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "verdict", "pick_ab", "pick_ba"])
        for r in results:
            w.writerow([r["gene"], r["verdict"], r["pick_ab"], r["pick_ba"]])
    (out / "feedbacks.json").write_text(json.dumps(results, indent=2))
    return agg


def run_pairwise(
    judge,
    db: Path,
    out: Path,
    reference: str = "uniprot",
    reference_db: Path | None = None,
    limit: int | None = 500,
    seed: int = 0,
    uniprot_db: Path | None = None,
    chunk_size: int = 0,
    genes_subset: set[str] | None = None,
    length_match: bool = False,
) -> dict:
    """Score pairwise comparisons for all genes in *db* using a pre-built *judge*.

    Separating data-prep and scoring from model construction lets the
    consolidated runner load VLLM once and call this for each comparison.

    *reference* is "uniprot" (opponent from gene_uniprot.function_text) or
    "baseline" (opponent from gene_mechanistic_narrative in *reference_db*).
    When *reference_db* is None it defaults to *db* (single-DB invocation).

    *uniprot_db* overrides where gene_uniprot.function_text is read from when
    reference="uniprot".  Useful when the candidate DB (e.g. an ablation variant)
    lacks a gene_uniprot table and the text must come from the main genome-wide DB
    (e.g. results/affinage.db).  When None, falls back to reference_db (or db).

    *chunk_size* > 0 enables resumable mode: the cohort is sorted by gene and
    judged in chunks, checkpointing all three output files after each chunk and
    skipping genes already present in *out*/feedbacks.json on entry. chunk_size=0
    keeps the single-batch path (byte-for-byte identical output).

    Returns the aggregate summary dict (also written to *out*/summary.json).
    """
    ref_db = reference_db if reference_db is not None else db
    cohort = load_cohort(db, reference, ref_db, limit, seed, uniprot_db=uniprot_db)
    if genes_subset is not None:
        cohort = [t for t in cohort if t[0] in genes_subset]
    if length_match:
        cohort = [(g, *length_match_pair(aff, opp)) for g, aff, opp in cohort]
    if not cohort:
        if reference == "baseline":
            raise ValueError(
                f"empty cohort — check {db} has narratives and "
                f"{ref_db} has baseline narratives (gene_mechanistic_narrative)"
            )
        else:
            raise ValueError(
                f"empty cohort — check {db} has narratives and "
                f"{ref_db} has gene_uniprot.function_text"
            )
    print(f"cohort: {len(cohort)} genes ({len(cohort) * 2} judgements, both orderings)")

    if chunk_size <= 0:
        results = _judge_chunk(judge, cohort)
        agg = _write_outputs(out, results)
        print(json.dumps(agg, indent=2))
        print(f"wrote -> {out}/ (summary.json, verdicts.csv, feedbacks.json)")
        return agg

    # Resumable: stable order, recover prior results, judge the rest per chunk.
    cohort = sorted(cohort, key=lambda t: t[0])
    results: list[dict] = []
    done: set[str] = set()
    fb_path = out / "feedbacks.json"
    if fb_path.exists():
        try:
            prior = json.loads(fb_path.read_text())
            results = [r for r in prior if isinstance(r, dict) and "gene" in r]
            done = {r["gene"] for r in results}
        except (json.JSONDecodeError, OSError):
            results, done = [], set()
    if done:
        print(f"resume: {len(done)} genes already judged, skipping")

    remaining = [t for t in cohort if t[0] not in done]
    chunks = [remaining[i : i + chunk_size] for i in range(0, len(remaining), chunk_size)]
    for k, chunk in enumerate(chunks, 1):
        results.extend(_judge_chunk(judge, chunk))
        agg = _write_outputs(out, results)
        print(f"chunk {k}/{len(chunks)}: +{len(chunk)} genes, total {len(results)}/{len(cohort)}")

    agg = _write_outputs(out, results)
    print(json.dumps(agg, indent=2))
    print(f"wrote -> {out}/ (summary.json, verdicts.csv, feedbacks.json)")
    return agg


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=500, help="sample N genes (0/--all = all)")
    ap.add_argument("--all", action="store_true", help="use the full cohort")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tensor-parallel", type=int, default=1)
    ap.add_argument(
        "--lora-path",
        type=str,
        default=None,
        help="optional PEFT LoRA adapter directory for pairwise grading",
    )
    ap.add_argument(
        "--length-match",
        action="store_true",
        help="trim longer text at sentence boundaries to match word count",
    )
    ap.add_argument(
        "--mechanistic",
        action="store_true",
        help="also write mechanism-only claim decomposition (mechanistic_claims.jsonl)",
    )
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument("--reference", choices=["uniprot", "baseline"], default="uniprot")
    ap.add_argument("--reference-db", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("results/pairwise_eval"))
    ap.add_argument(
        "--chunk-size",
        type=int,
        default=0,
        help="resumable mode: judge in chunks of N genes, checkpointing each (0 = single batch)",
    )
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

    # Local Qwen3 vLLM judge (GPU). Imported lazily so the module imports
    # cleanly on login/CPU nodes without vLLM installed.
    from affinage.eval_qwen import QwenVLLMJudge

    judge = QwenVLLMJudge(
        model=args.model,
        tensor_parallel_size=args.tensor_parallel,
        lora_path=args.lora_path,
    )

    try:
        run_pairwise(
            judge,
            args.db,
            args.out,
            reference=args.reference,
            reference_db=args.reference_db,
            limit=limit,
            seed=args.seed,
            chunk_size=args.chunk_size,
            genes_subset=subset,
            length_match=args.length_match,
        )
        if args.mechanistic:
            ref_db = args.reference_db if args.reference_db is not None else args.db
            cohort = load_cohort(args.db, args.reference, ref_db, limit, args.seed)
            if subset is not None:
                cohort = [t for t in cohort if t[0] in subset]
            mech_path = args.out / "mechanistic_claims.jsonl"
            args.out.mkdir(parents=True, exist_ok=True)
            step = args.chunk_size or len(cohort)
            with mech_path.open("w") as f:
                for i0 in range(0, len(cohort), max(1, step)):
                    for row in judge.audit_mechanistic_claims(cohort[i0 : i0 + step]):
                        f.write(json.dumps(row) + "\n")
            print(f"wrote -> {mech_path}")
    except ValueError as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()
