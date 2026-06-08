"""Consolidated Prometheus-8x7b eval runner.

Loads VLLM **once**, builds a single PrometheusEval judge, and runs every
comparison in sequence.  The comparison matrix is generated programmatically
from the variant list — do not hand-edit individual entries.

Axes
----
  Axis 1 — FAITHFULNESS (absolute; claims vs the corpus the model read)
  Axis 2a — PAIRWISE vs UniProt (relative; quality vs. reference DB function text)
  Axis 2b — PAIRWISE winning-vs-X (relative; winning combo as anchor)

RESUMABILITY
  Before running a comparison the runner checks whether its output
  ``summary.json`` already exists **and** is valid:
    - faithfulness: valid when ``judged_claims > 0``
    - pairwise:     valid when ``n > 0``
  A summary.json that exists but is invalid (e.g. the buggy full-text run that
  completed with judged_claims==0) is NOT treated as done and will be re-run.
  Print "[skip] <name> (already complete)" for every skipped comparison.

Usage
-----
    # all comparisons, up to 500 genes each
    python scripts/run_prometheus_all.py

    # subset by name
    python scripts/run_prometheus_all.py --only faithfulness_abstract pairwise_winning_vs_fulltext

    # dry-run: print the comparison list without loading the model
    python scripts/run_prometheus_all.py --dry-run

    # quick smoke test on 10 genes
    python scripts/run_prometheus_all.py --limit 10

Prereqs: scripts/setup_eval_env.sh has built affinage_eval and downloaded
the weights.  Submit via scripts/eval_prometheus_all_a6000.sbatch (A6000 x2).
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from affinage.bucket_manifest import (
    ABLATION_VARIANTS,
    UNIPROT_SOURCE_DB,
    Bucket,
    cohort_manifest,
    faithfulness_buckets,
    non_winning_buckets,
    winning_bucket,
)
from affinage.bucket_manifest import (
    faithfulness_comparison_name as _faith_name,
)
from affinage.bucket_manifest import (
    uniprot_comparison_name as _uniprot_name,
)
from affinage.bucket_manifest import (
    winning_vs_comparison_name as _winning_vs_name,
)

DEFAULT_MODEL = "prometheus-eval/prometheus-8x7b-v2.0"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

_RESULTS = Path("results")
_COHORT = _RESULTS / "cohort"
_ABLATION = _RESULTS / "ablation"

# UniProt source — genome-wide DB that has gene_uniprot.function_text for all genes.
# The ablation variant DBs (and 100_gene.db) do NOT contain gene_uniprot, so we
# always source UniProt text from the main genome-wide annotation DB.
_UNIPROT_SOURCE_DB = UNIPROT_SOURCE_DB

# Backward-compat alias: the variant list now lives in the bucket manifest.
_ABLATION_VARIANTS = ABLATION_VARIANTS


# ---------------------------------------------------------------------------
# Comparison descriptors
# ---------------------------------------------------------------------------


@dataclass
class FaithfulnessComparison:
    name: str
    db: Path
    prep_dir: Path
    out: Path
    label: str = ""


@dataclass
class PairwiseComparison:
    name: str
    db: Path
    out: Path
    reference: str = "uniprot"  # "uniprot" | "baseline"
    reference_db: Path | None = None
    uniprot_db: Path | None = None  # overrides UniProt source (see run_pairwise)
    label: str = ""


# ---------------------------------------------------------------------------
# Matrix builder
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Matrix builder
# ---------------------------------------------------------------------------
# Comparison-directory names come from affinage.bucket_manifest (the single
# source of truth shared with the Layer-3 aggregator), imported above as
# _faith_name / _uniprot_name / _winning_vs_name.


def _build_comparisons(
    manifest: list[Bucket] | None = None,
    uniprot_db: Path = _UNIPROT_SOURCE_DB,
) -> list[FaithfulnessComparison | PairwiseComparison]:
    """Generate the full two-axis evaluation matrix from the bucket manifest.

    Returns a stable, ordered list of comparisons:
      1. Axis 1 faithfulness:    every bucket except full-text (refs→intros)
      2. Axis 2a pairwise vs UniProt: every bucket
      3. Axis 2b pairwise winning-vs-X: winning as candidate vs every other bucket
    """
    if manifest is None:
        manifest = cohort_manifest()
    w = winning_bucket(manifest)
    comps: list[FaithfulnessComparison | PairwiseComparison] = []

    # -- Axis 1: FAITHFULNESS (full-text excluded — its references parse to the
    # paper's intro/PMC boilerplate, inflating "unsupported" as a measurement
    # artifact; full-text is compared on QUALITY ONLY via winning_vs_fulltext).
    for b in faithfulness_buckets(manifest):
        name = _faith_name(b)
        lbl = (
            "Faithfulness — abstract corpus (winning combo)"
            if b.role == "winning"
            else f"Faithfulness — ablation variant {b.label}"
        )
        comps.append(
            FaithfulnessComparison(
                name=name, db=b.db, prep_dir=b.prep_dir, out=_COHORT / name, label=lbl
            )
        )

    # -- Axis 2a: PAIRWISE vs UniProt (every bucket; UniProt text from affinage.db)
    for b in manifest:
        name = _uniprot_name(b)
        comps.append(
            PairwiseComparison(
                name=name,
                db=b.db,
                out=_COHORT / name,
                reference="uniprot",
                uniprot_db=uniprot_db,
                label=f"Pairwise — {b.label} narrative vs UniProt",
            )
        )

    # -- Axis 2b: PAIRWISE winning-vs-X (db=winning candidate, reference_db=X)
    for b in non_winning_buckets(manifest):
        name = _winning_vs_name(b)
        comps.append(
            PairwiseComparison(
                name=name,
                db=w.db,
                out=_COHORT / name,
                reference="baseline",
                reference_db=b.db,
                label=f"Pairwise — winning narrative vs {b.label}",
            )
        )

    return comps


COMPARISONS = _build_comparisons()


# ---------------------------------------------------------------------------
# Resumability helpers
# ---------------------------------------------------------------------------


def _is_faithfulness_done(out: Path) -> bool:
    """True iff out/summary.json exists and judged_claims > 0."""
    summary = out / "summary.json"
    if not summary.exists():
        return False
    try:
        data = json.loads(summary.read_text())
        return int(data.get("judged_claims", 0)) > 0
    except Exception:
        return False


def _is_pairwise_done(out: Path) -> bool:
    """True iff out/summary.json exists and n > 0."""
    summary = out / "summary.json"
    if not summary.exists():
        return False
    try:
        data = json.loads(summary.read_text())
        return int(data.get("n", 0)) > 0
    except Exception:
        return False


def _is_done(comp: FaithfulnessComparison | PairwiseComparison) -> bool:
    if isinstance(comp, FaithfulnessComparison):
        return _is_faithfulness_done(comp.out)
    return _is_pairwise_done(comp.out)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Run the full Prometheus eval matrix with a single VLLM load."
    )
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tensor-parallel", type=int, default=2)
    ap.add_argument(
        "--quantization",
        default=None,
        help="vLLM quantization method (e.g. fp8) to shrink the judge for smaller "
        "GPUs; None = full bf16. Forwarded to the underlying vllm.LLM.",
    )
    ap.add_argument(
        "--gpu-memory-utilization",
        type=float,
        default=None,
        help="vLLM gpu_memory_utilization override (e.g. 0.95 on tight VRAM).",
    )
    ap.add_argument("--limit", type=int, default=500, help="sample N genes per comparison")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--only",
        nargs="+",
        metavar="NAME",
        help="run only these comparison names (space-separated)",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="print the comparison list (name, type, db, prep/reference, out) and exit "
        "without loading the model",
    )
    args = ap.parse_args()

    names = {c.name for c in COMPARISONS}
    if args.only:
        unknown = set(args.only) - names
        if unknown:
            known_str = ", ".join(sorted(names))
            ap.error(f"unknown comparison(s): {', '.join(sorted(unknown))}. known: {known_str}")
    selected = [c for c in COMPARISONS if args.only is None or c.name in args.only]

    # -- Dry-run: print full matrix and exit ----------------------------------
    if args.dry_run:
        print(f"=== run_prometheus_all: {len(selected)} comparison(s) (dry-run) ===\n")
        for i, c in enumerate(selected, 1):
            done_marker = " [DONE]" if _is_done(c) else ""
            if isinstance(c, FaithfulnessComparison):
                print(
                    f"  [{i:02d}] {c.name}{done_marker}\n"
                    f"       type=faithfulness\n"
                    f"       db={c.db}\n"
                    f"       prep_dir={c.prep_dir}\n"
                    f"       out={c.out}"
                )
            else:
                ref_extra = f"\n       reference_db={c.reference_db}" if c.reference_db else ""
                uni_extra = f"\n       uniprot_db={c.uniprot_db}" if c.uniprot_db else ""
                print(
                    f"  [{i:02d}] {c.name}{done_marker}\n"
                    f"       type=pairwise\n"
                    f"       db={c.db}\n"
                    f"       reference={c.reference}{ref_extra}{uni_extra}\n"
                    f"       out={c.out}"
                )
            print()
        return

    print(f"=== run_prometheus_all: {len(selected)} comparison(s), limit={args.limit} ===")
    for c in selected:
        print(f"  {c.name}")
    print()

    # -- SINGLE model + judge load (GPU) --------------------------------------
    # Imported lazily so this file can be imported (and tested) without the
    # eval stack installed on the head node.
    from prometheus_eval import PrometheusEval
    from prometheus_eval.prompts import ABSOLUTE_PROMPT, RELATIVE_PROMPT
    from prometheus_eval.vllm import VLLM

    vllm_kwargs: dict[str, Any] = {"tensor_parallel_size": args.tensor_parallel}
    if args.quantization:
        vllm_kwargs["quantization"] = args.quantization
    if args.gpu_memory_utilization is not None:
        vllm_kwargs["gpu_memory_utilization"] = args.gpu_memory_utilization
    print(
        f"Loading VLLM model: {args.model} (tensor_parallel={args.tensor_parallel}"
        f"{', quant=' + args.quantization if args.quantization else ''}) …"
    )
    model = VLLM(model=args.model, **vllm_kwargs)
    judge = PrometheusEval(
        model=model,
        absolute_grade_template=ABSOLUTE_PROMPT,
        relative_grade_template=RELATIVE_PROMPT,
    )
    print("Model loaded.  Judge is shared across all comparisons.\n")
    # -------------------------------------------------------------------------

    from run_faithfulness_eval import run_faithfulness
    from run_pairwise_eval import run_pairwise

    results: dict[str, Any] = {}
    failures: list[str] = []
    n = len(selected)

    for idx, comp in enumerate(selected, 1):
        label = comp.label or comp.name
        print(f"{'=' * 72}")
        print(f"  [{idx}/{n}] {label}")
        print(f"{'=' * 72}")

        if _is_done(comp):
            print(f"[skip] {comp.name} (already complete)\n")
            continue

        try:
            if isinstance(comp, FaithfulnessComparison):
                summary = run_faithfulness(
                    judge=judge,
                    db=comp.db,
                    prep_dir=comp.prep_dir,
                    out=comp.out,
                    limit=args.limit or None,
                    seed=args.seed,
                )
            else:
                summary = run_pairwise(
                    judge=judge,
                    db=comp.db,
                    out=comp.out,
                    reference=comp.reference,
                    reference_db=comp.reference_db,
                    uniprot_db=comp.uniprot_db,
                    limit=args.limit or None,
                    seed=args.seed,
                )
            results[comp.name] = summary
            print(f"[OK] {comp.name}\n")
        except Exception:
            tb = traceback.format_exc()
            print(f"[FAILED] {comp.name}\n{tb}", file=sys.stderr)
            failures.append(comp.name)
            print()

    # -- Final summary --------------------------------------------------------
    print(f"{'=' * 72}")
    print(f"DONE: {len(selected) - len(failures)}/{len(selected)} comparisons succeeded")
    if failures:
        print(f"FAILED: {', '.join(failures)}")
    for name, summary in results.items():
        print(f"  {name}: {summary}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
