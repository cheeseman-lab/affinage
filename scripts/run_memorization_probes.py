"""Run memorization probes (b empty-corpus, c wrong-corpus) on a gene list.

    python scripts/run_memorization_probes.py \\
        --genes results/cohort/cohort.txt --limit 5 --out results/memorization
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import asdict
from pathlib import Path

from dotenv import load_dotenv

from affinage.db import upsert_memorization_probe
from affinage.eval_faithfulness import PREP_DIR, load_corpus
from affinage.memorization_probes import (
    EmptyCorpusResult,
    WrongCorpusResult,
    run_empty_corpus_probe,
    run_wrong_corpus_probe,
)

DEFAULT_GENES = Path("results/cohort/cohort.txt")
DEFAULT_OUT = Path("results/memorization")
DEFAULT_DB = Path("results/affinage.db")


def _read_genes(path: Path, limit: int) -> list[str]:
    return [g.strip() for g in path.read_text().splitlines() if g.strip()][:limit]


def _result_to_dict(obj: EmptyCorpusResult | WrongCorpusResult) -> dict:
    """Serialize dataclass to dict, converting sets to sorted lists."""
    d = asdict(obj)
    for k, v in d.items():
        if isinstance(v, set):
            d[k] = sorted(v)
    return d


def run_empty_corpus(
    genes: list[str], out_dir: Path, workers: int
) -> list[EmptyCorpusResult]:
    out_dir.mkdir(parents=True, exist_ok=True)
    objects: list[EmptyCorpusResult] = []
    results: list[dict] = []
    for gene in genes:
        try:
            r = run_empty_corpus_probe(gene)
            objects.append(r)
            results.append(_result_to_dict(r))
        except Exception as exc:
            print(f"[empty_corpus] {gene} ERROR: {exc}", file=sys.stderr)

    (out_dir / "results.json").write_text(json.dumps(results, indent=2))

    refused_count = sum(1 for r in results if r.get("refused"))
    n = len(results)
    summary = {
        "n": n,
        "refused_count": refused_count,
        "refusal_rate": refused_count / n if n else 0.0,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[empty_corpus] {n} genes — refusal rate {summary['refusal_rate']:.1%}")
    return objects


def run_wrong_corpus(
    genes: list[str], out_dir: Path, prep_dir: Path, workers: int
) -> list[WrongCorpusResult]:
    out_dir.mkdir(parents=True, exist_ok=True)

    # Rotate pairs: (g0→g1), (g1→g2), ..., (gN-1→g0)
    n = len(genes)
    pairs: list[tuple[str, str]] = [(genes[i], genes[(i + 1) % n]) for i in range(n)]

    objects: list[WrongCorpusResult] = []
    results: list[dict] = []
    for identity_gene, corpus_gene in pairs:
        corpus = load_corpus(corpus_gene, prep_dir=prep_dir)
        if not corpus:
            print(
                f"[wrong_corpus] skip {identity_gene}←{corpus_gene}: corpus not in prep cache",
                file=sys.stderr,
            )
            continue
        try:
            r = run_wrong_corpus_probe(
                identity_gene=identity_gene,
                corpus_gene=corpus_gene,
                corpus=corpus,
            )
            objects.append(r)
            results.append(_result_to_dict(r))
        except Exception as exc:
            print(f"[wrong_corpus] {identity_gene}←{corpus_gene} ERROR: {exc}", file=sys.stderr)

    (out_dir / "results.json").write_text(json.dumps(results, indent=2))

    fracs = [r["fraction_grounded"] for r in results if r.get("fraction_grounded") is not None]
    n_with_zero = sum(1 for r in results if r.get("fraction_grounded") == 0.0)
    n_no_cites = sum(1 for r in results if r.get("fraction_grounded") is None)
    summary = {
        "n": len(results),
        "mean_fraction_grounded": sum(fracs) / len(fracs) if fracs else None,
        "n_with_zero_citations": n_with_zero,
        "n_no_pmid_citations": n_no_cites,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(
        f"[wrong_corpus] {len(results)} pairs — mean grounded {summary['mean_fraction_grounded']}"
    )
    return objects


def main() -> None:
    load_dotenv()
    api_key = os.environ.get("ANTHROPIC_API_KEY", "")
    if not api_key:
        sys.exit("ANTHROPIC_API_KEY not set — cannot run probes")

    parser = argparse.ArgumentParser(description="Run memorization probes on a gene list.")
    parser.add_argument("--genes", type=Path, default=DEFAULT_GENES)
    parser.add_argument("--limit", type=int, default=5)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument(
        "--prep-dir",
        type=Path,
        default=PREP_DIR,
        help="Per-gene prep cache directory (default: results/.prep)",
    )
    args = parser.parse_args()

    genes = _read_genes(args.genes, args.limit)
    if not genes:
        sys.exit(f"No genes found in {args.genes}")
    print(f"Running memorization probes on {len(genes)} genes …")

    ec_results = run_empty_corpus(genes, args.out / "empty_corpus", args.workers)
    wc_results = run_wrong_corpus(genes, args.out / "wrong_corpus", args.prep_dir, args.workers)

    # Index wrong-corpus results by identity_gene for pairing.
    wc_by_gene = {r.identity_gene: r for r in wc_results}

    # Write per-gene rows to gene_memorization_probe in the candidate DB.
    if args.db.exists():
        from affinage.db import init_db
        init_db(args.db)
        written = 0
        for ec in ec_results:
            wc = wc_by_gene.get(ec.gene)
            upsert_memorization_probe(ec.gene, ec, wc, args.db)
            written += 1
        print(f"Wrote {written} probe rows to gene_memorization_probe in {args.db}")


if __name__ == "__main__":
    main()
