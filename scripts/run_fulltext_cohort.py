"""Orchestrator: build full-text corpus for the 100-gene cohort.

Reads the existing abstract-corpus prep files from ``results/.prep/{GENE}.json``
(written by the standard prefetch step) and enriches each gene's corpus with
open-access full text via the cascade:
  (a) NCBI PMC efetch JATS XML
  (b) Europe PMC fullTextXML
  (c) Europe PMC PPR for preprints (bioRxiv/medRxiv)
  (d) Unpaywall best OA location (PDF or HTML)
  (e) Abstract fallback (never blank)

Two modes
---------
--dry-run (default)
    Fetch full text and report OA-coverage stats per gene and for the cohort as
    a whole, including per-source breakdown and cost projection.
    No LLM calls are made.

--run-llm  (NOT executed automatically — must be passed explicitly)
    After full-text fetch, run the standardized pipeline (Stage 1 mine_timeline
    + Stage 2 synthesize_narrative) on the full-text corpus and persist a
    standard-schema ``results/cohort/fulltext.db`` (same 15 tables as
    ``100_gene.db``) via ``affinage.fulltext_run.run_fulltext_pipeline``.
    Requires ``ANTHROPIC_API_KEY`` to be set. This is the paid full-cohort pass.

Usage
-----
# Dry-run on two genes (smoke test / OA coverage measurement):
    python scripts/run_fulltext_cohort.py --limit 2 --dry-run

# Full dry-run on all cohort genes:
    python scripts/run_fulltext_cohort.py --dry-run

# Full paid LLM run (DO NOT launch without reviewing cost estimate first):
    python scripts/run_fulltext_cohort.py --run-llm
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

_env_file = REPO / ".env"
if _env_file.exists():
    from dotenv import load_dotenv

    load_dotenv(_env_file)

from affinage.fulltext import (  # noqa: E402
    SRC_ABSTRACT,
    SRC_EPMC,
    SRC_PMC,
    SRC_PREPRINT,
    SRC_UNPAYWALL,
    build_fulltext_corpus,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger("run_fulltext_cohort")

COHORT_FILE = REPO / "results" / "cohort" / "cohort.txt"
PREP_V1_DIR = REPO / "results" / ".prep"
FULLTEXT_PREP_DIR = REPO / "results" / ".prep_fulltext"
FULLTEXT_DB = REPO / "results" / "cohort" / "fulltext.db"


def _load_cohort(path: Path) -> list[str]:
    return [line.strip().upper() for line in path.read_text().splitlines() if line.strip()]


def _load_v1_corpus_meta(gene: str) -> list[dict]:
    """Load corpus_meta from the standard v1 prep JSON for a gene."""
    p = PREP_V1_DIR / f"{gene}.json"
    if not p.exists() or p.stat().st_size == 0:
        log.warning("%s: no v1 prep found at %s", gene, p)
        return []
    try:
        data = json.loads(p.read_text())
        return data.get("corpus_meta", [])
    except Exception as exc:
        log.warning("%s: failed to load v1 prep: %s", gene, exc)
        return []


def run_dry_run(genes: list[str]) -> None:
    """Fetch full text for each gene and print coverage + cost statistics.

    No LLM calls are made.  Reports per-gene counts, a per-source breakdown,
    and a projected Stage-1 cost for the eventual --run-llm pass.
    """
    log.info("DRY-RUN: fetching full-text corpus for %d genes", len(genes))
    FULLTEXT_PREP_DIR.mkdir(parents=True, exist_ok=True)

    # Source label display names for the per-source table.
    source_labels = [SRC_PMC, SRC_EPMC, SRC_PREPRINT, SRC_UNPAYWALL, SRC_ABSTRACT]
    source_display = {
        SRC_PMC: "PMC_JATS",
        SRC_EPMC: "EPMC_XML",
        SRC_PREPRINT: "PREPRINT",
        SRC_UNPAYWALL: "UNPAYWALL",
        SRC_ABSTRACT: "ABSTRACT",
    }

    rows: list[dict] = []
    for i, gene in enumerate(genes, 1):
        corpus_meta = _load_v1_corpus_meta(gene)
        if not corpus_meta:
            log.warning("[%d/%d] %s: skipping — no corpus_meta", i, len(genes), gene)
            continue
        log.info("[%d/%d] %s: %d papers in v1 corpus", i, len(genes), gene, len(corpus_meta))
        result = build_fulltext_corpus(gene, corpus_meta, prep_dir=FULLTEXT_PREP_DIR)
        sc = result.get("source_counts", {})
        # OA-capable = used full text + demoted papers that had full text available.
        n_demoted = result.get("n_demoted_to_abstract_for_budget", 0)
        n_oa_available = result["n_with_oa_fulltext"] + n_demoted
        rows.append(
            {
                "gene": gene,
                "n_papers": result["n_papers"],
                "n_with_oa_fulltext": result["n_with_oa_fulltext"],
                "n_oa_available": n_oa_available,
                "n_abstract_fallback": result["n_abstract_fallback"],
                "n_demoted": n_demoted,
                "oa_used_pct": (
                    round(100 * result["n_with_oa_fulltext"] / result["n_papers"], 1)
                    if result["n_papers"]
                    else 0.0
                ),
                "oa_avail_pct": (
                    round(100 * n_oa_available / result["n_papers"], 1)
                    if result["n_papers"]
                    else 0.0
                ),
                "total_chars": result["total_chars"],
                "source_counts": sc,
            }
        )

    if not rows:
        log.error("No results produced — check that v1 prep files exist in %s", PREP_V1_DIR)
        return

    # Per-gene table header.
    src_cols = "  ".join(f"{source_display[s]:>10}" for s in source_labels)
    hdr = (
        f"{'GENE':<15} {'PAPERS':>7} {'OA_USED':>8} {'OA_AVAIL':>9} "
        f"{'USED%':>6} {'AVAIL%':>7}  {src_cols}  {'CHARS':>10}"
    )
    print("\n=== PER-GENE OA COVERAGE ===")
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        sc = r["source_counts"]
        src_vals = "  ".join(f"{sc.get(s, 0):>10}" for s in source_labels)
        print(
            f"{r['gene']:<15} {r['n_papers']:>7} {r['n_with_oa_fulltext']:>8} "
            f"{r['n_oa_available']:>9} "
            f"{r['oa_used_pct']:>5.0f}% {r['oa_avail_pct']:>6.0f}%  "
            f"{src_vals}  {r['total_chars']:>10,}"
        )

    total_papers = sum(r["n_papers"] for r in rows)
    total_oa_used = sum(r["n_with_oa_fulltext"] for r in rows)
    total_oa_avail = sum(r["n_oa_available"] for r in rows)
    total_chars = sum(r["total_chars"] for r in rows)
    total_demoted = sum(r["n_demoted"] for r in rows)
    mean_oa_used_pct = round(100 * total_oa_used / total_papers, 1) if total_papers else 0.0
    mean_oa_avail_pct = round(100 * total_oa_avail / total_papers, 1) if total_papers else 0.0
    mean_chars_per_gene = round(total_chars / len(rows)) if rows else 0
    n_genes = len(rows)

    # Per-source totals (count by source_used, i.e. what was actually provided to the LLM).
    source_totals: dict[str, int] = {}
    for r in rows:
        for src, cnt in r["source_counts"].items():
            source_totals[src] = source_totals.get(src, 0) + cnt

    # Cost projection for the eventual --run-llm pass.
    # Stage 1 input tokens ≈ chars / 4; Sonnet on-demand ~$3/Mtok, batch ~$1.5/Mtok.
    chars_per_gene_est = mean_chars_per_gene
    tokens_per_gene_est = chars_per_gene_est / 4
    cost_per_gene_ondmd = tokens_per_gene_est / 1_000_000 * 3.0
    cost_per_gene_batch = tokens_per_gene_est / 1_000_000 * 1.5
    # Stage-1 output is ~2K tokens; Stage-2 (Opus) is the bigger cost but we only
    # project Stage-1 here since the caller controls whether Stage-2 runs.
    total_cost_ondmd = cost_per_gene_ondmd * 100  # full 100-gene cohort
    total_cost_batch = cost_per_gene_batch * 100

    print("\n=== COHORT SUMMARY ===")
    print(f"  Genes processed           : {n_genes}")
    print(f"  Total papers              : {total_papers}")
    print(f"  Papers OA-available       : {total_oa_avail}  ({mean_oa_avail_pct:.1f}% avail)")
    print(f"  Papers OA-used (budget)   : {total_oa_used}  ({mean_oa_used_pct:.1f}% used)")
    print(f"  Papers demoted for budget : {total_demoted}")
    print(f"  Papers abstract-only      : {total_papers - total_oa_avail}")
    print("  PMC-only baseline (old)   : ~32%")

    print("\n  Per-source breakdown (totals across all processed genes):")
    for src in source_labels:
        cnt = source_totals.get(src, 0)
        pct = round(100 * cnt / total_papers, 1) if total_papers else 0.0
        label = source_display[src]
        print(f"    {label:<12}: {cnt:>5} papers ({pct:.1f}%)")

    print(f"\n  Total chars in corpus     : {total_chars:,}")
    print(f"  Mean chars per gene       : {mean_chars_per_gene:,}")
    print(f"  Est. tokens per gene      : {tokens_per_gene_est:,.0f}")
    print()
    print("  === PROJECTED STAGE-1 COST (100-gene full cohort) ===")
    print(
        f"  On-demand Sonnet (~$3/Mtok) : "
        f"${cost_per_gene_ondmd:.3f}/gene  →  ${total_cost_ondmd:.2f} total"
    )
    print(
        f"  Batch API Sonnet (~$1.5/Mtok): "
        f"${cost_per_gene_batch:.3f}/gene  →  ${total_cost_batch:.2f} total"
    )
    print("  (Stage-1 input-only estimates; Stage-2 Opus adds ~2-4× more.)")
    print()


# ---------------------------------------------------------------------------
# LLM run (NOT auto-executed — requires --run-llm flag)
# ---------------------------------------------------------------------------
def run_llm(genes: list[str]) -> None:
    """Run the standardized full-text pipeline (Stage 1 + Stage 2) into a
    standard-schema ``results/cohort/fulltext.db``.

    Delegates to ``affinage.fulltext_run.run_fulltext_pipeline``, which mirrors
    ``run_cohort.run_pipeline`` exactly (alias filter, zero-discovery retry,
    GeneRecord → upsert_record) but acquires a full-text corpus and runs Stage 1
    with the 1M-context beta. The resulting DB has the same 15 tables as
    ``100_gene.db`` and is indistinguishable downstream — no bespoke
    ``fulltext_annotations`` table.

    !! This triggers paid Anthropic API calls (Stage 1 ~$0.05-0.13/gene +
    Stage 2 Opus ~$0.2-0.4/gene) !!  Launch deliberately.
    Requires ANTHROPIC_API_KEY in environment.
    """
    api_key = os.environ.get("ANTHROPIC_API_KEY", "")
    assert api_key, (
        "ANTHROPIC_API_KEY is not set. Export it before running: export ANTHROPIC_API_KEY=sk-..."
    )

    from affinage.fulltext_run import run_fulltext_pipeline

    summary = run_fulltext_pipeline(
        genes,
        db=FULLTEXT_DB,
        v1_prep_dir=PREP_V1_DIR,
        ft_prep_dir=FULLTEXT_PREP_DIR,
        api_key=api_key,
    )
    log.info("Full-text run complete: %s", summary)
    log.info("Standard-schema DB written to %s", FULLTEXT_DB)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Build PMC-OA full-text corpus for the affinage evaluation cohort."
    )
    ap.add_argument(
        "--file",
        type=Path,
        default=COHORT_FILE,
        help="Path to a gene-per-line cohort file (default: results/cohort/cohort.txt).",
    )
    ap.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Process only the first N genes (useful for smoke testing).",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Fetch full text and report OA-coverage stats only — no LLM calls.",
    )
    ap.add_argument(
        "--run-llm",
        action="store_true",
        default=False,
        help=(
            "Run Stage 1 (mine_timeline) on the full-text corpus and write results "
            "to results/cohort/fulltext.db. Requires ANTHROPIC_API_KEY. "
            "!! This triggers PAID API calls — launch deliberately. !!"
        ),
    )
    ap.add_argument(
        "--genes",
        nargs="+",
        metavar="GENE",
        default=None,
        help=(
            "Process only these specific gene(s) instead of the full cohort file. "
            "E.g. --genes ATR MIF  (overrides --file and --limit)."
        ),
    )
    args = ap.parse_args()

    if not args.dry_run and not args.run_llm:
        ap.error("Specify --dry-run or --run-llm (but not neither).")
    if args.dry_run and args.run_llm:
        ap.error("--dry-run and --run-llm are mutually exclusive.")

    if args.genes:
        genes = [g.strip().upper() for g in args.genes if g.strip()]
        log.info("Running on %d explicitly specified gene(s): %s", len(genes), genes)
    else:
        gene_file = args.file
        if not gene_file.exists():
            ap.error(f"Gene file not found: {gene_file}")
        genes = _load_cohort(gene_file)
        if args.limit:
            genes = genes[: args.limit]
        log.info("Loaded %d genes from %s", len(genes), gene_file)

    if args.dry_run:
        run_dry_run(genes)
    else:
        run_llm(genes)


if __name__ == "__main__":
    main()
