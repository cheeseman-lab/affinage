#!/usr/bin/env python3
"""
Single entry point for the Affinage annotation pipeline.

Annotates genes sequentially, then builds a timestamped viewer.

Usage:
    python examples/run.py CDCA3 CKAP2L      # annotate specific genes
    python examples/run.py                    # re-annotate all genes in results/
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from datetime import datetime
from pathlib import Path

_env_file = Path(__file__).parent.parent / ".env"
if _env_file.exists():
    from dotenv import load_dotenv
    load_dotenv(_env_file)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from affinage.annotate import mine_timeline
from affinage.fetch import fetch_papers, format_corpus, rank_papers
from affinage.prefetch import fetch_gene_context, fetch_gene_context_structured
from affinage.schemas import GeneRecord
from affinage.synthesize import synthesize_narrative

RESULTS_DIR = Path(__file__).parent.parent / "results"


def annotate(
    gene: str,
    sonnet_model: str = "claude-sonnet-4-6",
    opus_model: str = "claude-opus-4-6",
    sonnet_max_tokens: int = 8000,
    opus_max_tokens: int = 8000,
) -> GeneRecord:
    """Annotate a single gene: fetch → extract → synthesize → save."""
    gene = gene.upper()

    # Stage 0: fetch papers + structured metadata
    print(f"\nStage 0 — Fetching papers for {gene}...")
    prefetch_data = fetch_gene_context_structured(gene)
    prefetch_context = fetch_gene_context(gene)

    aliases = (
        prefetch_data.get("hgnc", {}).get("alias_symbol", []) +
        prefetch_data.get("hgnc", {}).get("prev_symbol", [])
    )
    full_name = prefetch_data.get("uniprot", {}).get("full_name", "")
    papers = fetch_papers(gene, aliases, full_name=full_name)
    papers = rank_papers(papers, gene)
    corpus = format_corpus(papers, gene)
    print(f"  {len(papers)} papers retrieved ({sum(1 for p in papers if p.get('pmid'))} with PMIDs)")

    # Stage 1: read corpus → Timeline
    print(f"Stage 1 — Extracting mechanistic findings for {gene}...")
    timeline, cost1, raw1 = mine_timeline(
        gene=gene, corpus=corpus, prefetch_context=prefetch_context,
        model=sonnet_model, max_tokens=sonnet_max_tokens,
    )
    print(f"  {len(timeline.discoveries)} discoveries | ${cost1['sonnet_usd']:.4f}")

    # Retry with relaxed prompt if zero discoveries but non-empty corpus
    if len(timeline.discoveries) == 0 and len(papers) > 5:
        print(f"  0 discoveries from {len(papers)} papers — retrying with relaxed extraction...")
        relaxed_corpus = (
            corpus + "\n\nNOTE: If any papers above describe direct experiments about this "
            "gene's molecular function, binding partners, cellular role, or phenotypic "
            "consequence of loss-of-function, include them even if mechanistic detail is limited."
        )
        timeline, cost1_retry, raw1 = mine_timeline(
            gene=gene, corpus=relaxed_corpus, prefetch_context=prefetch_context,
            model=sonnet_model, max_tokens=sonnet_max_tokens,
        )
        cost1["sonnet_usd"] = round(cost1["sonnet_usd"] + cost1_retry["sonnet_usd"], 4)
        cost1["sonnet_input_tokens"] += cost1_retry["sonnet_input_tokens"]
        cost1["sonnet_output_tokens"] += cost1_retry["sonnet_output_tokens"]
        print(f"  Retry: {len(timeline.discoveries)} discoveries | +${cost1_retry['sonnet_usd']:.4f}")

    # Stage 2: Timeline → Narrative
    print(f"Stage 2 — Synthesizing narrative for {gene}...")
    narrative, cost2, raw2 = synthesize_narrative(
        gene=gene, timeline=timeline, prefetch_data=prefetch_data,
        model=opus_model, max_tokens=opus_max_tokens,
    )
    print(f"  {len(narrative.teleology)} teleology steps | ${cost2['opus_usd']:.4f}")

    total_usd = round(cost1["sonnet_usd"] + cost2["opus_usd"], 4)
    corpus_meta = [
        {
            "pmid": p.get("pmid", ""),
            "id": p.get("id", ""),
            "title": p.get("title", ""),
            "date": str(p.get("date", ""))[:10],
            "source": p.get("source", ""),
            "url": p.get("url", ""),
            "citation_count": p.get("citation_count", 0),
            "is_preprint": p.get("is_preprint", False),
        }
        for p in papers
    ]
    record = GeneRecord(
        gene=gene, timeline=timeline, narrative=narrative,
        prefetch_data=prefetch_data, corpus_meta=corpus_meta,
        cost={**cost1, **cost2, "total_usd": total_usd},
        run_date=datetime.now().isoformat(timespec="seconds"),
        stage1_raw=raw1, stage2_raw=raw2,
    )

    RESULTS_DIR.mkdir(exist_ok=True)
    ts = datetime.now().strftime("%Y-%m-%dT%H%M%S")
    out_path = RESULTS_DIR / f"{gene}_{ts}.json"
    with open(out_path, "w") as f:
        json.dump(record.model_dump(), f, indent=2)
    print(f"  Saved: {out_path}")
    return record


def discover_genes() -> list[str]:
    """Return sorted unique gene symbols from existing result files."""
    genes: set[str] = set()
    for path in RESULTS_DIR.glob("*.json"):
        if path.name.startswith("viewer"):
            continue
        m = re.match(r"^([A-Z0-9]+)(?:_\d{4}-\d{2}-\d{2})?", path.stem)
        if m:
            genes.add(m.group(1))
    return sorted(genes)


def main():
    parser = argparse.ArgumentParser(description="Affinage — annotate genes and build viewer")
    parser.add_argument("genes", nargs="*", help="Gene symbols (default: all in results/)")
    parser.add_argument("--sonnet-model", default="claude-sonnet-4-6",
                        choices=["claude-sonnet-4-5", "claude-sonnet-4-6"])
    parser.add_argument("--opus-model", default="claude-opus-4-6",
                        choices=["claude-opus-4-6"])
    args = parser.parse_args()

    genes = [g.upper() for g in args.genes] if args.genes else discover_genes()
    if not genes:
        print("No genes specified and none found in results/.")
        print("Usage: python examples/run.py CDCA3 CKAP2L")
        sys.exit(1)

    print(f"\nAnnotating {len(genes)} gene(s): {', '.join(genes)}")

    total_cost = 0.0
    failed: list[str] = []

    for i, gene in enumerate(genes, 1):
        print(f"\n{'─'*50}")
        print(f"[{i}/{len(genes)}] {gene}")
        try:
            record = annotate(
                gene=gene,
                sonnet_model=args.sonnet_model,
                opus_model=args.opus_model,
            )
            total_cost += record.cost.get("total_usd", 0)
        except Exception as e:
            print(f"  ERROR: {e}")
            import traceback; traceback.print_exc()
            failed.append(gene)

    print(f"\n{'='*50}")
    print(f"Done. Total cost: ${total_cost:.4f}")
    if failed:
        print(f"Failed:  {', '.join(failed)}")

    print("Building viewer...")
    sys.path.insert(0, str(Path(__file__).parent))
    from build_viewer import load_records, build_html
    all_records = load_records()
    html = build_html(all_records)
    ts = datetime.now().strftime("%Y-%m-%dT%H%M%S")
    viewer_path = RESULTS_DIR / f"viewer_{ts}.html"
    viewer_path.write_text(html, encoding="utf-8")
    (RESULTS_DIR / "viewer.html").write_text(html, encoding="utf-8")
    print(f"Viewer:  {viewer_path}")
    print(f"{'='*50}\n")


if __name__ == "__main__":
    main()
