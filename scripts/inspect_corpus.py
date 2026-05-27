"""Inspect per-gene corpora through the precision layer — NO LLM calls.

Two modes:
  --from-db (default): apply F1/F2b/F4 to the corpus already stored in
      results/affinage.db. Instant, free, deterministic — the fast loop for
      tuning thresholds and eyeballing what survives.
  --live: re-fetch from PubMed (gene symbol only, no aliases) then run the
      same precision layer. Requires network. Convenience path.

    python scripts/inspect_corpus.py GRID1 GRID2 MAFA CAD ATR
    python scripts/inspect_corpus.py --file genes.txt --out results/corpus_inspection
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from affinage.corpus_filter import (
    build_catalog_denylist,
    catalog_fraction,
    drop_catalog_papers,
    drop_nonhuman_collisions,
    load_fanout_map,
    papers_from_db,
    specificity_rank,
)
from affinage.db import DB_PATH

DENYLIST_CACHE = Path(".cache/catalog_denylist.json")


def _load_denylist(db_path: Path) -> set[str]:
    if DENYLIST_CACHE.exists():
        return set(json.loads(DENYLIST_CACHE.read_text())["pmids"])
    return build_catalog_denylist(db_path)


def _render(gene: str, papers: list[dict], denylist: set[str], fanout: dict[str, int]) -> str:
    before_frac = catalog_fraction(papers, denylist)
    kept, dropped_cat = drop_catalog_papers(papers, denylist)
    kept, dropped_plant = drop_nonhuman_collisions(kept)
    ranked = specificity_rank(kept, fanout)

    lines = [f"# {gene}", ""]
    lines.append(f"- input papers: {len(papers)}")
    lines.append(f"- catalog-fraction before: {before_frac:.1%}")
    lines.append(
        f"- dropped (catalog): {len(dropped_cat)}  "
        f"dropped (plant/microbial): {len(dropped_plant)}"
    )
    lines.append(f"- kept: {len(ranked)}")
    lines.append("\n## Kept (ranked by specificity)")
    for i, p in enumerate(ranked[:25], 1):
        fo = fanout.get(p.get("pmid") or "", 1)
        lines.append(
            f"{i:>2}. [{p.get('citation_count', 0):>4}c · fanout={fo}] "
            f"{p.get('title', '')[:90]}"
        )
    if dropped_cat:
        lines.append("\n## Dropped — catalog (F1)")
        for p in dropped_cat[:15]:
            fo = fanout.get(p.get("pmid") or "", 0)
            lines.append(f"  [fanout={fo}] {p.get('title', '')[:90]}")
    if dropped_plant:
        lines.append("\n## Dropped — cross-kingdom (F2b)")
        for p in dropped_plant[:15]:
            lines.append(f"  {p.get('title', '')[:90]}")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--file", type=Path, help="newline-delimited gene list")
    ap.add_argument("--live", action="store_true", help="re-fetch from PubMed instead of DB")
    ap.add_argument("--out", type=Path, help="directory to write per-gene .md (default: stdout)")
    ap.add_argument("--db", type=Path, default=DB_PATH)
    args = ap.parse_args()

    genes = list(args.genes)
    if args.file:
        genes += [g.strip() for g in args.file.read_text().splitlines() if g.strip()]
    if not genes:
        ap.error("provide gene symbols or --file")

    denylist = _load_denylist(args.db)
    fanout = load_fanout_map(args.db)

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)

    for gene in genes:
        gene = gene.upper()
        if args.live:
            from affinage.fetch import fetch_papers

            papers = fetch_papers(gene, aliases=[], source="pubmed")
        else:
            papers = papers_from_db(gene, args.db)
        report = _render(gene, papers, denylist, fanout)
        if args.out:
            (args.out / f"{gene}.md").write_text(report)
        else:
            print(report)


if __name__ == "__main__":
    main()
