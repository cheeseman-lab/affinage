"""Stage 0: fetch paper corpus for a gene.

Two backends:
  - paperclip: Paperclip CLI (PMC + bioRxiv, free, requires CLI install)
  - pubmed: PubMed E-utilities + bioRxiv API (all PubMed-indexed papers, free, no CLI)

Pipeline: search → deduplicate → citation ranking → formatted corpus.
No Anthropic API calls. Relevance filtering happens in Stage 1 via the system prompt.
"""

from __future__ import annotations

import csv
import logging
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

logger = logging.getLogger(__name__)

PAPERCLIP = str(Path.home() / ".local/bin/paperclip")


def _run(args: list[str], timeout: int = 30) -> str:
    """Run a paperclip subcommand, return combined stdout+stderr."""
    r = subprocess.run(
        [PAPERCLIP] + args,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    return r.stdout + r.stderr


def _search_and_export(query: str, n: int = 25) -> list[dict]:
    """
    Run one paperclip search and immediately export results to CSV.
    Returns list of paper dicts. Handles result ID expiry by exporting
    in the same call chain.
    """
    out = _run(["search", query, "-n", str(n), "--source", "biorxiv,pmc"])
    m = re.search(r"s_[a-f0-9]+", out)
    if not m:
        return []

    rid = m.group(0)
    tmpfile = Path(f".paperclip_tmp_{rid}.csv")
    try:
        _run(["results", rid, "--save", str(tmpfile)])
        if not tmpfile.exists():
            return []
        with open(tmpfile, newline="", encoding="utf-8") as f:
            return list(csv.DictReader(f))
    except Exception as e:
        logger.debug(f"Export failed for {rid}: {e}")
        return []
    finally:
        tmpfile.unlink(missing_ok=True)


def _fetch_pmid(paper_id: str) -> str | None:
    """Fetch PMID for a PMC paper from its meta.json."""
    if not paper_id.startswith("PMC"):
        return None
    out = _run(["cat", f"/papers/{paper_id}/meta.json"])
    m = re.search(r'"pmid":\s*"([^"]+)"', out)
    return m.group(1) if m else None


def fetch_papers_paperclip(gene: str, aliases: list[str], full_name: str = "") -> list[dict]:
    """
    Fetch papers for a gene using Paperclip.

    Runs parallel searches for the gene symbol and each alias,
    deduplicates by paper ID, and enriches PMC papers with PMIDs.

    For short gene symbols (<=4 chars), also searches "{gene} protein" and
    the UniProt full_name to avoid irrelevant hits from ambiguous symbols.

    Relevance filtering is left to Stage 1's system prompt — the corpus
    intentionally includes some noise so the model can assess coverage.

    Returns list of dicts: id, pmid, title, authors, source, date, url, abstract
    """
    # One search per term: gene name + aliases (max 4 total)
    terms = [gene] + aliases[:3]

    # Short gene symbols get additional disambiguated search terms
    if len(gene) <= 4:
        terms.append(f"{gene} protein")
        if full_name:
            terms.append(full_name)
    logger.info(f"Searching Paperclip for {gene}: {terms}")

    # Parallel search + export
    all_papers: list[dict] = []
    seen_ids: set[str] = set()
    with ThreadPoolExecutor(max_workers=len(terms)) as ex:
        futures = {ex.submit(_search_and_export, term): term for term in terms}
        for fut in as_completed(futures):
            for paper in fut.result():
                pid = paper.get("id", "")
                if pid and pid not in seen_ids:
                    seen_ids.add(pid)
                    paper.setdefault("pmid", None)
                    all_papers.append(paper)

    # Batch-fetch PMIDs for PMC papers
    pmc_papers = [p for p in all_papers if p["id"].startswith("PMC")]
    if pmc_papers:
        with ThreadPoolExecutor(max_workers=min(10, len(pmc_papers))) as ex:
            futures = {ex.submit(_fetch_pmid, p["id"]): p for p in pmc_papers}
            for fut in as_completed(futures):
                paper = futures[fut]
                paper["pmid"] = fut.result()

    logger.info(
        f"fetch_papers: {len(all_papers)} papers for {gene} "
        f"({sum(1 for p in all_papers if p.get('pmid'))} with PMIDs)"
    )
    return all_papers


def rank_papers(papers: list[dict], gene: str) -> list[dict]:
    """Rank papers by citation count and source type. Annotates each paper dict in-place.

    Short-circuits if papers already have `citation_count` set (e.g. PubMed backend
    populates it inside fetch_papers_pubmed).
    """
    from .citations import fetch_citation_counts

    already_ranked = papers and all("citation_count" in p for p in papers)
    if not already_ranked:
        pmids = [p["pmid"] for p in papers if p.get("pmid")]
        counts = fetch_citation_counts(pmids) if pmids else {}
        for p in papers:
            p["citation_count"] = counts.get(p.get("pmid", ""), 0)
            source = p.get("source", "").lower()
            pid = p.get("id", "")
            p["is_preprint"] = (
                source in ("biorxiv", "medrxiv") or pid.startswith("bio_") or pid.startswith("med_")
            )

    # Sort: peer-reviewed first, then by citation count descending
    papers.sort(
        key=lambda p: (
            0 if not p.get("is_preprint") else 1,
            -p.get("citation_count", 0),
        )
    )

    return papers


def format_corpus(papers: list[dict], gene: str) -> str:
    """Format papers as plain-text corpus for Stage 1 Claude."""
    if not papers:
        return f"No papers retrieved for {gene}.\n"

    lines = [
        f"RETRIEVED PAPERS FOR {gene}:",
        f"Total: {len(papers)} papers\n",
    ]
    for i, p in enumerate(papers, 1):
        pmid = p.get("pmid") or ""
        pid = p.get("id", "")
        ref = f"PMID:{pmid}" if pmid else f"ID:{pid}"
        year = str(p.get("date", ""))[:4]
        title = p.get("title", "").strip()
        authors = (p.get("authors", "") or "")[:120].strip()
        source = p.get("source", "").strip()
        abstract = (p.get("abstract", "") or "").strip()

        citation_count = p.get("citation_count")
        is_preprint = p.get("is_preprint", False)
        if citation_count is not None:
            if is_preprint:
                citation_tag = " — PREPRINT (0 citations)"
            else:
                citation_tag = f" — {citation_count} citations"
        else:
            citation_tag = ""
        lines.append(f"[{i}] {title} ({year}){citation_tag}")
        lines.append(f"    Authors: {authors}")
        lines.append(f"    Source: {source} | {ref}")
        if abstract:
            lines.append(f"    Abstract: {abstract}")
        lines.append("")

    return "\n".join(lines)


def fetch_papers(
    gene: str,
    aliases: list[str],
    full_name: str = "",
    source: str = "pubmed",
    canonical_universe: set[str] | None = None,
    denylist: set[str] | None = None,
    fanout: dict[str, int] | None = None,
) -> list[dict]:
    """Unified entry point — dispatches to the selected backend.

    Args:
        source: "pubmed" (PubMed + bioRxiv API), "paperclip" (Paperclip CLI),
                or "both" (merge + deduplicate).
        canonical_universe / denylist / fanout: precision-layer inputs (alias
            filter / catalog denylist / specificity ranking). Forwarded to the
            PubMed backend; the Paperclip backend ignores them. All default
            None -> the layer is a no-op (back-compat).
    """
    if source == "paperclip":
        return fetch_papers_paperclip(gene, aliases, full_name=full_name)
    elif source == "pubmed":
        from .pubmed import fetch_papers_pubmed

        return fetch_papers_pubmed(
            gene,
            aliases,
            full_name=full_name,
            canonical_universe=canonical_universe,
            denylist=denylist,
            fanout=fanout,
        )
    elif source == "both":
        from .pubmed import fetch_papers_pubmed

        paperclip_papers = fetch_papers_paperclip(gene, aliases, full_name=full_name)
        pubmed_papers = fetch_papers_pubmed(
            gene,
            aliases,
            full_name=full_name,
            canonical_universe=canonical_universe,
            denylist=denylist,
            fanout=fanout,
        )
        return _merge_papers(paperclip_papers, pubmed_papers)
    else:
        raise ValueError(f"Unknown source: {source!r}. Use 'pubmed', 'paperclip', or 'both'.")


def _merge_papers(a: list[dict], b: list[dict]) -> list[dict]:
    """Merge two paper lists, deduplicating by PMID and title."""
    merged = list(a)
    seen_pmids = {p["pmid"] for p in a if p.get("pmid")}
    seen_titles = {p.get("title", "").lower().strip().rstrip(".") for p in a}

    for p in b:
        pmid = p.get("pmid")
        title = p.get("title", "").lower().strip().rstrip(".")
        if pmid and pmid in seen_pmids:
            continue
        if title in seen_titles:
            continue
        merged.append(p)
        if pmid:
            seen_pmids.add(pmid)
        seen_titles.add(title)

    return merged
