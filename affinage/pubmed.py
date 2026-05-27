"""Stage 0 (PubMed backend): fetch paper corpus via PubMed E-utilities + bioRxiv API.

Search PubMed for gene in title → fetch abstracts → rank by citations.
Optionally search bioRxiv for recent preprints. Deduplicates by DOI.

All calls are free (no API key required, 3 req/s rate limit).
"""

from __future__ import annotations

import logging
import os
import xml.etree.ElementTree as ET

import requests

from ._ncbi import throttle as _ncbi_sleep
from .alias_filter import safe_query_terms
from .corpus_filter import (
    drop_catalog_papers,
    drop_nonhuman_collisions,
    specificity_rank,
)


def _ncbi_params(**kw) -> dict:
    """Base params for NCBI E-utilities calls — attach api_key if NCBI_API_KEY is set."""
    key = os.environ.get("NCBI_API_KEY", "")
    if key:
        kw["api_key"] = key
    return kw


logger = logging.getLogger(__name__)

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ELINK_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
EUROPEPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EFETCH_BATCH = 200


def lookup_entrez_id(symbol: str) -> str | None:
    """Resolve HGNC symbol → human Entrez gene ID via esearch.

    Uses [Sym] field with `human[ORGN]` filter; takes first hit. Returns None
    if no result. Cheap (single esearch call).
    """
    _ncbi_sleep()
    try:
        resp = requests.get(
            ESEARCH_URL,
            params=_ncbi_params(
                db="gene",
                term=f"{symbol}[Sym] AND human[ORGN]",
                retmode="json",
                retmax=1,
            ),
            timeout=15,
        )
        resp.raise_for_status()
        ids = resp.json().get("esearchresult", {}).get("idlist", [])
        return ids[0] if ids else None
    except Exception as e:
        logger.warning(f"lookup_entrez_id({symbol}) failed: {e}")
        return None


def search_gene2pubmed(entrez_id: str) -> list[str]:
    """Fetch NCBI's curated PMID set for an Entrez gene ID via elink.

    `gene_pubmed` linkname returns papers manually associated with the gene
    by NLM indexers. By construction collision-free: PMIDs are linked to the
    canonical Entrez ID, not to symbol-text matches. Returns list of PMIDs.
    """
    _ncbi_sleep()
    try:
        resp = requests.get(
            ELINK_URL,
            params=_ncbi_params(
                dbfrom="gene",
                db="pubmed",
                id=entrez_id,
                linkname="gene_pubmed",
                retmode="json",
            ),
            timeout=30,
        )
        resp.raise_for_status()
        pmids: list[str] = []
        for ls in resp.json().get("linksets", []):
            for db in ls.get("linksetdbs", []):
                if db.get("linkname") == "gene_pubmed":
                    pmids.extend(db.get("links", []))
        logger.info(f"  gene_pubmed elink: {len(pmids)} curated PMIDs for entrez={entrez_id}")
        return pmids
    except Exception as e:
        logger.warning(f"search_gene2pubmed({entrez_id}) failed: {e}")
        return []


def fetch_papers_gene2pubmed(
    gene: str,
    entrez_id: str,
    exclude_pmids: set[str] | None = None,
    cap: int = 100,
) -> list[dict]:
    """Fetch corpus from NCBI gene2pubmed curated mapping.

    Drop-in companion to `fetch_papers_pubmed`. Each returned paper is tagged
    with `source="gene2pubmed"` and ranked by citation count. Optionally
    excludes PMIDs already in the [Title]-search corpus so the retry corpus
    is purely the *new* papers.
    """
    from .citations import fetch_citation_counts

    pmids = search_gene2pubmed(entrez_id)
    if exclude_pmids:
        pmids = [p for p in pmids if p not in exclude_pmids]
    if not pmids:
        return []

    papers = fetch_abstracts(pmids)
    paper_pmids = [p["pmid"] for p in papers if p.get("pmid")]
    counts = fetch_citation_counts(paper_pmids) if paper_pmids else {}

    for p in papers:
        p["citation_count"] = counts.get(p.get("pmid", ""), 0)
        p["is_preprint"] = False
        p["source_track"] = "gene2pubmed"

    n_before = len(papers)
    papers = [p for p in papers if not _is_noise_paper(p)]
    if n_before - len(papers):
        logger.info(f"  Filtered {n_before - len(papers)} noise papers from gene2pubmed corpus")

    papers.sort(key=lambda p: -p.get("citation_count", 0))
    papers = papers[:cap]
    logger.info(f"fetch_papers_gene2pubmed: {len(papers)} papers for {gene} (entrez={entrez_id})")
    return papers


_BIO_FILTER = (
    "(protein[tiab] OR gene[tiab] OR cell[tiab] OR RNA[tiab] OR DNA[tiab] "
    "OR enzyme[tiab] OR mutation[tiab] OR kinase[tiab] OR pathway[tiab] "
    "OR receptor[tiab] OR chromosome[tiab] OR expression[tiab])"
)


def query_terms(
    gene: str, aliases: list[str], canonical_universe: set[str] | None = None
) -> list[str]:
    """The single source of truth for which terms a gene's search uses.
    Drops aliases colliding with a different canonical symbol when
    `canonical_universe` is provided; otherwise the back-compat [gene]+aliases[:5].
    Both the [Title] query and the [Title/Abstract] fallback derive from this
    so they cannot diverge."""
    if canonical_universe is None:
        return [gene] + aliases[:5]
    return safe_query_terms(gene, aliases, canonical_universe)


def build_title_query(
    gene: str, aliases: list[str], canonical_universe: set[str] | None = None
) -> str:
    """Build the [Title] esearch term from `query_terms` (alias-collision-aware)."""
    title_parts = [f"{t}[Title]" for t in query_terms(gene, aliases, canonical_universe)]
    return f"({' OR '.join(title_parts)}) AND hasabstract AND {_BIO_FILTER}"


def search_pubmed(
    gene: str,
    aliases: list[str],
    max_results: int = 200,
    canonical_universe: set[str] | None = None,
) -> list[str]:
    """Search PubMed for gene/aliases in title. Returns list of PMIDs.

    Uses [Title] field for precision; drops aliases colliding with other
    canonical symbols when `canonical_universe` is provided.
    Falls back to [Title/Abstract] if fewer than 10 results.
    """
    terms = query_terms(gene, aliases, canonical_universe)
    query = build_title_query(gene, aliases, canonical_universe)

    logger.info(f"PubMed search: {query}")

    _ncbi_sleep()
    resp = requests.get(
        ESEARCH_URL,
        params=_ncbi_params(
            db="pubmed", term=query, retmax=max_results, retmode="json", sort="relevance"
        ),
        timeout=30,
    )
    resp.raise_for_status()
    result = resp.json()["esearchresult"]
    pmids = result.get("idlist", [])
    total = int(result.get("count", 0))

    logger.info(f"  [Title] search: {total} total, retrieved {len(pmids)}")

    # Fallback: broaden to [Title/Abstract] if too few results
    if len(pmids) < 10:
        _ncbi_sleep()
        ta_parts = [f"{t}[Title/Abstract]" for t in terms]
        query_broad = f"({' OR '.join(ta_parts)}) AND hasabstract AND {_BIO_FILTER}"
        resp2 = requests.get(
            ESEARCH_URL,
            params=_ncbi_params(
                db="pubmed",
                term=query_broad,
                retmax=min(100, max_results),
                retmode="json",
                sort="relevance",
            ),
            timeout=30,
        )
        resp2.raise_for_status()
        broad_pmids = resp2.json()["esearchresult"].get("idlist", [])
        # Merge, preserving order (Title hits first)
        seen = set(pmids)
        for p in broad_pmids:
            if p not in seen:
                pmids.append(p)
                seen.add(p)
        logger.info(f"  Broadened to [Title/Abstract]: {len(pmids)} total PMIDs")

    return pmids


def fetch_abstracts(pmids: list[str]) -> list[dict]:
    """Fetch structured abstracts from PubMed via efetch XML.

    Returns list of paper dicts matching the format expected by rank_papers/format_corpus:
    {pmid, id, title, abstract, authors, source, date, url, doi}
    """
    if not pmids:
        return []

    papers: list[dict] = []

    for i in range(0, len(pmids), EFETCH_BATCH):
        batch = pmids[i : i + EFETCH_BATCH]
        _ncbi_sleep()

        try:
            resp = requests.get(
                EFETCH_URL,
                params=_ncbi_params(
                    db="pubmed",
                    id=",".join(batch),
                    rettype="xml",
                    retmode="xml",
                ),
                timeout=60,
            )
            resp.raise_for_status()
            root = ET.fromstring(resp.text)

            for article in root.findall(".//PubmedArticle"):
                paper = _parse_pubmed_article(article)
                if paper:
                    papers.append(paper)

        except Exception as e:
            logger.warning(f"efetch failed for batch starting at index {i}: {e}")

    logger.info(f"  Fetched {len(papers)} abstracts from PubMed")
    return papers


def _parse_pubmed_article(article) -> dict | None:
    """Parse a PubmedArticle XML element into a paper dict."""
    medline = article.find("MedlineCitation")
    if medline is None:
        return None

    pmid_el = medline.find("PMID")
    pmid = pmid_el.text.strip() if pmid_el is not None and pmid_el.text else ""

    art = medline.find("Article")
    if art is None:
        return None

    # Title
    title_el = art.find("ArticleTitle")
    title = _text_content(title_el) if title_el is not None else ""

    # Abstract — may have multiple AbstractText elements (structured abstract)
    abstract_parts = []
    abstract_el = art.find("Abstract")
    if abstract_el is not None:
        for at in abstract_el.findall("AbstractText"):
            label = at.get("Label", "")
            text = _text_content(at)
            if text:
                if label:
                    abstract_parts.append(f"{label}: {text}")
                else:
                    abstract_parts.append(text)
    abstract = " ".join(abstract_parts)

    # Authors
    author_list = art.find("AuthorList")
    authors = ""
    if author_list is not None:
        names = []
        for author in author_list.findall("Author"):
            last = author.findtext("LastName", "")
            initials = author.findtext("Initials", "")
            if last:
                names.append(f"{last} {initials}".strip())
        authors = ", ".join(names)

    # Journal
    journal_el = art.find("Journal")
    journal = ""
    if journal_el is not None:
        journal = journal_el.findtext("Title", "") or journal_el.findtext("ISOAbbreviation", "")

    # Date — try ArticleDate first, then PubDate
    year = ""
    article_date = art.find("ArticleDate")
    if article_date is not None:
        year = article_date.findtext("Year", "")
    if not year:
        pub_date = art.find("Journal/JournalIssue/PubDate")
        if pub_date is not None:
            year = pub_date.findtext("Year", "")
            if not year:
                medline_date = pub_date.findtext("MedlineDate", "")
                if medline_date:
                    year = medline_date[:4]

    # DOI
    doi = ""
    for eid in art.findall("ELocationID"):
        if eid.get("EIdType") == "doi" and eid.text:
            doi = eid.text.strip()
            break
    if not doi:
        # Check ArticleIdList in PubmedData
        pubmed_data = article.find("PubmedData")
        if pubmed_data is not None:
            for aid in pubmed_data.findall("ArticleIdList/ArticleId"):
                if aid.get("IdType") == "doi" and aid.text:
                    doi = aid.text.strip()
                    break

    return {
        "pmid": pmid,
        "id": f"PMC_{pmid}",  # synthetic ID for compatibility
        "title": title,
        "abstract": abstract,
        "authors": authors,
        "source": journal,
        "date": year,
        "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
        "doi": doi,
    }


def _text_content(el) -> str:
    """Extract all text content from an XML element, including tail text of children."""
    if el is None:
        return ""
    parts = []
    if el.text:
        parts.append(el.text)
    for child in el:
        if child.text:
            parts.append(child.text)
        if child.tail:
            parts.append(child.tail)
    return "".join(parts).strip()


def search_biorxiv(gene: str, aliases: list[str], months_back: int = 24) -> list[dict]:
    """Search bioRxiv/medRxiv preprints via Europe PMC.

    Europe PMC indexes bioRxiv and medRxiv and offers a proper search endpoint
    (SRC:PPR). This is ~100x faster than paginating bioRxiv's bulk /details API
    and doesn't time out on common gene symbols.

    Filters to bioRxiv (DOI prefix 10.1101) and preprints posted within months_back.
    Returns paper dicts in the same format as fetch_abstracts().
    """
    from datetime import datetime, timedelta

    cutoff = (datetime.now() - timedelta(days=months_back * 30)).strftime("%Y-%m-%d")

    terms = [gene] + [a for a in aliases[:3] if a]
    query = (
        "("
        + " OR ".join(f'"{t}"' for t in terms)
        + f") AND SRC:PPR AND FIRST_PDATE:[{cutoff} TO 3000-01-01]"
    )

    papers: list[dict] = []
    try:
        resp = requests.get(
            EUROPEPMC_SEARCH,
            params={
                "query": query,
                "resultType": "core",
                "format": "json",
                "pageSize": "50",
            },
            timeout=15,
        )
        resp.raise_for_status()
        data = resp.json()
    except Exception as e:
        logger.warning(f"Europe PMC preprint search failed for {gene}: {e}")
        return []

    gene_terms = {t.upper() for t in terms}
    for item in data.get("resultList", {}).get("result", []):
        doi = item.get("doi", "") or ""
        if not doi.startswith("10.1101/"):
            continue  # bioRxiv/medRxiv only

        title = item.get("title", "") or ""
        # Require gene/alias in title or abstract for specificity
        haystack = (title + " " + (item.get("abstractText", "") or "")).upper()
        if not any(t in haystack for t in gene_terms):
            continue

        papers.append(
            {
                "pmid": item.get("pmid") or None,
                "id": f"bio_{doi.replace('/', '_')}",
                "title": title,
                "abstract": item.get("abstractText", "") or "",
                "authors": item.get("authorString", "") or "",
                "source": "bioRxiv"
                if "biorxiv" in (item.get("source", "") + item.get("journalTitle", "")).lower()
                or doi.startswith("10.1101/")
                else "medRxiv",
                "date": item.get("firstPublicationDate", "") or "",
                "url": f"https://doi.org/{doi}",
                "doi": doi,
                "is_preprint": True,
            }
        )

    logger.info(f"  bioRxiv/medRxiv (via Europe PMC): {len(papers)} preprints for {gene}")
    return papers


_NOISE_PATTERNS = [
    "overall survival",
    "disease-free survival",
    "relapse-free survival",
    "progression-free survival",
    "poor survival",
    "predicts poor",
    "prognosis",
    "prognostic",
    "mRNA level",
    "mRNA expression",
    "expression level",
    "expression profile",
    "gene expression",
    "transcription level",
    "protein expression",
    "tumor marker",
    "tumour marker",
    "bioinformatics analysis",
    "bioinformatic analysis",
    "microarray analysis",
    "network analysis",
    "immune infiltration",
    "immune landscape",
    "cancer microenvironment",
]

CORPUS_MAX = 100  # max papers passed to Stage 1


def _is_noise_paper(paper: dict) -> bool:
    """Return True if paper title signals a non-mechanistic prognostic/expression study."""
    title = paper.get("title", "").lower()
    return any(pat in title for pat in _NOISE_PATTERNS)


def apply_precision_layer(
    papers: list[dict], denylist: set[str], fanout: dict[str, int]
) -> tuple[list[dict], dict]:
    """Catalog drop, cross-kingdom drop, then specificity rank over a fetched
    paper list. Returns (kept, report). LLM-free and deterministic — the same
    function the inspector uses."""
    after_cat, dropped_cat = drop_catalog_papers(papers, denylist)
    after_plant, dropped_plant = drop_nonhuman_collisions(after_cat)
    ranked = specificity_rank(after_plant, fanout)
    report = {
        "input": len(papers),
        "dropped_catalog": len(dropped_cat),
        "dropped_nonhuman": len(dropped_plant),
        "kept": len(ranked),
    }
    return ranked, report


def fetch_papers_pubmed(
    gene: str,
    aliases: list[str],
    full_name: str = "",
    include_biorxiv: bool = True,
    canonical_universe: set[str] | None = None,
    denylist: set[str] | None = None,
    fanout: dict[str, int] | None = None,
) -> list[dict]:
    """Fetch papers via PubMed + optionally bioRxiv. Returns ranked paper list.

    Drop-in replacement for the Paperclip-based fetch_papers().
    """
    from .citations import fetch_citation_counts

    pmids = search_pubmed(gene, aliases, canonical_universe=canonical_universe)
    papers = fetch_abstracts(pmids)
    paper_pmids = [p["pmid"] for p in papers if p.get("pmid")]
    counts = fetch_citation_counts(paper_pmids) if paper_pmids else {}
    for p in papers:
        p["citation_count"] = counts.get(p.get("pmid", ""), 0)
        p["is_preprint"] = False
        p["source_track"] = "pubmed_title"

    if include_biorxiv:
        # Apply the same alias-collision filter to the preprint search so
        # colliding aliases can't re-introduce off-target papers via bioRxiv.
        bio_aliases = query_terms(gene, aliases, canonical_universe)[1:]
        biorxiv_papers = search_biorxiv(gene, bio_aliases)
        pubmed_titles = {p.get("title", "").lower().strip().rstrip(".") for p in papers}
        for bp in biorxiv_papers:
            bp_title = bp.get("title", "").lower().strip().rstrip(".")
            if bp_title not in pubmed_titles:
                bp["citation_count"] = 0
                bp["source_track"] = "europepmc_preprint"
                papers.append(bp)

    # Existing noise filter (prognostic/expression) stays.
    papers = [p for p in papers if not _is_noise_paper(p)]

    # Precision layer: catalog drop, cross-kingdom drop, specificity rank
    # (no-op if denylist/fanout not provided).
    papers, report = apply_precision_layer(papers, denylist or set(), fanout or {})
    logger.info(f"  precision layer: {report}")

    papers = papers[:CORPUS_MAX]
    n_pmids = sum(1 for p in papers if p.get("pmid"))
    logger.info(f"fetch_papers_pubmed: {len(papers)} papers for {gene} ({n_pmids} with PMIDs)")
    return papers
