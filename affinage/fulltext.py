"""Full-text retrieval cascade for PubMed / Europe PMC / Unpaywall open access.

Augments an abstract corpus by replacing abstract text with full manuscript
bodies, trying each source in order until one succeeds.  Falls back to the
paper's abstract for anything that remains unavailable.

Cascade order (first success wins):
  (a) NCBI PMC efetch JATS XML
  (b) Europe PMC fullTextXML (works for PMC articles and some journal OA)
  (c) Europe PMC PPR fullTextXML for preprints (bioRxiv/medRxiv — ~100% OA)
  (d) Unpaywall best_oa_location — PDF (pymupdf/pdfminer) or HTML scrape
  (e) Abstract fallback (never blank — always populated from PubMed efetch)

All NCBI HTTP calls go through the shared ``affinage._ncbi`` throttle and
carry the NCBI API key via ``_ncbi_params``.  Unpaywall and Europe PMC calls
are NOT rate-limited by the NCBI throttle — a small independent sleep is used
to be polite.
"""

from __future__ import annotations

import io
import json
import logging
import os
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

from ._ncbi import throttle as _ncbi_sleep

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# NCBI endpoints
# ---------------------------------------------------------------------------

_IDCONV_URL = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
_IDCONV_BATCH = 200
_PMC_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# ---------------------------------------------------------------------------
# Europe PMC endpoints
# ---------------------------------------------------------------------------

_EPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
# Full-text XML: GET .../rest/{SOURCE}/{ID}/fullTextXML
_EPMC_FULLTEXT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{source}/{id}/fullTextXML"

# ---------------------------------------------------------------------------
# Unpaywall
# ---------------------------------------------------------------------------

_UNPAYWALL_URL = "https://api.unpaywall.org/v2/{doi}?email={email}"
_UNPAYWALL_EMAIL = "matteo@monetlab.ai"

# ---------------------------------------------------------------------------
# Misc
# ---------------------------------------------------------------------------

# XML section types that are reference lists — skip their paragraphs.
_REF_SEC_TYPES = {"references", "ref-list"}

# Default per-gene full-text cache directory.
_DEFAULT_PREP_DIR = Path("results/.prep_fulltext")

# Default per-gene character budget (~600 000 chars ≈ 150 K tokens).
_DEFAULT_MAX_CHARS = 600_000

# Small courtesy sleep between non-NCBI HTTP calls (seconds).
_POLITE_SLEEP = 0.5

# Source label constants (also appear in tests — keep in sync).
SRC_PMC = "fulltext_pmc"
SRC_EPMC = "fulltext_europepmc"
SRC_PREPRINT = "fulltext_preprint"
SRC_UNPAYWALL = "fulltext_unpaywall_pdf"
SRC_ABSTRACT = "abstract"


def _ncbi_params(**kw) -> dict:
    """Base params for NCBI API calls — attach api_key when NCBI_API_KEY is set."""
    key = os.environ.get("NCBI_API_KEY", "")
    if key:
        kw["api_key"] = key
    return kw


# ---------------------------------------------------------------------------
# (1) NCBI ID Converter: PMID → PMCID
# ---------------------------------------------------------------------------


def pmids_to_pmcids(pmids: list[str]) -> dict[str, str | None]:
    """Resolve a list of PMIDs to PMCIDs via the NCBI ID Converter API.

    Args:
        pmids: List of PubMed identifiers (strings).

    Returns:
        Mapping of PMID → PMCID (e.g. ``"PMC1234567"``), or ``None`` when
        the paper is not deposited in PMC Open Access.
    """
    if not pmids:
        return {}

    result: dict[str, str | None] = {p: None for p in pmids}

    for i in range(0, len(pmids), _IDCONV_BATCH):
        batch = pmids[i : i + _IDCONV_BATCH]
        _ncbi_sleep()
        try:
            resp = requests.get(
                _IDCONV_URL,
                params=_ncbi_params(
                    ids=",".join(batch),
                    format="json",
                    tool="affinage",
                    email=os.environ.get("NCBI_EMAIL", "matteo@monetlab.ai"),
                ),
                timeout=30,
            )
            resp.raise_for_status()
            data = resp.json()
        except Exception as exc:
            logger.warning("pmids_to_pmcids: ID Converter failed for batch at %d: %s", i, exc)
            continue

        for rec in data.get("records", []):
            pmid = str(rec.get("pmid", "")).strip()
            pmcid = rec.get("pmcid", "") or ""
            if pmid and pmcid:
                result[pmid] = pmcid.strip()

    found = sum(1 for v in result.values() if v)
    logger.debug("pmids_to_pmcids: %d/%d resolved to PMCID", found, len(pmids))
    return result


# ---------------------------------------------------------------------------
# (2) Batch-fetch abstracts + DOIs from PubMed (fixes the blank-fallback bug)
# ---------------------------------------------------------------------------


def fetch_abstracts_for_fallback(pmids: list[str]) -> dict[str, dict]:
    """Fetch abstracts and DOIs from PubMed efetch for a list of PMIDs.

    Reuses ``affinage.pubmed.fetch_abstracts`` to avoid duplicating the XML
    parsing logic.  Returns a mapping of PMID → ``{abstract, doi}``.

    Args:
        pmids: List of PubMed identifiers (strings, numeric).

    Returns:
        Dict keyed by PMID.  Missing/failed PMIDs are absent from the dict.
    """
    if not pmids:
        return {}

    from .pubmed import fetch_abstracts

    papers = fetch_abstracts(pmids)
    return {
        p["pmid"]: {"abstract": p.get("abstract", ""), "doi": p.get("doi", "")}
        for p in papers
        if p.get("pmid")
    }


# ---------------------------------------------------------------------------
# (3a) NCBI PMC efetch full-text JATS XML
# ---------------------------------------------------------------------------


def fetch_fulltext_pmc(pmcid: str) -> str | None:
    """Fetch the full body text for a PMC Open Access article via NCBI efetch XML.

    Uses the NCBI E-utilities ``efetch`` endpoint (db=pmc, retmode=xml) to
    retrieve JATS/NLM XML. Extracts paragraph text from ``<body>``, skipping
    ``<ref-list>`` sections. Returns ``None`` when the article is not available
    in the OA corpus (no ``<body>`` element), on HTTP error, or on parse failure.

    Args:
        pmcid: PMC identifier with or without the ``PMC`` prefix (e.g.
            ``"PMC1234567"`` or ``"1234567"``).

    Returns:
        Concatenated full-text string, or ``None`` if unavailable.
    """
    numeric_id = pmcid.upper().lstrip("PMC") if pmcid.upper().startswith("PMC") else pmcid

    _ncbi_sleep()
    try:
        resp = requests.get(
            _PMC_EFETCH_URL,
            params=_ncbi_params(db="pmc", id=numeric_id, retmode="xml"),
            timeout=60,
        )
        if resp.status_code == 404:
            return None
        resp.raise_for_status()
    except Exception as exc:
        logger.debug("fetch_fulltext_pmc(%s): request failed: %s", pmcid, exc)
        return None

    return _parse_jats_body(resp.text, label=f"fetch_fulltext_pmc({pmcid})")


# ---------------------------------------------------------------------------
# (3b) Europe PMC full-text XML
# ---------------------------------------------------------------------------


def _epmc_source_id_for_pmid(pmid: str) -> tuple[str, str] | None:
    """Look up Europe PMC (SOURCE, ID) for a PubMed article.

    Args:
        pmid: PubMed identifier.

    Returns:
        ``(source, id)`` tuple (e.g. ``("MED", "12345678")``), or ``None``
        if not found or on error.
    """
    time.sleep(_POLITE_SLEEP)
    try:
        resp = requests.get(
            _EPMC_SEARCH_URL,
            params={
                "query": f"EXT_ID:{pmid} AND SRC:MED",
                "resultType": "lite",
                "format": "json",
                "pageSize": "1",
            },
            timeout=15,
        )
        resp.raise_for_status()
        results = resp.json().get("resultList", {}).get("result", [])
        if not results:
            return None
        rec = results[0]
        src = rec.get("source", "MED")
        eid = rec.get("id", pmid)
        return (src, eid)
    except Exception as exc:
        logger.debug("_epmc_source_id_for_pmid(%s): %s", pmid, exc)
        return None


def fetch_fulltext_europepmc(pmid: str) -> str | None:
    """Fetch full-text XML for a PubMed article via Europe PMC.

    Queries Europe PMC to resolve SOURCE/ID, then fetches the fullTextXML
    endpoint.  Returns ``None`` when unavailable or on any error.

    Args:
        pmid: PubMed identifier.

    Returns:
        Concatenated full-text string, or ``None`` if unavailable.
    """
    src_id = _epmc_source_id_for_pmid(pmid)
    if src_id is None:
        return None
    source, eid = src_id

    time.sleep(_POLITE_SLEEP)
    url = _EPMC_FULLTEXT_URL.format(source=source, id=eid)
    try:
        resp = requests.get(url, timeout=60)
        if resp.status_code in (404, 403):
            return None
        resp.raise_for_status()
    except Exception as exc:
        logger.debug("fetch_fulltext_europepmc(%s): request failed: %s", pmid, exc)
        return None

    return _parse_jats_body(resp.text, label=f"fetch_fulltext_europepmc({pmid})")


# ---------------------------------------------------------------------------
# (3c) Europe PMC PPR full-text for preprints
# ---------------------------------------------------------------------------


def _doi_to_ppr_id(doi: str) -> str | None:
    """Look up the Europe PMC PPR identifier for a bioRxiv/medRxiv DOI.

    Args:
        doi: DOI string (e.g. ``"10.1101/2025.01.26.634919"``).

    Returns:
        Europe PMC ``PPR`` numeric ID (e.g. ``"PPR1234567"``), or ``None``.
    """
    time.sleep(_POLITE_SLEEP)
    try:
        resp = requests.get(
            _EPMC_SEARCH_URL,
            params={
                "query": f'DOI:"{doi}" AND SRC:PPR',
                "resultType": "lite",
                "format": "json",
                "pageSize": "1",
            },
            timeout=15,
        )
        resp.raise_for_status()
        results = resp.json().get("resultList", {}).get("result", [])
        if not results:
            return None
        rec = results[0]
        return rec.get("id")
    except Exception as exc:
        logger.debug("_doi_to_ppr_id(%s): %s", doi, exc)
        return None


def fetch_fulltext_preprint(doi: str) -> str | None:
    """Fetch full-text XML for a bioRxiv/medRxiv preprint via Europe PMC PPR.

    Preprints are fully open access in Europe PMC.  Resolves DOI to a PPR
    identifier, then fetches the fullTextXML endpoint.

    Args:
        doi: bioRxiv/medRxiv DOI (e.g. ``"10.1101/2025.01.26.634919"``).

    Returns:
        Concatenated full-text string, or ``None`` if unavailable.
    """
    ppr_id = _doi_to_ppr_id(doi)
    if ppr_id is None:
        return None

    time.sleep(_POLITE_SLEEP)
    url = _EPMC_FULLTEXT_URL.format(source="PPR", id=ppr_id)
    try:
        resp = requests.get(url, timeout=60)
        if resp.status_code in (404, 403):
            return None
        resp.raise_for_status()
    except Exception as exc:
        logger.debug("fetch_fulltext_preprint(%s): request failed: %s", doi, exc)
        return None

    return _parse_jats_body(resp.text, label=f"fetch_fulltext_preprint({doi})")


# ---------------------------------------------------------------------------
# (3d) Unpaywall best OA location
# ---------------------------------------------------------------------------


def _extract_text_from_pdf_bytes(pdf_bytes: bytes) -> str | None:
    """Extract plain text from a PDF byte string using pymupdf (fitz).

    Falls back to pdfminer.six if pymupdf is not installed.  Returns ``None``
    if extraction fails or produces no text.

    Args:
        pdf_bytes: Raw PDF file contents.

    Returns:
        Extracted text string, or ``None`` on failure.
    """
    try:
        import fitz  # pymupdf

        doc = fitz.open(stream=pdf_bytes, filetype="pdf")
        parts: list[str] = []
        for page in doc:
            parts.append(page.get_text())
        doc.close()
        text = "\n".join(parts).strip()
        return text if text else None
    except ImportError:
        pass
    except Exception as exc:
        logger.debug("_extract_text_from_pdf_bytes: pymupdf failed: %s", exc)

    try:
        from pdfminer.high_level import extract_text as pdfminer_extract

        text = pdfminer_extract(io.BytesIO(pdf_bytes)).strip()
        return text if text else None
    except ImportError:
        pass
    except Exception as exc:
        logger.debug("_extract_text_from_pdf_bytes: pdfminer failed: %s", exc)

    return None


def _extract_text_from_html(html: str) -> str | None:
    """Extract readable main text from an HTML string.

    Strips script/style/nav/header/footer tags and returns concatenated
    paragraph-level text.  Returns ``None`` if extraction yields nothing.

    Args:
        html: Raw HTML string.

    Returns:
        Extracted text string, or ``None`` on failure.
    """
    try:
        from html.parser import HTMLParser

        class _TextExtractor(HTMLParser):
            def __init__(self) -> None:
                super().__init__()
                self._skip_tags = {"script", "style", "nav", "header", "footer", "aside"}
                self._skip_depth = 0
                self.parts: list[str] = []

            def handle_starttag(self, tag: str, attrs) -> None:  # type: ignore[override]
                if tag.lower() in self._skip_tags:
                    self._skip_depth += 1

            def handle_endtag(self, tag: str) -> None:  # type: ignore[override]
                if tag.lower() in self._skip_tags and self._skip_depth > 0:
                    self._skip_depth -= 1

            def handle_data(self, data: str) -> None:
                if self._skip_depth == 0:
                    stripped = data.strip()
                    if len(stripped) > 30:
                        self.parts.append(stripped)

        parser = _TextExtractor()
        parser.feed(html)
        text = "\n".join(parser.parts).strip()
        return text if len(text) > 200 else None
    except Exception as exc:
        logger.debug("_extract_text_from_html: failed: %s", exc)
        return None


def fetch_fulltext_unpaywall(doi: str) -> str | None:
    """Fetch full text via Unpaywall's best open-access location for a DOI.

    Queries the Unpaywall API (free, no auth, email required) for the best OA
    location, then downloads and extracts text from the PDF or HTML page.

    Args:
        doi: DOI string (e.g. ``"10.1016/j.cell.2020.01.001"``).

    Returns:
        Extracted text string, or ``None`` if no OA location is found or
        text extraction fails.
    """
    if not doi:
        return None

    time.sleep(_POLITE_SLEEP)
    api_url = _UNPAYWALL_URL.format(doi=doi, email=_UNPAYWALL_EMAIL)
    try:
        resp = requests.get(api_url, timeout=20)
        if resp.status_code == 404:
            return None
        resp.raise_for_status()
        data = resp.json()
    except Exception as exc:
        logger.debug("fetch_fulltext_unpaywall(%s): API call failed: %s", doi, exc)
        return None

    best = data.get("best_oa_location") or {}
    url_pdf = best.get("url_for_pdf") or ""
    url_landing = best.get("url") or ""

    # Prefer PDF URL; fall back to landing page URL.
    target_url = url_pdf or url_landing
    if not target_url:
        return None

    time.sleep(_POLITE_SLEEP)
    try:
        fetch_resp = requests.get(
            target_url,
            timeout=60,
            headers={"User-Agent": "affinage-retrieval/1.0 (mailto:matteo@monetlab.ai)"},
            stream=True,
        )
        if fetch_resp.status_code in (403, 404):
            return None
        fetch_resp.raise_for_status()
        content_type = fetch_resp.headers.get("Content-Type", "").lower()

        if "pdf" in content_type or target_url.lower().endswith(".pdf"):
            pdf_bytes = fetch_resp.content
            try:
                text = _extract_text_from_pdf_bytes(pdf_bytes)
            except Exception as exc:
                logger.debug("fetch_fulltext_unpaywall(%s): PDF extraction failed: %s", doi, exc)
                return None
            if text:
                logger.debug("fetch_fulltext_unpaywall(%s): PDF extracted %d chars", doi, len(text))
                return text
            return None

        # HTML landing page fallback.
        html = fetch_resp.text
        return _extract_text_from_html(html)

    except Exception as exc:
        logger.debug("fetch_fulltext_unpaywall(%s): fetch/extract failed: %s", doi, exc)
        return None


# ---------------------------------------------------------------------------
# Shared JATS/NLM XML body parser
# ---------------------------------------------------------------------------


def _parse_jats_body(xml_text: str, label: str = "") -> str | None:
    """Extract paragraph text from the ``<body>`` element of a JATS/NLM XML doc.

    Skips sections with ``sec-type`` in ``_REF_SEC_TYPES``.  Returns ``None``
    when no ``<body>`` is present or parsing fails.

    Args:
        xml_text: Raw XML string.
        label: Caller label used in debug log messages.

    Returns:
        Concatenated paragraph text, or ``None``.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        logger.debug("%s: XML parse error: %s", label, exc)
        return None

    body = root.find(".//body")
    if body is None:
        return None

    paragraphs: list[str] = []
    for sec in body.iter("sec"):
        sec_type = (sec.get("sec-type") or "").lower()
        if sec_type in _REF_SEC_TYPES:
            continue
        for p in sec.findall(".//p"):
            text = "".join(p.itertext()).strip()
            if text:
                paragraphs.append(text)

    for p in body.findall("p"):
        text = "".join(p.itertext()).strip()
        if text:
            paragraphs.append(text)

    if not paragraphs:
        return None

    return "\n\n".join(paragraphs)


# ---------------------------------------------------------------------------
# DOI extraction helpers
# ---------------------------------------------------------------------------


def _doi_from_meta(meta: dict, pubmed_info: dict) -> str:
    """Extract a DOI for a paper entry.

    For preprints the DOI is embedded in the ``url`` field.  For PubMed papers
    the DOI comes from ``pubmed_info`` (the efetch-enriched dict).

    Args:
        meta: Corpus-meta dict (from ``results/.prep/{GENE}.json``).
        pubmed_info: Enriched dict from ``fetch_abstracts_for_fallback``.

    Returns:
        DOI string (may be empty).
    """
    doi = pubmed_info.get("doi", "") or ""
    if doi:
        return doi

    # For preprints, extract from the ``url`` or ``id`` field.
    url = meta.get("url", "") or ""
    if url.startswith("https://doi.org/"):
        return url[len("https://doi.org/") :]

    mid = meta.get("id", "") or ""
    # id format: "bio_10.1101_2025.01.26.634919" → DOI "10.1101/2025.01.26.634919"
    if mid.startswith("bio_"):
        raw = mid[4:].replace("_", "/", 1)  # first underscore is the DOI slash
        return raw

    return ""


# ---------------------------------------------------------------------------
# Cascade: retrieve full text for one paper
# ---------------------------------------------------------------------------


def _retrieve_fulltext_cascade(
    meta: dict,
    pmcid: str | None,
    pubmed_info: dict,
) -> tuple[str, str]:
    """Run the full-text retrieval cascade for one paper.

    Order: PMC efetch → Europe PMC fullTextXML → Europe PMC PPR (preprint)
    → Unpaywall → abstract fallback.

    Args:
        meta: Corpus-meta dict for the paper.
        pmcid: Resolved PMC ID, or ``None`` if unavailable.
        pubmed_info: Enriched dict from ``fetch_abstracts_for_fallback``
            (contains ``abstract`` and ``doi``).

    Returns:
        ``(text, source_used)`` where ``source_used`` is one of the ``SRC_*``
        constants defined in this module.
    """
    pmid = str(meta.get("pmid", "") or "").strip()
    is_preprint = meta.get("is_preprint", False)
    doi = _doi_from_meta(meta, pubmed_info)

    # (a) NCBI PMC efetch — for PubMed-indexed papers with a PMCID.
    if pmcid and not is_preprint:
        text = fetch_fulltext_pmc(pmcid)
        if text:
            return text, SRC_PMC

    # (b) Europe PMC fullTextXML — for PubMed-indexed papers.
    if pmid and not is_preprint:
        text = fetch_fulltext_europepmc(pmid)
        if text:
            return text, SRC_EPMC

    # (c) Europe PMC PPR — for preprints with a DOI.
    if is_preprint and doi:
        text = fetch_fulltext_preprint(doi)
        if text:
            return text, SRC_PREPRINT

    # (d) Unpaywall — for anything with a DOI.
    if doi:
        text = fetch_fulltext_unpaywall(doi)
        if text:
            return text, SRC_UNPAYWALL

    # (e) Abstract fallback — always non-blank when PubMed efetch succeeded.
    abstract = pubmed_info.get("abstract", "") or meta.get("abstract", "") or ""
    return abstract, SRC_ABSTRACT


# ---------------------------------------------------------------------------
# Main entry point: build per-gene corpus with budget handling
# ---------------------------------------------------------------------------


def build_fulltext_corpus(
    gene: str,
    corpus_meta: list[dict],
    prep_dir: Path = _DEFAULT_PREP_DIR,
    max_chars: int = _DEFAULT_MAX_CHARS,
) -> dict:
    """Build a per-gene corpus enriched with full text from the OA cascade.

    For each paper in ``corpus_meta`` (ordered by the existing citation/
    peer-review ranking):
      1. Runs the full-text cascade to obtain the richest available text.
      2. Includes the paper's full text up to a per-gene ``max_chars`` budget;
         papers exceeding the budget are demoted to abstract only.

    Results are disk-cached per gene (``prep_dir/{GENE}.json``). A non-empty
    existing cache is returned immediately without any network calls.

    Args:
        gene: HGNC gene symbol (used for the cache filename and logging).
        corpus_meta: List of paper metadata dicts from the standard
            ``results/.prep/{GENE}.json`` format.  Each entry must have at
            minimum a ``"pmid"`` field.
        prep_dir: Directory for per-gene cache files.
        max_chars: Per-gene character budget.  Papers (ranked by their order in
            ``corpus_meta``) are included with full text until the budget is
            exhausted; remaining papers contribute their abstract instead.

    Returns:
        Dict with keys:
          - ``gene``: symbol
          - ``papers``: list of per-paper dicts, each with fields:
            ``pmid``, ``pmcid`` (or ``None``), ``title``, ``source_used``,
            ``text``, ``n_chars``
          - ``n_papers``: total papers processed
          - ``n_with_oa_fulltext``: papers where a full-text source was used
          - ``n_abstract_fallback``: papers that fell back to abstract
          - ``n_demoted_to_abstract_for_budget``: papers with OA full text that
            were demoted to abstract due to the per-gene char budget
          - ``total_chars``: sum of ``n_chars`` across all papers
          - ``source_counts``: mapping of source label → count
    """
    prep_dir = Path(prep_dir)
    prep_dir.mkdir(parents=True, exist_ok=True)
    cache_path = prep_dir / f"{gene.upper()}.json"

    if cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            cached = json.loads(cache_path.read_text())
            if cached.get("papers") is not None:
                logger.debug("build_fulltext_corpus(%s): reusing cache at %s", gene, cache_path)
                return cached
        except Exception:
            pass

    pmids = [str(m.get("pmid", "")).strip() for m in corpus_meta if m.get("pmid")]
    pmid_to_meta = {str(m.get("pmid", "")): m for m in corpus_meta if m.get("pmid")}

    # Collect preprint-only entries (pmid is None or empty).
    preprint_entries = [m for m in corpus_meta if not m.get("pmid")]

    # Step 1: resolve PMIDs → PMCIDs.
    pmid_to_pmcid = pmids_to_pmcids(pmids) if pmids else {}

    # Step 2: batch-fetch abstracts + DOIs from PubMed (fixes blank fallback bug).
    pubmed_info_map = fetch_abstracts_for_fallback(pmids) if pmids else {}

    papers: list[dict] = []
    chars_so_far = 0

    # Process PubMed-indexed papers first (in corpus_meta order).
    for pmid in pmids:
        meta = pmid_to_meta.get(pmid, {})
        pmcid = pmid_to_pmcid.get(pmid)
        pubmed_info = pubmed_info_map.get(pmid, {})

        fulltext_text, full_source = _retrieve_fulltext_cascade(meta, pmcid, pubmed_info)

        # Budget check: if full text would exceed budget, demote to abstract.
        demoted = False
        if full_source != SRC_ABSTRACT and chars_so_far + len(fulltext_text) > max_chars:
            abstract_text = pubmed_info.get("abstract", "") or meta.get("abstract", "") or ""
            text = abstract_text
            source_used = SRC_ABSTRACT
            demoted = True
        else:
            text = fulltext_text
            source_used = full_source

        if source_used != SRC_ABSTRACT:
            chars_so_far += len(text)

        papers.append(
            {
                "pmid": pmid,
                "pmcid": pmcid,
                "title": meta.get("title", ""),
                "source_used": source_used,
                "fulltext_source_available": full_source if demoted else None,
                "text": text,
                "n_chars": len(text),
                "demoted_for_budget": demoted,
            }
        )

    # Process preprint-only entries (no pmid).
    for meta in preprint_entries:
        fulltext_text, full_source = _retrieve_fulltext_cascade(meta, None, {})

        demoted = False
        if full_source != SRC_ABSTRACT and chars_so_far + len(fulltext_text) > max_chars:
            abstract_text = meta.get("abstract", "") or ""
            text = abstract_text
            source_used = SRC_ABSTRACT
            demoted = True
        else:
            text = fulltext_text
            source_used = full_source

        if source_used != SRC_ABSTRACT:
            chars_so_far += len(text)

        papers.append(
            {
                "pmid": None,
                "pmcid": None,
                "title": meta.get("title", ""),
                "source_used": source_used,
                "fulltext_source_available": full_source if demoted else None,
                "text": text,
                "n_chars": len(text),
                "demoted_for_budget": demoted,
            }
        )

    # Aggregate statistics.
    fulltext_sources = {SRC_PMC, SRC_EPMC, SRC_PREPRINT, SRC_UNPAYWALL}
    n_with_oa_fulltext = sum(1 for p in papers if p["source_used"] in fulltext_sources)
    n_abstract_fallback = sum(1 for p in papers if p["source_used"] == SRC_ABSTRACT)
    n_demoted = sum(1 for p in papers if p.get("demoted_for_budget"))

    source_counts: dict[str, int] = {}
    for p in papers:
        src = p["source_used"]
        source_counts[src] = source_counts.get(src, 0) + 1

    result: dict = {
        "gene": gene.upper(),
        "papers": papers,
        "n_papers": len(papers),
        "n_with_oa_fulltext": n_with_oa_fulltext,
        "n_abstract_fallback": n_abstract_fallback,
        "n_demoted_to_abstract_for_budget": n_demoted,
        "total_chars": sum(p["n_chars"] for p in papers),
        "source_counts": source_counts,
    }

    cache_path.write_text(json.dumps(result))
    logger.info(
        "build_fulltext_corpus(%s): %d papers, %d OA fulltext, %d abstract fallback, "
        "%d demoted for budget, %d total chars",
        gene,
        len(papers),
        n_with_oa_fulltext,
        n_abstract_fallback,
        n_demoted,
        result["total_chars"],
    )
    return result
