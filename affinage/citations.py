"""Fetch citation counts for PMIDs using PubMed E-utilities."""

from __future__ import annotations

import logging
import time
import xml.etree.ElementTree as ET

import requests

logger = logging.getLogger(__name__)

ELINK_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
BATCH_SIZE = 200
RATE_LIMIT_SLEEP = 0.34  # 3 req/sec without API key


def fetch_citation_counts(pmids: list[str]) -> dict[str, int]:
    """Return {pmid: citation_count} using PubMed elink 'citedin' linkname.

    Batches up to 200 PMIDs per request. Free, rate-limited (3 req/sec without API key).
    Preprints without PMIDs should not be passed — they'll be ignored.
    """
    if not pmids:
        return {}

    counts: dict[str, int] = {pmid: 0 for pmid in pmids}

    for i in range(0, len(pmids), BATCH_SIZE):
        batch = pmids[i : i + BATCH_SIZE]
        try:
            params: list[tuple[str, str]] = [
                ("dbfrom", "pubmed"),
                ("db", "pubmed"),
                ("linkname", "pubmed_pubmed_citedin"),
                ("retmode", "xml"),
            ]
            for pmid in batch:
                params.append(("id", pmid))

            if i > 0:
                time.sleep(RATE_LIMIT_SLEEP)

            resp = requests.get(ELINK_URL, params=params, timeout=30)
            resp.raise_for_status()

            root = ET.fromstring(resp.text)
            for linkset in root.findall("LinkSet"):
                # The query PMID
                id_list = linkset.find("IdList")
                if id_list is None:
                    continue
                id_el = id_list.find("Id")
                if id_el is None or id_el.text is None:
                    continue
                query_pmid = id_el.text.strip()

                # Count citing PMIDs in LinkSetDb
                linkset_db = linkset.find("LinkSetDb")
                if linkset_db is not None:
                    citing = linkset_db.findall("Link/Id")
                    counts[query_pmid] = len(citing)
                # If no LinkSetDb, the PMID has 0 citations (already defaulted)

        except Exception as e:
            logger.warning(f"Citation fetch failed for batch starting at index {i}: {e}")
            # counts already defaulted to 0 for all PMIDs

    n_with_citations = sum(1 for c in counts.values() if c > 0)
    logger.info(
        f"Citation counts: {len(counts)} PMIDs queried, "
        f"{n_with_citations} have citations"
    )
    return counts
