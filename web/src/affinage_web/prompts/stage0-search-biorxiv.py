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
