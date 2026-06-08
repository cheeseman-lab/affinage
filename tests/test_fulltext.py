"""Tests for affinage.fulltext — all HTTP mocked, no live network calls."""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock, patch

# ---------------------------------------------------------------------------
# (a) ID Converter response parsing — including a PMID with no PMCID
# ---------------------------------------------------------------------------


def _idconv_response(records: list[dict]) -> MagicMock:
    """Fake requests.get response for the NCBI ID Converter API."""
    mock = MagicMock()
    mock.raise_for_status.return_value = None
    mock.json.return_value = {"records": records}
    return mock


def test_pmids_to_pmcids_basic_resolution():
    """PMIDs that have a PMCID entry are resolved; others map to None."""
    from affinage.fulltext import pmids_to_pmcids

    records = [
        {"pmid": "11111", "pmcid": "PMC100001"},
        {"pmid": "22222", "pmcid": "PMC100002"},
        {"pmid": "33333", "pmcid": ""},  # explicitly empty → no PMCID
    ]
    with patch("affinage.fulltext.requests.get", return_value=_idconv_response(records)):
        with patch("affinage.fulltext._ncbi_sleep"):
            result = pmids_to_pmcids(["11111", "22222", "33333"])

    assert result["11111"] == "PMC100001"
    assert result["22222"] == "PMC100002"
    assert result["33333"] is None


def test_pmids_to_pmcids_missing_pmid_returns_none():
    """A PMID absent from the API response stays None (not omitted from output)."""
    from affinage.fulltext import pmids_to_pmcids

    records = [{"pmid": "11111", "pmcid": "PMC100001"}]
    with patch("affinage.fulltext.requests.get", return_value=_idconv_response(records)):
        with patch("affinage.fulltext._ncbi_sleep"):
            result = pmids_to_pmcids(["11111", "99999"])

    assert result["11111"] == "PMC100001"
    assert result["99999"] is None


def test_pmids_to_pmcids_empty_input():
    """Empty input returns empty dict without hitting the network."""
    from affinage.fulltext import pmids_to_pmcids

    with patch("affinage.fulltext.requests.get") as mock_get:
        result = pmids_to_pmcids([])

    assert result == {}
    mock_get.assert_not_called()


def test_pmids_to_pmcids_network_error_returns_none_for_batch():
    """A network error on one batch leaves those PMIDs as None (does not raise)."""
    from affinage.fulltext import pmids_to_pmcids

    with patch("affinage.fulltext.requests.get", side_effect=Exception("timeout")):
        with patch("affinage.fulltext._ncbi_sleep"):
            result = pmids_to_pmcids(["11111"])

    assert result["11111"] is None


# ---------------------------------------------------------------------------
# (b) NCBI efetch XML passage concatenation — including skipping ref sections
# ---------------------------------------------------------------------------


def _pmc_xml_response(body_xml: str, status_code: int = 200) -> MagicMock:
    """Fake requests.get response for the NCBI efetch PMC XML API."""
    xml_doc = (
        '<?xml version="1.0"?>'
        "<pmc-articleset>"
        f"<article><body>{body_xml}</body></article>"
        "</pmc-articleset>"
    )
    mock = MagicMock()
    mock.status_code = status_code
    mock.raise_for_status.return_value = None
    mock.text = xml_doc
    return mock


def _pmc_xml_restricted() -> MagicMock:
    """Fake response for a publisher-restricted PMC article (no <body>)."""
    xml_doc = (
        '<?xml version="1.0"?>'
        "<pmc-articleset>"
        "<article><front><journal-meta/></front></article>"
        "</pmc-articleset>"
    )
    mock = MagicMock()
    mock.status_code = 200
    mock.raise_for_status.return_value = None
    mock.text = xml_doc
    return mock


def test_fetch_fulltext_pmc_concatenates_passages():
    """Paragraph texts from <body> are returned, joined with double newlines."""
    from affinage.fulltext import fetch_fulltext_pmc

    body = (
        "<sec><p>Introduction text.</p></sec>"
        "<sec><p>Methods paragraph.</p></sec>"
        "<sec><p>Results paragraph.</p></sec>"
    )
    with patch("affinage.fulltext.requests.get", return_value=_pmc_xml_response(body)):
        with patch("affinage.fulltext._ncbi_sleep"):
            text = fetch_fulltext_pmc("PMC123456")

    assert text is not None
    assert "Introduction text." in text
    assert "Methods paragraph." in text
    assert "Results paragraph." in text


def test_fetch_fulltext_pmc_skips_reference_sections():
    """Sections with sec-type='references' or 'ref-list' are excluded."""
    from affinage.fulltext import fetch_fulltext_pmc

    body = (
        "<sec><p>Background paragraph.</p></sec>"
        '<sec sec-type="references"><p>1. Smith J et al. (2020)</p></sec>'
        '<sec sec-type="ref-list"><p>2. Jones A et al. (2019)</p></sec>'
        "<sec><p>Conclusion paragraph.</p></sec>"
    )
    with patch("affinage.fulltext.requests.get", return_value=_pmc_xml_response(body)):
        with patch("affinage.fulltext._ncbi_sleep"):
            text = fetch_fulltext_pmc("PMC999999")

    assert text is not None
    assert "Background paragraph." in text
    assert "Conclusion paragraph." in text
    assert "Smith J et al." not in text
    assert "Jones A et al." not in text


def test_fetch_fulltext_pmc_returns_none_on_404():
    """404 response → None (article not in PMC)."""
    from affinage.fulltext import fetch_fulltext_pmc

    mock = MagicMock()
    mock.status_code = 404
    with patch("affinage.fulltext.requests.get", return_value=mock):
        with patch("affinage.fulltext._ncbi_sleep"):
            result = fetch_fulltext_pmc("PMC000000")

    assert result is None


def test_fetch_fulltext_pmc_returns_none_when_no_body():
    """Publisher-restricted articles (no <body> element) → None."""
    from affinage.fulltext import fetch_fulltext_pmc

    with patch("affinage.fulltext.requests.get", return_value=_pmc_xml_restricted()):
        with patch("affinage.fulltext._ncbi_sleep"):
            result = fetch_fulltext_pmc("PMC777777")

    assert result is None


# ---------------------------------------------------------------------------
# (c) build_fulltext_corpus — abstract fallback now non-blank (bug fix)
# ---------------------------------------------------------------------------

_NO_ABSTRACTS: dict = {}


def _mock_no_abstracts(pmids):
    """fetch_abstracts_for_fallback stub that returns empty info (simulates no PubMed data)."""
    return _NO_ABSTRACTS


def _mock_abstract_info(pmid_abstract_map: dict):
    """Return a stub for fetch_abstracts_for_fallback that returns pre-set abstract + doi."""

    def _stub(pmids):
        return {p: {"abstract": pmid_abstract_map.get(p, ""), "doi": ""} for p in pmids}

    return _stub


def _mock_cascade_returns_abstract(meta, pmcid, pubmed_info):
    """Stub _retrieve_fulltext_cascade that always returns abstract fallback."""
    from affinage.fulltext import SRC_ABSTRACT

    abstract = pubmed_info.get("abstract", "") or meta.get("abstract", "") or ""
    return abstract, SRC_ABSTRACT


def test_build_fulltext_corpus_falls_back_to_abstract(tmp_path: Path):
    """When no full text is found, the abstract text is used and source_used is 'abstract'."""
    from affinage.fulltext import SRC_ABSTRACT, build_fulltext_corpus

    corpus_meta = [
        {"pmid": "11111", "title": "A great paper"},
        {"pmid": "22222", "title": "Another paper"},
    ]
    abstract_map = {"11111": "The abstract text.", "22222": "Another abstract."}

    with patch("affinage.fulltext.pmids_to_pmcids", return_value={"11111": None, "22222": None}):
        with patch(
            "affinage.fulltext.fetch_abstracts_for_fallback",
            side_effect=_mock_abstract_info(abstract_map),
        ):
            with patch(
                "affinage.fulltext._retrieve_fulltext_cascade",
                side_effect=_mock_cascade_returns_abstract,
            ):
                result = build_fulltext_corpus("TESTGENE", corpus_meta, prep_dir=tmp_path)

    assert result["n_papers"] == 2
    assert result["n_with_oa_fulltext"] == 0
    assert result["n_abstract_fallback"] == 2
    papers = {p["pmid"]: p for p in result["papers"]}
    assert papers["11111"]["source_used"] == SRC_ABSTRACT
    assert papers["11111"]["text"] == "The abstract text."
    assert papers["22222"]["source_used"] == SRC_ABSTRACT


def test_build_fulltext_corpus_fallback_never_blank(tmp_path: Path):
    """Abstract fallback is non-blank when PubMed efetch returns abstract text."""
    from affinage.fulltext import SRC_ABSTRACT, build_fulltext_corpus

    corpus_meta = [{"pmid": "55555", "title": "Some paper"}]
    # Simulate PubMed returning a real abstract.
    abstract_map = {"55555": "Real abstract content from PubMed."}

    with patch("affinage.fulltext.pmids_to_pmcids", return_value={"55555": None}):
        with patch(
            "affinage.fulltext.fetch_abstracts_for_fallback",
            side_effect=_mock_abstract_info(abstract_map),
        ):
            with patch(
                "affinage.fulltext._retrieve_fulltext_cascade",
                side_effect=_mock_cascade_returns_abstract,
            ):
                result = build_fulltext_corpus("FALLBACKGENE", corpus_meta, prep_dir=tmp_path)

    papers = result["papers"]
    assert len(papers) == 1
    assert papers[0]["text"] == "Real abstract content from PubMed."
    assert papers[0]["source_used"] == SRC_ABSTRACT


def test_build_fulltext_corpus_uses_fulltext_when_available(tmp_path: Path):
    """When PMC-OA full text is available, source_used is 'fulltext_pmc'."""
    from affinage.fulltext import SRC_ABSTRACT, SRC_PMC, build_fulltext_corpus

    corpus_meta = [
        {"pmid": "11111", "title": "Paper A"},
        {"pmid": "22222", "title": "Paper B"},
    ]
    abstract_map = {"11111": "Short abstract.", "22222": "Abstract B."}
    fulltext_body = "Full introduction.\n\nFull methods.\n\nFull results."

    def _cascade(meta, pmcid, pubmed_info):
        if str(meta.get("pmid")) == "11111" and pmcid:
            return fulltext_body, SRC_PMC
        abstract = pubmed_info.get("abstract", "") or meta.get("abstract", "") or ""
        return abstract, SRC_ABSTRACT

    with patch(
        "affinage.fulltext.pmids_to_pmcids",
        return_value={"11111": "PMC100001", "22222": None},
    ):
        with patch(
            "affinage.fulltext.fetch_abstracts_for_fallback",
            side_effect=_mock_abstract_info(abstract_map),
        ):
            with patch("affinage.fulltext._retrieve_fulltext_cascade", side_effect=_cascade):
                result = build_fulltext_corpus("TESTGENE", corpus_meta, prep_dir=tmp_path)

    assert result["n_with_oa_fulltext"] == 1
    assert result["n_abstract_fallback"] == 1
    papers = {p["pmid"]: p for p in result["papers"]}
    assert papers["11111"]["source_used"] == SRC_PMC
    assert papers["11111"]["text"] == fulltext_body
    assert papers["22222"]["source_used"] == SRC_ABSTRACT
    assert papers["22222"]["text"] == "Abstract B."


def test_build_fulltext_corpus_caches_to_disk(tmp_path: Path):
    """Result is written to prep_dir/{GENE}.json and reloaded on second call."""
    from affinage.fulltext import build_fulltext_corpus

    corpus_meta = [{"pmid": "11111", "title": "X"}]

    with patch("affinage.fulltext.pmids_to_pmcids", return_value={"11111": None}):
        with patch("affinage.fulltext.fetch_abstracts_for_fallback", return_value={}):
            with patch(
                "affinage.fulltext._retrieve_fulltext_cascade",
                side_effect=_mock_cascade_returns_abstract,
            ):
                result1 = build_fulltext_corpus("CACHEGENE", corpus_meta, prep_dir=tmp_path)

    cache_file = tmp_path / "CACHEGENE.json"
    assert cache_file.exists()
    cached = json.loads(cache_file.read_text())
    assert cached["gene"] == "CACHEGENE"

    # Second call should return cache without hitting pmids_to_pmcids again.
    with patch("affinage.fulltext.pmids_to_pmcids") as mock_conv:
        result2 = build_fulltext_corpus("CACHEGENE", corpus_meta, prep_dir=tmp_path)
        mock_conv.assert_not_called()

    assert result2["n_papers"] == result1["n_papers"]


def test_build_fulltext_corpus_empty_corpus_meta(tmp_path: Path):
    """Empty corpus_meta → result with zero papers and no network calls."""
    from affinage.fulltext import build_fulltext_corpus

    with patch("affinage.fulltext.pmids_to_pmcids") as mock_conv:
        result = build_fulltext_corpus("EMPTYGENE", [], prep_dir=tmp_path)
        mock_conv.assert_not_called()

    assert result["n_papers"] == 0
    assert result["n_with_oa_fulltext"] == 0
    assert result["n_abstract_fallback"] == 0
    assert result["total_chars"] == 0


# ---------------------------------------------------------------------------
# (d) New: cascade order / first-success-wins
# ---------------------------------------------------------------------------


def test_cascade_pmc_wins_first():
    """When PMC efetch succeeds, Europe PMC and Unpaywall are not called."""
    from affinage.fulltext import SRC_PMC, _retrieve_fulltext_cascade

    meta = {"pmid": "11111", "is_preprint": False}
    pubmed_info = {"abstract": "abstract text", "doi": "10.1000/test"}

    with patch("affinage.fulltext.fetch_fulltext_pmc", return_value="Full PMC text"):
        with patch("affinage.fulltext.fetch_fulltext_europepmc") as mock_epmc:
            with patch("affinage.fulltext.fetch_fulltext_unpaywall") as mock_upw:
                text, source = _retrieve_fulltext_cascade(meta, "PMC100001", pubmed_info)

    assert source == SRC_PMC
    assert text == "Full PMC text"
    mock_epmc.assert_not_called()
    mock_upw.assert_not_called()


def test_cascade_europepmc_wins_when_pmc_fails():
    """When PMC efetch returns None, Europe PMC is tried next."""
    from affinage.fulltext import SRC_EPMC, _retrieve_fulltext_cascade

    meta = {"pmid": "11111", "is_preprint": False}
    pubmed_info = {"abstract": "abstract text", "doi": "10.1000/test"}

    with patch("affinage.fulltext.fetch_fulltext_pmc", return_value=None):
        with patch("affinage.fulltext.fetch_fulltext_europepmc", return_value="Europe PMC text"):
            with patch("affinage.fulltext.fetch_fulltext_unpaywall") as mock_upw:
                text, source = _retrieve_fulltext_cascade(meta, "PMC100001", pubmed_info)

    assert source == SRC_EPMC
    assert text == "Europe PMC text"
    mock_upw.assert_not_called()


def test_cascade_unpaywall_wins_when_pmc_and_epmc_fail():
    """When both PMC and Europe PMC fail, Unpaywall is tried."""
    from affinage.fulltext import SRC_UNPAYWALL, _retrieve_fulltext_cascade

    meta = {"pmid": "11111", "is_preprint": False}
    pubmed_info = {"abstract": "fallback abstract", "doi": "10.1000/test"}

    with patch("affinage.fulltext.fetch_fulltext_pmc", return_value=None):
        with patch("affinage.fulltext.fetch_fulltext_europepmc", return_value=None):
            with patch("affinage.fulltext.fetch_fulltext_unpaywall", return_value="Unpaywall text"):
                text, source = _retrieve_fulltext_cascade(meta, None, pubmed_info)

    assert source == SRC_UNPAYWALL
    assert text == "Unpaywall text"


def test_cascade_abstract_when_all_sources_fail():
    """When all retrieval sources fail, abstract fallback is returned (non-blank)."""
    from affinage.fulltext import SRC_ABSTRACT, _retrieve_fulltext_cascade

    meta = {"pmid": "11111", "is_preprint": False}
    pubmed_info = {"abstract": "PubMed abstract text", "doi": "10.1000/test"}

    with patch("affinage.fulltext.fetch_fulltext_pmc", return_value=None):
        with patch("affinage.fulltext.fetch_fulltext_europepmc", return_value=None):
            with patch("affinage.fulltext.fetch_fulltext_unpaywall", return_value=None):
                text, source = _retrieve_fulltext_cascade(meta, None, pubmed_info)

    assert source == SRC_ABSTRACT
    assert text == "PubMed abstract text"  # non-blank: from pubmed_info


def test_cascade_preprint_tries_ppr_not_pmc():
    """Preprints skip PMC and Europe PMC (journal path) and go directly to PPR."""
    from affinage.fulltext import SRC_PREPRINT, _retrieve_fulltext_cascade

    meta = {
        "pmid": None,
        "is_preprint": True,
        "url": "https://doi.org/10.1101/2025.01.01.000000",
    }
    pubmed_info = {"abstract": "", "doi": ""}

    with patch("affinage.fulltext.fetch_fulltext_pmc") as mock_pmc:
        with patch("affinage.fulltext.fetch_fulltext_europepmc") as mock_epmc:
            with patch(
                "affinage.fulltext.fetch_fulltext_preprint", return_value="Preprint full text"
            ):
                text, source = _retrieve_fulltext_cascade(meta, None, pubmed_info)

    assert source == SRC_PREPRINT
    assert text == "Preprint full text"
    mock_pmc.assert_not_called()
    mock_epmc.assert_not_called()


# ---------------------------------------------------------------------------
# (e) Europe PMC fullTextXML parsing
# ---------------------------------------------------------------------------


def _epmc_fulltext_xml(body_xml: str) -> MagicMock:
    """Fake response for an Europe PMC fullTextXML endpoint."""
    xml_doc = f'<?xml version="1.0"?><article><body>{body_xml}</body></article>'
    mock = MagicMock()
    mock.status_code = 200
    mock.raise_for_status.return_value = None
    mock.text = xml_doc
    return mock


def test_fetch_fulltext_europepmc_parses_body():
    """Europe PMC fullTextXML body paragraphs are extracted correctly."""
    from affinage.fulltext import fetch_fulltext_europepmc

    body = "<sec><p>Intro text.</p></sec><sec><p>Results text.</p></sec>"

    epmc_search_resp = MagicMock()
    epmc_search_resp.raise_for_status.return_value = None
    epmc_search_resp.json.return_value = {
        "resultList": {"result": [{"source": "MED", "id": "11111"}]}
    }

    with patch("affinage.fulltext.requests.get") as mock_get:
        with patch("affinage.fulltext.time.sleep"):
            mock_get.side_effect = [epmc_search_resp, _epmc_fulltext_xml(body)]
            text = fetch_fulltext_europepmc("11111")

    assert text is not None
    assert "Intro text." in text
    assert "Results text." in text


def test_fetch_fulltext_europepmc_returns_none_when_not_found():
    """Europe PMC returns None when the article is not indexed."""
    from affinage.fulltext import fetch_fulltext_europepmc

    epmc_search_resp = MagicMock()
    epmc_search_resp.raise_for_status.return_value = None
    epmc_search_resp.json.return_value = {"resultList": {"result": []}}

    with patch("affinage.fulltext.requests.get", return_value=epmc_search_resp):
        with patch("affinage.fulltext.time.sleep"):
            result = fetch_fulltext_europepmc("99999")

    assert result is None


# ---------------------------------------------------------------------------
# (f) Unpaywall PDF path selection + graceful skip on extraction failure
# ---------------------------------------------------------------------------


def _unpaywall_json_response(best_oa_location: dict | None) -> MagicMock:
    """Fake Unpaywall API response."""
    mock = MagicMock()
    mock.status_code = 200
    mock.raise_for_status.return_value = None
    mock.json.return_value = {"best_oa_location": best_oa_location}
    return mock


def test_fetch_fulltext_unpaywall_uses_pdf_url():
    """Unpaywall prefers url_for_pdf when available."""
    from affinage.fulltext import fetch_fulltext_unpaywall

    oa_loc = {"url_for_pdf": "https://example.com/paper.pdf", "url": "https://example.com/landing"}

    api_resp = _unpaywall_json_response(oa_loc)
    pdf_resp = MagicMock()
    pdf_resp.status_code = 200
    pdf_resp.raise_for_status.return_value = None
    pdf_resp.headers = {"Content-Type": "application/pdf"}
    pdf_resp.content = b"%PDF fake bytes"

    with patch("affinage.fulltext.requests.get", side_effect=[api_resp, pdf_resp]):
        with patch("affinage.fulltext.time.sleep"):
            with patch(
                "affinage.fulltext._extract_text_from_pdf_bytes", return_value="Extracted PDF text"
            ):
                text = fetch_fulltext_unpaywall("10.1000/test")

    assert text == "Extracted PDF text"


def test_fetch_fulltext_unpaywall_graceful_skip_when_extraction_fails():
    """When PDF extraction raises an exception, None is returned (no crash)."""
    from affinage.fulltext import fetch_fulltext_unpaywall

    oa_loc = {"url_for_pdf": "https://example.com/paper.pdf", "url": None}

    api_resp = _unpaywall_json_response(oa_loc)
    pdf_resp = MagicMock()
    pdf_resp.status_code = 200
    pdf_resp.raise_for_status.return_value = None
    pdf_resp.headers = {"Content-Type": "application/pdf"}
    pdf_resp.content = b"%PDF garbage"

    with patch("affinage.fulltext.requests.get", side_effect=[api_resp, pdf_resp]):
        with patch("affinage.fulltext.time.sleep"):
            with patch(
                "affinage.fulltext._extract_text_from_pdf_bytes",
                side_effect=RuntimeError("corrupt PDF"),
            ):
                result = fetch_fulltext_unpaywall("10.1000/test")

    # Should not raise, should return None.
    assert result is None


def test_fetch_fulltext_unpaywall_returns_none_when_no_oa_location():
    """None best_oa_location → returns None without crashing."""
    from affinage.fulltext import fetch_fulltext_unpaywall

    api_resp = _unpaywall_json_response(None)

    with patch("affinage.fulltext.requests.get", return_value=api_resp):
        with patch("affinage.fulltext.time.sleep"):
            result = fetch_fulltext_unpaywall("10.1000/nope")

    assert result is None


# ---------------------------------------------------------------------------
# (g) Per-gene char-budget demotion logic
# ---------------------------------------------------------------------------


def test_build_fulltext_corpus_budget_demotes_excess_papers(tmp_path: Path):
    """Papers beyond max_chars budget are demoted to abstract even when full text exists."""
    from affinage.fulltext import SRC_ABSTRACT, SRC_PMC, build_fulltext_corpus

    # Paper 1: 400k chars of full text; paper 2: would push over a 500k budget.
    paper1_text = "A" * 400_000
    paper2_text = "B" * 200_000
    abstract2 = "Short abstract for paper 2."

    corpus_meta = [
        {"pmid": "11111", "title": "Big paper"},
        {"pmid": "22222", "title": "Second paper"},
    ]

    def _cascade(meta, pmcid, pubmed_info):
        pmid = str(meta.get("pmid", ""))
        if pmid == "11111":
            return paper1_text, SRC_PMC
        return paper2_text, SRC_PMC

    def _abs_info(pmids):
        return {
            "11111": {"abstract": "abstract1", "doi": ""},
            "22222": {"abstract": abstract2, "doi": ""},
        }

    pmcid_map = {"11111": "PMC1", "22222": "PMC2"}
    with patch("affinage.fulltext.pmids_to_pmcids", return_value=pmcid_map):
        with patch("affinage.fulltext.fetch_abstracts_for_fallback", side_effect=_abs_info):
            with patch("affinage.fulltext._retrieve_fulltext_cascade", side_effect=_cascade):
                result = build_fulltext_corpus(
                    "BUDGETGENE", corpus_meta, prep_dir=tmp_path, max_chars=500_000
                )

    papers = {p["pmid"]: p for p in result["papers"]}
    # Paper 1 fits in budget → full text.
    assert papers["11111"]["source_used"] == SRC_PMC
    assert papers["11111"]["n_chars"] == 400_000
    # Paper 2 would exceed budget → demoted to abstract.
    assert papers["22222"]["source_used"] == SRC_ABSTRACT
    assert papers["22222"]["text"] == abstract2
    assert papers["22222"]["demoted_for_budget"] is True

    assert result["n_demoted_to_abstract_for_budget"] == 1
    assert result["n_with_oa_fulltext"] == 1


def test_build_fulltext_corpus_source_counts_in_result(tmp_path: Path):
    """Result dict includes source_counts breakdown."""
    from affinage.fulltext import SRC_ABSTRACT, SRC_PMC, build_fulltext_corpus

    corpus_meta = [
        {"pmid": "11111", "title": "Paper A"},
        {"pmid": "22222", "title": "Paper B"},
    ]

    def _cascade(meta, pmcid, pubmed_info):
        if str(meta.get("pmid")) == "11111":
            return "full text", SRC_PMC
        abstract = pubmed_info.get("abstract", "") or ""
        return abstract, SRC_ABSTRACT

    def _abs_info(pmids):
        return {"11111": {"abstract": "a1", "doi": ""}, "22222": {"abstract": "a2", "doi": ""}}

    with patch("affinage.fulltext.pmids_to_pmcids", return_value={"11111": "PMC1", "22222": None}):
        with patch("affinage.fulltext.fetch_abstracts_for_fallback", side_effect=_abs_info):
            with patch("affinage.fulltext._retrieve_fulltext_cascade", side_effect=_cascade):
                result = build_fulltext_corpus("COUNTGENE", corpus_meta, prep_dir=tmp_path)

    sc = result["source_counts"]
    assert sc.get(SRC_PMC, 0) == 1
    assert sc.get(SRC_ABSTRACT, 0) == 1
