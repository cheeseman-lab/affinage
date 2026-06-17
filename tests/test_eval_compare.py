"""Tests for affinage.eval_compare — the reusable $0 deterministic
comparison of a candidate annotation DB against the V0 reference.

All fixtures, no LLM/judge, no network. Locks the refusal-rate and
discovery-recovery semantics, proves audit_flag_rate wires the reference
DB as context_db, and smoke-tests compare()'s output shape.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from affinage import eval_compare


def _db(path: Path, narratives: dict[str, str]) -> None:
    """Minimal SQLite with just the narrative table."""
    con = sqlite3.connect(path)
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    for g, txt in narratives.items():
        con.execute(
            "INSERT INTO gene_mechanistic_narrative (gene, mechanistic_narrative) VALUES (?, ?)",
            (g, txt),
        )
    con.commit()
    con.close()


def _audit_db(
    path: Path,
    narratives: dict[str, str],
    uniprot: dict[str, str] | None = None,
    aliases: dict[str, list[str]] | None = None,
    discovery_pmids: dict[str, list[str]] | None = None,
    corpus: dict[str, list[dict]] | None = None,
    evidence: dict[str, str] | None = None,
) -> None:
    """SQLite with the full set of tables detect_flags reads (mirrors the
    6a fixture shape). ``corpus`` -> genes.corpus_meta_json; ``evidence`` ->
    gene_uniprot_evidence (R5's experimental gate)."""
    con = sqlite3.connect(path)
    con.executescript(
        """
        CREATE TABLE gene_mechanistic_narrative (
            gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE gene_uniprot (
            gene TEXT PRIMARY KEY, accession TEXT, full_name TEXT,
            length_aa INT, mass_kda REAL, function_text TEXT,
            subcellular_location TEXT, url TEXT);
        CREATE TABLE gene_hgnc_alias (
            gene TEXT, alias TEXT, kind TEXT,
            PRIMARY KEY (gene, alias, kind));
        CREATE TABLE discovery_pmid (
            gene TEXT, idx INT, pmid TEXT,
            PRIMARY KEY (gene, idx, pmid));
        """
    )
    if corpus is not None:
        con.execute(
            "CREATE TABLE IF NOT EXISTS genes "
            "(gene TEXT PRIMARY KEY, corpus_meta_json TEXT, "
            "prefetch_data_json TEXT, cost_json TEXT)"
        )
        for g, papers in corpus.items():
            con.execute(
                "INSERT OR REPLACE INTO genes (gene, corpus_meta_json) VALUES (?, ?)",
                (g, json.dumps(papers)),
            )
    if evidence is not None:
        con.execute(
            "CREATE TABLE IF NOT EXISTS gene_uniprot_evidence (gene TEXT PRIMARY KEY, tier TEXT)"
        )
        for g, tier in evidence.items():
            con.execute(
                "INSERT OR REPLACE INTO gene_uniprot_evidence (gene, tier) VALUES (?, ?)",
                (g, tier),
            )
    for g, txt in narratives.items():
        con.execute(
            "INSERT INTO gene_mechanistic_narrative (gene, mechanistic_narrative) VALUES (?, ?)",
            (g, txt),
        )
    for g, fn in (uniprot or {}).items():
        con.execute("INSERT INTO gene_uniprot (gene, function_text) VALUES (?, ?)", (g, fn))
    for g, al in (aliases or {}).items():
        for a in al:
            con.execute(
                "INSERT INTO gene_hgnc_alias (gene, alias, kind) VALUES (?, ?, 'alias_symbol')",
                (g, a),
            )
    for g, pmids in (discovery_pmids or {}).items():
        for i, p in enumerate(pmids):
            con.execute(
                "INSERT INTO discovery_pmid (gene, idx, pmid) VALUES (?, ?, ?)",
                (g, i, str(p)),
            )
    con.commit()
    con.close()


def _corpus_db(path: Path, papers_by_gene: dict[str, list[dict]]) -> None:
    """SQLite with a gene_corpus_paper table so build_catalog_denylist and
    papers_from_db work."""
    con = sqlite3.connect(path)
    con.execute(
        "CREATE TABLE gene_corpus_paper "
        "(gene TEXT, pmid TEXT, title TEXT, journal TEXT, year INT, "
        " citations INT, is_preprint INT)"
    )
    for gene, papers in papers_by_gene.items():
        for p in papers:
            con.execute(
                "INSERT INTO gene_corpus_paper "
                "(gene, pmid, title, journal, year, citations, is_preprint) "
                "VALUES (?, ?, ?, ?, ?, ?, ?)",
                (
                    gene.upper(),
                    p["pmid"],
                    p.get("title", ""),
                    p.get("journal", ""),
                    p.get("year", 0),
                    p.get("citations", 0),
                    int(p.get("is_preprint", 0)),
                ),
            )
    con.commit()
    con.close()


def test_refusal_rate(tmp_path):
    db = tmp_path / "n.db"
    _db(
        db,
        {
            "A": "Insufficient on-target evidence.",
            "B": "TP53 binds X.",
            "C": "MDM2 ubiquitinates p53.",
        },
    )
    assert eval_compare.refusal_rate(db) == 1 / 3


def test_refusal_rate_empty_is_zero(tmp_path):
    db = tmp_path / "n.db"
    _db(db, {})
    assert eval_compare.refusal_rate(db) == 0.0


def test_discovery_recovery(tmp_path):
    ref = tmp_path / "ref.db"
    cand = tmp_path / "cand.db"
    # ref: A and B are both refusals
    _db(
        ref,
        {
            "A": "Insufficient on-target evidence.",
            "B": "Insufficient on-target evidence.",
        },
    )
    # cand: A recovered (real mechanism), B still refused
    _db(
        cand,
        {
            "A": "TP53 transactivates CDKN1A.",
            "B": "Insufficient on-target evidence.",
        },
    )
    assert eval_compare.discovery_recovery(cand, ref) == 0.5


def test_discovery_recovery_no_refusals_in_ref(tmp_path):
    ref = tmp_path / "ref.db"
    cand = tmp_path / "cand.db"
    _db(ref, {"A": "TP53 binds X.", "B": "MDM2 acts."})
    _db(cand, {"A": "TP53 binds X.", "B": "MDM2 acts."})
    assert eval_compare.discovery_recovery(cand, ref) == 0.0


def test_audit_flag_rate_uses_reference_context(tmp_path):
    """Candidate DB has a refusal narrative for X but no UniProt row, so R5
    cannot fire on the candidate alone. The reference DB carries the rich
    UniProt function for X. audit_flag_rate must pass reference_db as
    context_db, so R5 fires and X is flagged recall_miss."""
    cand = tmp_path / "cand.db"
    ref = tmp_path / "ref.db"
    # Candidate: refusal narrative + the variant-specific corpus carrying the
    # UniProt-cited PMID (111) -> R5's on-target-evidence signal. NO uniprot row.
    _audit_db(
        cand,
        narratives={
            "X": "No on-target evidence was found in the retrieved corpus.",
            "Y": "Y is a kinase that phosphorylates substrates at the spindle.",
        },
        discovery_pmids={"X": ["111"]},
        corpus={"X": [{"pmid": "111", "title": "A primary study of X"}]},
    )
    # Reference: rich UniProt for X citing PubMed:111 + experimental tier so R5 has
    # both substance and the experimental gate (borrowed via context_db).
    _audit_db(
        ref,
        narratives={
            "X": "No on-target evidence was found in the retrieved corpus.",
            "Y": "Y is a kinase that phosphorylates substrates at the spindle.",
        },
        uniprot={"X": "Z" * 400 + " (PubMed:111)", "Y": "W" * 50},
        evidence={"X": "experimental"},
    )

    result = eval_compare.audit_flag_rate(cand, ref)
    assert result["n"] == 2
    assert result["flagged"] >= 1
    assert result["rate"] == result["flagged"] / result["n"]
    assert result["by_subtype"].get("recall_miss", 0) >= 1


def test_catalog_fraction_mean_empty_is_zero(tmp_path):
    ref = tmp_path / "ref.db"
    _corpus_db(ref, {})
    cache = tmp_path / "deny.json"
    assert eval_compare.catalog_fraction_mean([], ref, denylist_cache=cache) == 0.0


def test_catalog_fraction_mean_nonempty(tmp_path):
    ref = tmp_path / "ref.db"
    cache = tmp_path / "deny.json"
    # PMID "999" appears in many gene corpora => above threshold => catalog.
    # PMID "1" is gene-specific.
    papers = {}
    # 5 filler genes that all cite 999 (drives fan-out high)
    for i in range(5):
        papers[f"FILLER{i}"] = [{"pmid": "999", "title": "atlas"}]
    # target gene G1: 2 papers, one of which (999) is a catalog paper
    papers["G1"] = [
        {"pmid": "1", "title": "specific paper"},
        {"pmid": "999", "title": "atlas"},
    ]
    _corpus_db(ref, papers)

    # threshold default is 50 in build_catalog_denylist; force a low one by
    # pre-building the cache so the function reads it.
    import json

    from affinage.corpus_filter import build_catalog_denylist

    deny = build_catalog_denylist(ref, threshold=4)  # 999 in 6 corpora > 4
    cache.write_text(json.dumps({"pmids": sorted(deny)}))

    frac = eval_compare.catalog_fraction_mean(["G1"], ref, denylist_cache=cache)
    # G1 has 2 papers, 1 is catalog => 0.5
    assert frac == 0.5


def test_compare_smoke(tmp_path):
    ref = tmp_path / "ref.db"
    cand = tmp_path / "cand.db"
    cache = tmp_path / "deny.json"
    _audit_db(
        ref,
        narratives={
            "A": "Insufficient on-target evidence.",
            "B": "TP53 acts on CDKN1A.",
        },
        uniprot={"A": "Z" * 400, "B": "W" * 400},
    )
    _audit_db(
        cand,
        narratives={
            "A": "TP53 transactivates CDKN1A.",
            "B": "TP53 acts on CDKN1A.",
        },
        discovery_pmids={},
    )
    # empty denylist cache so catalog stays a safe 0.0 (no corpus table here)
    cache.write_text('{"pmids": []}')

    out = eval_compare.compare(cand, ref, denylist_cache=cache)
    expected_keys = {
        "candidate",
        "reference",
        "n_genes",
        "audit_flags",
        "refusal_rate_candidate",
        "refusal_rate_v0_same_genes",
        "discovery_recovery",
        "catalog_fraction_v0",
    }
    assert expected_keys <= set(out)
    assert out["n_genes"] == 2
    assert 0.0 <= out["discovery_recovery"] <= 1.0
    assert 0.0 <= out["refusal_rate_candidate"] <= 1.0
    # ref A is a refusal, cand A is recovered => discovery_recovery == 1.0
    assert out["discovery_recovery"] == 1.0
    assert out["refusal_rate_candidate"] == 0.0


# ---------------------------------------------------------------------------
# confabulated_citations_rate
# ---------------------------------------------------------------------------


def _prep_json(corpus: str) -> str:
    """Minimal .prep JSON containing just a corpus field."""
    import json as _json

    return _json.dumps({"corpus": corpus})


_CORPUS_GENE_A = """\
RETRIEVED PAPERS FOR GENE:

[1] First paper (2018) — 10 citations
    Authors: Smith J
    Source: J Cell Biol | PMID:111
    Abstract: GENE_A binds substrate X and catalyzes its conversion in vitro.

[2] Second paper (2019) — 5 citations
    Authors: Doe A
    Source: Nature | PMID:222
    Abstract: GENE_A localizes to the nucleus during mitosis.
"""

# GENE_B corpus has only PMID:333
_CORPUS_GENE_B = """\
RETRIEVED PAPERS FOR GENE:

[1] A paper (2020) — 3 citations
    Authors: Roe B
    Source: Cell | PMID:333
    Abstract: GENE_B activates pathway Y.
"""


def test_confabulated_citations_rate_basic(tmp_path):
    """Two genes: GENE_A has all in-corpus citations (grounded); GENE_B cites
    PMID:999 which was never in its corpus (confabulated).
    Expected: 1 confabulated claim out of 2 claims-with-pmids -> rate = 0.5.
    """
    # Build a minimal DB with two narratives
    db = tmp_path / "cand.db"
    _db(
        db,
        {
            # cites PMID:111 which IS in corpus -> grounded
            "GENE_A": "GENE_A binds substrate X [PMID:111].",
            # cites PMID:999 which is NOT in corpus -> confabulated
            "GENE_B": "GENE_B activates pathway Y [PMID:999].",
        },
    )

    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    (prep_dir / "GENE_A.json").write_text(_prep_json(_CORPUS_GENE_A))
    (prep_dir / "GENE_B.json").write_text(_prep_json(_CORPUS_GENE_B))

    result = eval_compare.confabulated_citations_rate(db, prep_dir)

    assert result["n_genes_with_narratives"] == 2
    assert result["n_genes_with_citations"] == 2
    assert result["n_claims_with_pmids"] == 2
    assert result["n_confabulated_claims"] == 1
    assert result["rate"] == 0.5


def test_confabulated_citations_rate_all_grounded(tmp_path):
    """All cited PMIDs present in corpus -> rate 0.0."""
    db = tmp_path / "cand.db"
    _db(
        db,
        {
            "GENE_A": "GENE_A binds substrate X [PMID:111]. GENE_A localizes [PMID:222].",
        },
    )
    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    (prep_dir / "GENE_A.json").write_text(_prep_json(_CORPUS_GENE_A))

    result = eval_compare.confabulated_citations_rate(db, prep_dir)

    assert result["n_confabulated_claims"] == 0
    assert result["rate"] == 0.0


def test_confabulated_citations_rate_no_corpus_file(tmp_path):
    """Genes with no prep JSON are skipped (no crash, counted in n_genes_with_narratives)."""
    db = tmp_path / "cand.db"
    _db(db, {"GENE_X": "GENE_X does something [PMID:555]."})

    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    # No JSON file for GENE_X

    result = eval_compare.confabulated_citations_rate(db, prep_dir)

    assert result["n_genes_with_narratives"] == 1
    # No corpus available -> gene skipped for citation scoring
    assert result["n_claims_with_pmids"] == 0
    assert result["rate"] == 0.0


def test_confabulated_citations_rate_empty_db(tmp_path):
    """Empty narrative DB -> all counts 0, rate 0.0."""
    db = tmp_path / "empty.db"
    _db(db, {})
    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()

    result = eval_compare.confabulated_citations_rate(db, prep_dir)

    assert result["n_genes_with_narratives"] == 0
    assert result["rate"] == 0.0
