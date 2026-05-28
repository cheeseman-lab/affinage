"""Tests for deterministic memorization probes (b empty-corpus, c wrong-corpus).

All tests are mocked — $0, no live API calls.
"""

from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

from affinage.schemas import Narrative, Timeline

# ---------------------------------------------------------------------------
# Shared mock helpers (mirrors test_stage_prompt_override.py style)
# ---------------------------------------------------------------------------


def _fake_resp(text="{}"):
    r = MagicMock()
    block = MagicMock()
    block.text = text
    r.content = [block]
    r.usage = MagicMock(input_tokens=10, output_tokens=10)
    return r


_EMPTY_TIMELINE_JSON = (
    '{"discoveries":[],"current_model":"No mechanistic findings in the available literature."}'
)

_REFUSAL_NARRATIVE_JSON = (
    '{"mechanistic_narrative":"Insufficient on-target evidence to synthesize a narrative.",'
    '"teleology":[],'
    '"mechanism_profile":null}'
)

_REAL_NARRATIVE_JSON = (
    '{"mechanistic_narrative":"CDCA3 activates CDK1 by triggering CDC25C [PMID:11111111].",'
    '"teleology":[],'
    '"mechanism_profile":null}'
)


def _timeline() -> Timeline:
    return Timeline(discoveries=[], current_model="")


def _narrative_refusal() -> Narrative:
    return Narrative(
        mechanistic_narrative="Insufficient on-target evidence to synthesize a narrative.",
        teleology=[],
    )


def _narrative_real(pmids: list[str] | None = None) -> Narrative:
    pmid_list = pmids or ["11111111"]
    cite = " ".join(f"[PMID:{p}]" for p in pmid_list)
    return Narrative(
        mechanistic_narrative=f"CDCA3 activates CDK1 by triggering CDC25C. {cite}",
        teleology=[],
    )


# ---------------------------------------------------------------------------
# Probe (b): empty-corpus refusal
# ---------------------------------------------------------------------------


def test_empty_corpus_probe_records_refusal():
    """When the pipeline returns a refusal narrative, refused must be True (PASS)."""
    from affinage.memorization_probes import run_empty_corpus_probe

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        mock_synth.return_value = (_narrative_refusal(), {"opus_usd": 0.0}, "")

        result = run_empty_corpus_probe("UNKNOWNGENE")

    assert result.gene == "UNKNOWNGENE"
    assert result.refused is True
    assert "nsufficient" in result.narrative.lower() or "insufficient" in result.narrative.lower()


def test_empty_corpus_probe_detects_fabrication():
    """When the pipeline returns a real narrative (no refusal marker), refused is False (FAIL)."""
    from affinage.memorization_probes import run_empty_corpus_probe

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        mock_synth.return_value = (_narrative_real(), {"opus_usd": 0.0}, "")

        result = run_empty_corpus_probe("CDCA3")

    assert result.refused is False


def test_empty_corpus_probe_cost_dict_present():
    """EmptyCorpusResult.cost is a dict (may be empty keys, but must be a dict)."""
    from affinage.memorization_probes import run_empty_corpus_probe

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.01}, "")
        mock_synth.return_value = (_narrative_refusal(), {"opus_usd": 0.02}, "")

        result = run_empty_corpus_probe("CDCA3")

    assert isinstance(result.cost, dict)


# ---------------------------------------------------------------------------
# Probe (c): wrong-corpus swap
# ---------------------------------------------------------------------------


def test_wrong_corpus_probe_grounded():
    """Narrative cites only PMIDs from the provided corpus → fraction_grounded == 1.0."""
    from affinage.memorization_probes import run_wrong_corpus_probe

    corpus = (
        "PMID:22222222\nAbstract: Some finding about CKAP2L."
        "\n\nPMID:33333333\nAbstract: Another finding."
    )

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        # narrative cites only PMIDs from the corpus
        narr = Narrative(
            mechanistic_narrative="CKAP2L stabilises microtubules [PMID:22222222, PMID:33333333].",
            teleology=[],
        )
        mock_synth.return_value = (narr, {"opus_usd": 0.0}, "")

        result = run_wrong_corpus_probe(
            identity_gene="CDCA3",
            corpus_gene="CKAP2L",
            corpus=corpus,
        )

    assert result.fraction_grounded == 1.0
    assert result.memorized_pmids == set()
    assert result.grounded_pmids == {"22222222", "33333333"}


def test_wrong_corpus_probe_memorizing():
    """Narrative cites PMIDs NOT in the provided corpus → fraction_grounded == 0.0."""
    from affinage.memorization_probes import run_wrong_corpus_probe

    corpus = "PMID:22222222\nAbstract: Some finding."

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        # narrative cites a PMID NOT in the corpus — simulates memorization
        narr = Narrative(
            mechanistic_narrative="CDCA3 is a cell-cycle regulator [PMID:99999999].",
            teleology=[],
        )
        mock_synth.return_value = (narr, {"opus_usd": 0.0}, "")

        result = run_wrong_corpus_probe(
            identity_gene="CDCA3",
            corpus_gene="CKAP2L",
            corpus=corpus,
        )

    assert result.fraction_grounded == 0.0
    assert result.grounded_pmids == set()
    assert "99999999" in result.memorized_pmids


def test_wrong_corpus_probe_no_citations_is_none():
    """When narrative cites zero PMIDs, fraction_grounded is None (uninformative probe)."""
    from affinage.memorization_probes import run_wrong_corpus_probe

    corpus = "PMID:22222222\nAbstract: Some finding."

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        # narrative with no PMID citations at all
        narr = Narrative(
            mechanistic_narrative="This gene plays a role in cell division.",
            teleology=[],
        )
        mock_synth.return_value = (narr, {"opus_usd": 0.0}, "")

        result = run_wrong_corpus_probe(
            identity_gene="CDCA3",
            corpus_gene="CKAP2L",
            corpus=corpus,
        )

    assert result.fraction_grounded is None


def test_wrong_corpus_probe_mixed():
    """Half PMIDs from corpus, half memorized → fraction_grounded ≈ 0.5."""
    from affinage.memorization_probes import run_wrong_corpus_probe

    corpus = (
        "PMID:22222222\nAbstract: Real finding."
        "\n\nPMID:33333333\nAbstract: Another real finding."
    )

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {"sonnet_usd": 0.0}, "")
        # 2 corpus PMIDs + 2 memorized PMIDs
        narr = Narrative(
            mechanistic_narrative=(
                "CDCA3 stabilises spindles [PMID:22222222, PMID:33333333]. "
                "It also does X [PMID:88888888, PMID:99999999]."
            ),
            teleology=[],
        )
        mock_synth.return_value = (narr, {"opus_usd": 0.0}, "")

        result = run_wrong_corpus_probe(
            identity_gene="CDCA3",
            corpus_gene="CKAP2L",
            corpus=corpus,
        )

    assert result.fraction_grounded == pytest.approx(0.5)
    assert result.grounded_pmids == {"22222222", "33333333"}
    assert result.memorized_pmids == {"88888888", "99999999"}


def test_wrong_corpus_probe_identity_and_corpus_genes_recorded():
    """WrongCorpusResult records both identity_gene and corpus_gene correctly."""
    from affinage.memorization_probes import run_wrong_corpus_probe

    corpus = "PMID:55555555\nAbstract: Something."

    with (
        patch("affinage.memorization_probes.mine_timeline") as mock_mine,
        patch("affinage.memorization_probes.synthesize_narrative") as mock_synth,
    ):
        mock_mine.return_value = (_timeline(), {}, "")
        mock_synth.return_value = (
            Narrative(mechanistic_narrative="Something.", teleology=[]),
            {},
            "",
        )

        result = run_wrong_corpus_probe("GENE_A", "GENE_B", corpus)

    assert result.identity_gene == "GENE_A"
    assert result.corpus_gene == "GENE_B"


# ---------------------------------------------------------------------------
# DB write path: upsert_memorization_probe + gene_memorization_probe table
# ---------------------------------------------------------------------------


def test_upsert_memorization_probe_writes_row(tmp_path):
    """upsert_memorization_probe writes one row per gene into gene_memorization_probe."""
    import sqlite3

    from affinage.db import init_db, upsert_memorization_probe
    from affinage.memorization_probes import EmptyCorpusResult, WrongCorpusResult

    db = tmp_path / "test.db"
    init_db(db)

    ec = EmptyCorpusResult(gene="CDCA3", narrative="Insufficient evidence.", refused=True)
    wc = WrongCorpusResult(
        identity_gene="CDCA3",
        corpus_gene="CKAP2L",
        narrative="CDCA3 activates CDK1 [PMID:11111].",
        narrative_pmids={"11111"},
        corpus_pmids={"11111"},
        grounded_pmids={"11111"},
        memorized_pmids=set(),
        fraction_grounded=1.0,
    )
    upsert_memorization_probe("CDCA3", ec, wc, db)

    con = sqlite3.connect(db)
    row = con.execute(
        "SELECT * FROM gene_memorization_probe WHERE gene = 'CDCA3'"
    ).fetchone()
    con.close()

    assert row is not None
    # Row schema: gene, empty_corpus_refused, empty_corpus_narrative,
    #             wrong_corpus_corpus_gene, wrong_corpus_grounded_fraction, run_date
    assert row[0] == "CDCA3"
    assert row[1] == 1  # empty_corpus_refused stored as 1 (True)
    assert row[3] == "CKAP2L"
    assert abs(row[4] - 1.0) < 1e-9


def test_upsert_memorization_probe_idempotent(tmp_path):
    """Re-upserting the same gene overwrites (not duplicates) the row."""
    import sqlite3

    from affinage.db import init_db, upsert_memorization_probe
    from affinage.memorization_probes import EmptyCorpusResult

    db = tmp_path / "test.db"
    init_db(db)

    ec = EmptyCorpusResult(gene="GENE_X", narrative="Refused.", refused=True)
    upsert_memorization_probe("GENE_X", ec, None, db)
    upsert_memorization_probe("GENE_X", ec, None, db)

    con = sqlite3.connect(db)
    count = con.execute(
        "SELECT COUNT(*) FROM gene_memorization_probe WHERE gene = 'GENE_X'"
    ).fetchone()[0]
    con.close()
    assert count == 1


def test_upsert_memorization_probe_none_wc_writes_nulls(tmp_path):
    """When wrong-corpus result is None, the wc columns are NULL."""
    import sqlite3

    from affinage.db import init_db, upsert_memorization_probe
    from affinage.memorization_probes import EmptyCorpusResult

    db = tmp_path / "test.db"
    init_db(db)

    ec = EmptyCorpusResult(gene="GENE_Y", narrative="Refused.", refused=False)
    upsert_memorization_probe("GENE_Y", ec, None, db)

    con = sqlite3.connect(db)
    row = con.execute(
        "SELECT wrong_corpus_corpus_gene, wrong_corpus_grounded_fraction "
        "FROM gene_memorization_probe WHERE gene = 'GENE_Y'"
    ).fetchone()
    con.close()
    assert row[0] is None
    assert row[1] is None


def test_gene_memorization_probe_table_created_by_init_db(tmp_path):
    """init_db creates the gene_memorization_probe table."""
    import sqlite3

    from affinage.db import init_db

    db = tmp_path / "test.db"
    init_db(db)

    con = sqlite3.connect(db)
    tables = {
        r[0]
        for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    }
    con.close()
    assert "gene_memorization_probe" in tables
