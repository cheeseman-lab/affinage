"""Mocked tests for affinage/fulltext_run.py — the standardized full-text path.

All network/LLM calls patched: zero spend, zero network. Verifies:
  - fulltext_corpus_text rendering
  - annotate_gene_fulltext builds a standard GeneRecord and uses 1M betas
  - soft-failure returns None (no v1 meta / empty papers / empty narrative)
  - run_fulltext_pipeline writes a STANDARD-SCHEMA db (same tables as init_db)
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import affinage.fulltext_run as fr
from affinage.schemas import Discovery, Narrative, Timeline

_TIMELINE = Timeline(
    discoveries=[Discovery(year=2020, finding="does X", method="WB", confidence="High")],
    current_model="test model",
)
_NARRATIVE = Narrative(mechanistic_narrative="A real synthesized narrative.", teleology=[])


def _write_v1_prep(prep: Path, gene: str, aliases=None) -> None:
    prep.mkdir(parents=True, exist_ok=True)
    (prep / f"{gene}.json").write_text(
        json.dumps(
            {
                "corpus_meta": [{"pmid": "111", "title": "Paper one"}],
                "prefetch_data": {"hgnc": {"alias_symbol": aliases or [], "prev_symbol": []}},
            }
        )
    )


def _patch_llm(monkeypatch, timeline=_TIMELINE, narrative=_NARRATIVE, capture=None):
    def fake_mine(gene, corpus, **kwargs):
        if capture is not None:
            capture["mine_kwargs"] = kwargs
        return timeline, {"sonnet_usd": 0.01}, "raw_s1"

    def fake_synth(gene, tl, **kwargs):
        return narrative, {"opus_usd": 0.02}, "raw_s2"

    def fake_ft(gene, corpus_meta, prep_dir=None, max_chars=None):
        return {
            "papers": [
                {
                    "pmid": "111",
                    "title": "Paper one",
                    "source_used": "fulltext_pmc",
                    "text": "Full body text here.",
                }
            ]
        }

    monkeypatch.setattr(fr, "mine_timeline", fake_mine)
    monkeypatch.setattr(fr, "synthesize_narrative", fake_synth)
    monkeypatch.setattr(fr, "build_fulltext_corpus", fake_ft)


# ---------------------------------------------------------------------------
# fulltext_corpus_text
# ---------------------------------------------------------------------------


def test_corpus_text_numbered_blocks():
    ft = {
        "papers": [
            {"pmid": "1", "title": "T1", "source_used": "fulltext_pmc", "text": "body1"},
            {"pmid": "2", "title": "T2", "source_used": "abstract", "text": "abs2"},
        ]
    }
    txt = fr.fulltext_corpus_text("BRCA1", ft)
    assert "RETRIEVED PAPERS FOR BRCA1" in txt
    assert "[1] T1 | PMID:1 | source:fulltext_pmc" in txt
    assert "[2] T2 | PMID:2 | source:abstract" in txt
    assert "body1" in txt and "abs2" in txt


# ---------------------------------------------------------------------------
# annotate_gene_fulltext
# ---------------------------------------------------------------------------


def test_annotate_builds_standard_record_with_1m_betas(tmp_path, monkeypatch):
    cap: dict = {}
    _patch_llm(monkeypatch, capture=cap)
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "BRCA1")
    rec = fr.annotate_gene_fulltext(
        "BRCA1", v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft", api_key="k"
    )
    assert rec is not None
    assert rec.gene == "BRCA1"
    assert rec.narrative.mechanistic_narrative == "A real synthesized narrative."
    assert rec.prefetch_data == {}  # viewer bundle omitted, like run_cohort
    assert rec.cost["total_usd"] == 0.03
    # Stage 1 ran with the 1M-context beta
    assert cap["mine_kwargs"]["betas"] == fr.FULLTEXT_BETAS


def test_annotate_returns_none_when_no_v1_meta(tmp_path, monkeypatch):
    _patch_llm(monkeypatch)
    rec = fr.annotate_gene_fulltext(
        "NOPE", v1_prep_dir=tmp_path / ".prep", ft_prep_dir=tmp_path / ".prep_ft"
    )
    assert rec is None


def test_annotate_returns_none_when_papers_empty(tmp_path, monkeypatch):
    _patch_llm(monkeypatch)
    monkeypatch.setattr(fr, "build_fulltext_corpus", lambda *a, **k: {"papers": []})
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "BRCA1")
    rec = fr.annotate_gene_fulltext("BRCA1", v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft")
    assert rec is None


def test_annotate_returns_none_when_narrative_empty(tmp_path, monkeypatch):
    _patch_llm(monkeypatch, narrative=Narrative(mechanistic_narrative="", teleology=[]))
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "BRCA1")
    rec = fr.annotate_gene_fulltext("BRCA1", v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft")
    assert rec is None


def test_annotate_filters_ambiguous_aliases(tmp_path, monkeypatch):
    cap: dict = {}
    _patch_llm(monkeypatch, capture=cap)
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "SLC16A4", aliases=["MCT4", "MCT5"])
    # MCT4 claimed by two genes -> dropped; MCT5 unique -> kept
    owners = {"MCT4": {"SLC16A3", "SLC16A4"}, "MCT5": {"SLC16A4"}}
    fr.annotate_gene_fulltext(
        "SLC16A4", v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft", alias_owners=owners
    )
    assert cap["mine_kwargs"]["aliases"] == ["MCT5"]


# ---------------------------------------------------------------------------
# run_fulltext_pipeline → standard-schema db
# ---------------------------------------------------------------------------


def _table_names(db: Path) -> set[str]:
    con = sqlite3.connect(str(db))
    try:
        return {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    finally:
        con.close()


def test_pipeline_writes_standard_schema(tmp_path, monkeypatch):
    _patch_llm(monkeypatch)
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "BRCA1")
    db = tmp_path / "cohort" / "fulltext.db"

    summary = fr.run_fulltext_pipeline(
        ["BRCA1"], db=db, v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft", workers=1
    )
    assert summary["ok"] == 1 and summary["failed"] == 0

    # Build a reference db via init_db and require the same table set —
    # this is the whole point of standardization (no bespoke fulltext_annotations).
    from affinage.db import init_db

    ref = tmp_path / "ref.db"
    init_db(ref)
    assert _table_names(db) == _table_names(ref)
    assert "fulltext_annotations" not in _table_names(db)

    # And the narrative landed in the standard projection table.
    con = sqlite3.connect(str(db))
    try:
        rows = con.execute(
            "SELECT gene FROM gene_mechanistic_narrative WHERE gene='BRCA1'"
        ).fetchall()
    finally:
        con.close()
    assert rows == [("BRCA1",)]


def test_pipeline_isolates_failures(tmp_path, monkeypatch):
    _patch_llm(monkeypatch)
    v1 = tmp_path / ".prep"
    _write_v1_prep(v1, "GOOD")
    # BAD has no v1 prep -> soft-failure (None), counted as not-ok but not failed
    db = tmp_path / "fulltext.db"
    summary = fr.run_fulltext_pipeline(
        ["GOOD", "BAD"], db=db, v1_prep_dir=v1, ft_prep_dir=tmp_path / ".prep_ft", workers=1
    )
    assert summary["ok"] == 1
    assert summary["n"] == 2
