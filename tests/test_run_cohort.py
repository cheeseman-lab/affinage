"""Mocked tests for scripts/run_cohort.py.

All API/network calls are patched — zero spend, zero network. Verifies:
  A. Single-pipeline corpus fetch (default prep_dir, no dual-fetch).
  B. Per-gene prompt routing + DB write (run_pipeline end-to-end with temp DB).
  C. Empty-corpus skip.
  D. Per-gene failure isolation (ok/failed counting).
"""

from __future__ import annotations

import sqlite3
from unittest.mock import MagicMock, patch

import pytest

from affinage.schemas import Narrative, Timeline

# ---------------------------------------------------------------------------
# Helpers — minimal valid Pydantic objects returned by mocked LLM calls
# ---------------------------------------------------------------------------

_TIMELINE = Timeline(discoveries=[], current_model="test model")
_NARRATIVE = Narrative(mechanistic_narrative="test narrative", teleology=[])
_EMPTY_COST: dict = {}


def _make_mine_timeline(*args, **kwargs):
    return _TIMELINE, _EMPTY_COST, "raw_s1"


def _make_synthesize_narrative(*args, **kwargs):
    return _NARRATIVE, _EMPTY_COST, "raw_s2"


# ---------------------------------------------------------------------------
# Test A — single-pipeline corpus fetch
# ---------------------------------------------------------------------------


def test_no_variant_constants():
    """run_cohort has no VARIANTS dict and no multi-variant constants."""
    import scripts.run_cohort as rc

    assert not hasattr(rc, "VARIANTS"), "VARIANTS should not exist in run_cohort"
    assert not hasattr(rc, "Variant"), "Variant dataclass should not exist in run_cohort"
    assert not hasattr(rc, "PREP_V0"), "PREP_V0 should not exist in run_cohort"
    assert not hasattr(rc, "PREP_V2"), "PREP_V2 should not exist in run_cohort"


# ---------------------------------------------------------------------------
# Fixture — patched runner
# ---------------------------------------------------------------------------


@pytest.fixture()
def patched_runner(tmp_path, monkeypatch):
    """Patch all heavy calls and redirect OUT_DIR to tmp_path."""
    import scripts.run_cohort as rc

    monkeypatch.setattr(rc, "OUT_DIR", tmp_path)

    mine_mock = MagicMock(side_effect=_make_mine_timeline)
    synth_mock = MagicMock(side_effect=_make_synthesize_narrative)
    corpus_mock = MagicMock(return_value="abstract text for TP53")
    prefetch_mock = MagicMock(return_value={})

    patches = [
        patch.object(rc, "mine_timeline", mine_mock),
        patch.object(rc, "synthesize_narrative", synth_mock),
        patch.object(rc, "load_corpus", corpus_mock),
        patch.object(rc, "prefetch_all", prefetch_mock),
    ]
    for p in patches:
        p.start()

    yield rc, mine_mock, synth_mock, corpus_mock, tmp_path

    for p in patches:
        p.stop()


# ---------------------------------------------------------------------------
# Test B — prompt routing + DB write (single pipeline)
# ---------------------------------------------------------------------------


def test_run_pipeline_uses_default_prompts_and_writes_db(patched_runner, tmp_path):
    """run_pipeline calls mine_timeline/synthesize_narrative with system_prompt=None
    (defaults) and writes TP53 to the target DB."""
    rc, mine_mock, synth_mock, corpus_mock, _ = patched_runner
    db_path = tmp_path / "100_gene.db"

    result = rc.run_pipeline(["TP53"], db=db_path, workers=1)

    # load_corpus called with default prep_dir
    corpus_mock.assert_called_once_with("TP53", prep_dir=rc.PREP_DIR)

    # mine_timeline called without a system_prompt override (None or absent)
    mine_call_kwargs = mine_mock.call_args.kwargs
    assert mine_call_kwargs.get("system_prompt") is None, (
        f"Expected system_prompt=None but got: {mine_call_kwargs.get('system_prompt')!r}"
    )

    # synthesize_narrative called without a system_prompt override
    synth_call_kwargs = synth_mock.call_args.kwargs
    assert synth_call_kwargs.get("system_prompt") is None, (
        f"Expected system_prompt=None but got: {synth_call_kwargs.get('system_prompt')!r}"
    )

    # result reports success
    assert result["ok"] == 1
    assert result["n"] == 1

    # TP53 row actually landed in the DB
    assert db_path.exists(), "DB file was not created"
    with sqlite3.connect(db_path) as conn:
        row = conn.execute("SELECT gene FROM genes WHERE gene = 'TP53'").fetchone()
    assert row is not None, "TP53 row not found in DB"


# ---------------------------------------------------------------------------
# Test C — empty corpus skip
# ---------------------------------------------------------------------------


def test_empty_corpus_skips_gene(patched_runner, tmp_path):
    """When load_corpus returns None (no corpus), the gene is skipped without error."""
    rc, mine_mock, synth_mock, corpus_mock, _ = patched_runner
    corpus_mock.return_value = None
    db_path = tmp_path / "test.db"

    result = rc.run_pipeline(["UNKNOWN_GENE"], db=db_path, workers=1)

    mine_mock.assert_not_called()
    synth_mock.assert_not_called()
    assert result["ok"] == 0
    assert result["n"] == 1


# ---------------------------------------------------------------------------
# Test D — per-gene failure isolation
# ---------------------------------------------------------------------------


def test_one_gene_failure_does_not_abort_pipeline(patched_runner, tmp_path):
    """A single gene raising in mine_timeline is counted as failed; the pipeline continues."""
    rc, mine_mock, synth_mock, corpus_mock, _ = patched_runner
    db_path = tmp_path / "test.db"

    def _fail_first(gene, corpus, *args, **kwargs):
        if gene == "BADGENE":
            raise RuntimeError("boom")
        return _TIMELINE, _EMPTY_COST, "raw_s1"

    mine_mock.side_effect = _fail_first

    result = rc.run_pipeline(["BADGENE", "TP53"], db=db_path, workers=1)

    # pipeline did NOT abort: one ok, one failed
    assert result["ok"] == 1
    assert result["failed"] == 1
    assert result["n"] == 2

    # only the surviving gene landed in the DB
    assert db_path.exists(), "DB file was not created"
    with sqlite3.connect(db_path) as conn:
        genes = {r[0] for r in conn.execute("SELECT gene FROM genes").fetchall()}
    assert genes == {"TP53"}, f"Expected only TP53 in DB, got: {genes}"
