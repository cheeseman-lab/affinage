"""Mocked tests for scripts/run_cohort_variants.py.

All API/network calls are patched — zero spend, zero network. Verifies:
  A. Variant matrix correctness (prep_dir, prompt assignments).
  B. Per-variant prompt routing + DB write (run_variant end-to-end with temp DB).
"""

from __future__ import annotations

import sqlite3
from unittest.mock import MagicMock, patch

import pytest

from affinage.schemas import Narrative, Timeline
from affinage.v0_prompts import STAGE1_V0, STAGE2_V0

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
# Test A — variant matrix correctness
# ---------------------------------------------------------------------------


def test_variant_matrix():
    """VARIANTS dict has correct prep_dir and prompt assignments for all three variants."""
    import scripts.run_cohort_variants as rcv

    v = rcv.VARIANTS

    assert set(v.keys()) == {"k_retrieval", "k_prompt", "v2_full"}

    # k_retrieval: v2 corpus, frozen V0 prompts
    assert v["k_retrieval"].prep_dir == rcv.PREP_V2
    assert v["k_retrieval"].s1_prompt == STAGE1_V0
    assert v["k_retrieval"].s2_prompt == STAGE2_V0

    # k_prompt: v0 corpus, current prompts
    assert v["k_prompt"].prep_dir == rcv.PREP_V0
    assert v["k_prompt"].s1_prompt is None
    assert v["k_prompt"].s2_prompt is None

    # v2_full: v2 corpus, current prompts
    assert v["v2_full"].prep_dir == rcv.PREP_V2
    assert v["v2_full"].s1_prompt is None
    assert v["v2_full"].s2_prompt is None


# ---------------------------------------------------------------------------
# Test B — prompt routing + DB write per variant
# ---------------------------------------------------------------------------


@pytest.fixture()
def patched_runner(tmp_path, monkeypatch):
    """Patch all heavy calls and redirect OUT_DIR to tmp_path."""
    import scripts.run_cohort_variants as rcv

    monkeypatch.setattr(rcv, "OUT_DIR", tmp_path)

    mine_mock = MagicMock(side_effect=_make_mine_timeline)
    synth_mock = MagicMock(side_effect=_make_synthesize_narrative)
    corpus_mock = MagicMock(return_value="abstract text for TP53")
    prefetch_mock = MagicMock(return_value={})

    patches = [
        patch.object(rcv, "mine_timeline", mine_mock),
        patch.object(rcv, "synthesize_narrative", synth_mock),
        patch.object(rcv, "load_corpus", corpus_mock),
        patch.object(rcv, "prefetch_all", prefetch_mock),
    ]
    for p in patches:
        p.start()

    yield rcv, mine_mock, synth_mock, corpus_mock, tmp_path

    for p in patches:
        p.stop()


def test_k_retrieval_routing_and_db_write(patched_runner):
    """run_variant for k_retrieval calls stage functions with V0 prompts and writes TP53 to DB."""
    rcv, mine_mock, synth_mock, corpus_mock, tmp_path = patched_runner

    result = rcv.run_variant(rcv.VARIANTS["k_retrieval"], ["TP53"], workers=1)

    # load_corpus called with correct prep_dir
    corpus_mock.assert_called_once_with("TP53", prep_dir=rcv.PREP_V2)

    # mine_timeline called with STAGE1_V0
    mine_call_kwargs = mine_mock.call_args.kwargs
    assert mine_call_kwargs.get("system_prompt") == STAGE1_V0, (
        f"Expected STAGE1_V0 but got: {mine_call_kwargs.get('system_prompt')!r}"
    )

    # synthesize_narrative called with STAGE2_V0
    synth_call_kwargs = synth_mock.call_args.kwargs
    assert synth_call_kwargs.get("system_prompt") == STAGE2_V0, (
        f"Expected STAGE2_V0 but got: {synth_call_kwargs.get('system_prompt')!r}"
    )

    # result reports success
    assert result["ok"] == 1
    assert result["n"] == 1

    # TP53 row actually landed in the DB
    db_path = tmp_path / "k_retrieval.db"
    assert db_path.exists(), "DB file was not created"
    with sqlite3.connect(db_path) as conn:
        row = conn.execute("SELECT gene FROM genes WHERE gene = 'TP53'").fetchone()
    assert row is not None, "TP53 row not found in k_retrieval.db"


def test_v2_full_routing_uses_current_prompts(patched_runner):
    """run_variant for v2_full calls stage functions with system_prompt=None (current prompts)."""
    rcv, mine_mock, synth_mock, corpus_mock, tmp_path = patched_runner

    rcv.run_variant(rcv.VARIANTS["v2_full"], ["TP53"], workers=1)

    # load_corpus called with v2 prep_dir
    corpus_mock.assert_called_once_with("TP53", prep_dir=rcv.PREP_V2)

    # system_prompt=None -> live module prompts
    mine_call_kwargs = mine_mock.call_args.kwargs
    assert mine_call_kwargs.get("system_prompt") is None, (
        f"Expected None but got: {mine_call_kwargs.get('system_prompt')!r}"
    )

    synth_call_kwargs = synth_mock.call_args.kwargs
    assert synth_call_kwargs.get("system_prompt") is None, (
        f"Expected None but got: {synth_call_kwargs.get('system_prompt')!r}"
    )


def test_k_prompt_routing_uses_v0_corpus(patched_runner):
    """run_variant for k_prompt uses PREP_V0 corpus and current (None) prompts."""
    rcv, mine_mock, synth_mock, corpus_mock, tmp_path = patched_runner

    rcv.run_variant(rcv.VARIANTS["k_prompt"], ["BRCA1"], workers=1)

    corpus_mock.assert_called_once_with("BRCA1", prep_dir=rcv.PREP_V0)

    mine_call_kwargs = mine_mock.call_args.kwargs
    assert mine_call_kwargs.get("system_prompt") is None

    synth_call_kwargs = synth_mock.call_args.kwargs
    assert synth_call_kwargs.get("system_prompt") is None


def test_empty_corpus_skips_gene(patched_runner):
    """When load_corpus returns None (no corpus), the gene is skipped without error."""
    rcv, mine_mock, synth_mock, corpus_mock, tmp_path = patched_runner
    corpus_mock.return_value = None

    result = rcv.run_variant(rcv.VARIANTS["v2_full"], ["UNKNOWN_GENE"], workers=1)

    mine_mock.assert_not_called()
    synth_mock.assert_not_called()
    assert result["ok"] == 0
    assert result["n"] == 1


def test_one_gene_failure_does_not_abort_variant(patched_runner):
    """A single gene raising in mine_timeline is counted as failed; the variant continues."""
    rcv, mine_mock, synth_mock, corpus_mock, tmp_path = patched_runner

    def _fail_first(gene, corpus, *args, **kwargs):
        if gene == "BADGENE":
            raise RuntimeError("boom")
        return _TIMELINE, _EMPTY_COST, "raw_s1"

    mine_mock.side_effect = _fail_first

    result = rcv.run_variant(rcv.VARIANTS["v2_full"], ["BADGENE", "TP53"], workers=1)

    # variant did NOT abort: one ok, one failed
    assert result["ok"] == 1
    assert result["failed"] == 1
    assert result["n"] == 2

    # only the surviving gene landed in the DB
    db_path = tmp_path / "v2_full.db"
    assert db_path.exists(), "DB file was not created"
    with sqlite3.connect(db_path) as conn:
        genes = {r[0] for r in conn.execute("SELECT gene FROM genes").fetchall()}
    assert genes == {"TP53"}, f"Expected only TP53 in DB, got: {genes}"
