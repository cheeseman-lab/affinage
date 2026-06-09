"""Tests for affinage/narrative_status.py — the shared refusal/substantive detector."""

from __future__ import annotations

from affinage.narrative_status import (
    API_REFUSAL,
    PARSE_FAIL,
    REFUSAL,
    REFUSAL_NARRATIVE,
    SUBSTANTIVE,
    classify_narrative,
    is_substantive,
)

_REAL = "GENE is a kinase that phosphorylates substrate X to drive mitosis [#0]." * 3


def test_real_narrative_with_discoveries_is_substantive():
    assert classify_narrative(_REAL, 5) == SUBSTANTIVE
    assert is_substantive(_REAL, 5) is True


def test_canonical_refusal_stub_is_refusal():
    assert classify_narrative(REFUSAL_NARRATIVE, 0) == REFUSAL
    # even if (defensively) a discovery count leaks in, the exact stub is a refusal
    assert classify_narrative(REFUSAL_NARRATIVE, 3) == REFUSAL


def test_prose_refusal_on_empty_timeline_is_refusal_not_substantive():
    """The crux: a weaker Stage-2 model paraphrases the refusal into long prose on
    a 0-discovery gene. Length alone would call it substantive; the discovery gate
    correctly calls it a refusal."""
    prose = (
        "KRTAP19-1 encodes a keratin-associated protein of the high-sulfur family. "
        "No mechanistic characterization has been reported in the available literature."
    )
    assert len(prose) > 100  # would pass a naive length threshold
    assert classify_narrative(prose, 0) == REFUSAL
    assert is_substantive(prose, 0) is False


def test_api_refusal_takes_precedence():
    assert classify_narrative(_REAL, 5, stage2_stop="refusal") == API_REFUSAL
    assert classify_narrative("", 0, stage1_stop="refusal") == API_REFUSAL


def test_parse_failure_with_discoveries():
    # had discoveries but only a fail stub / sub-sentinel narrative
    assert classify_narrative("Parse failed — see logs", 3) == PARSE_FAIL
    assert classify_narrative("short", 3) == PARSE_FAIL


def test_none_and_empty_text():
    assert classify_narrative(None, 0) == REFUSAL
    assert classify_narrative("", 5) == PARSE_FAIL  # discoveries but empty text => failure
