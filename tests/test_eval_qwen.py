"""Offline unit tests for affinage.eval_qwen (no GPU / vLLM required)."""

from __future__ import annotations

import pytest

from affinage.eval_pairwise import TIE
from affinage.eval_qwen import (
    length_match_pair,
    normalize_winner,
    parse_json_object,
    trim_to_word_budget,
)


def test_parse_json_object_handles_fences_and_think_tags():
    raw = '<think>comparing mechanisms...</think>\n```json\n{"winner": "A", "rationale": "More specific."}\n```'
    obj = parse_json_object(raw)
    assert obj["winner"] == "A"
    assert obj["rationale"] == "More specific."

    with pytest.raises(ValueError):
        parse_json_object("no json here")


def test_normalize_winner_maps_variants():
    assert normalize_winner("A") == "A"
    assert normalize_winner("Response B") == "B"
    assert normalize_winner("tie") == TIE
    assert normalize_winner("neither") == TIE
    assert normalize_winner(None) == TIE


def test_length_match_pair_trims_longer_at_sentence_boundaries():
    short = " ".join(f"word{i}" for i in range(30)) + "."
    long_txt = (
        "First mechanistic sentence with twenty words " + " ".join(f"a{i}" for i in range(15)) + ". "
        "Second mechanistic sentence with twenty words " + " ".join(f"b{i}" for i in range(15)) + ". "
        "Third sentence that should be trimmed cleanly " + " ".join(f"c{i}" for i in range(40)) + "."
    )
    a_trim, b_trim = length_match_pair(long_txt, short)
    assert b_trim == short
    assert len(a_trim.split()) < len(long_txt.split())
    assert len(a_trim.split()) <= 45
    assert trim_to_word_budget(short, 100) == short
