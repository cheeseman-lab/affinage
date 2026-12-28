"""Offline unit tests for affinage.eval_qwen (no GPU / vLLM required)."""

from __future__ import annotations

import pytest

from affinage.eval_pairwise import TIE
from affinage.eval_qwen import (
    QwenVLLMJudge,
    length_match_pair,
    normalize_faithfulness_score,
    normalize_winner,
    parse_json_object,
    trim_to_word_budget,
)


def test_parse_json_object_handles_fences_and_think_tags():
    raw = (
        "<think>comparing mechanisms...</think>\n"
        '```json\n{"winner": "A", "rationale": "More specific."}\n```'
    )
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
        "First mechanistic sentence with twenty words "
        + " ".join(f"a{i}" for i in range(15))
        + ". Second mechanistic sentence with twenty words "
        + " ".join(f"b{i}" for i in range(15))
        + ". Third sentence that should be trimmed cleanly "
        + " ".join(f"c{i}" for i in range(40))
        + "."
    )
    a_trim, b_trim = length_match_pair(long_txt, short)
    assert b_trim == short
    assert len(a_trim.split()) < len(long_txt.split())
    assert len(a_trim.split()) <= 45
    assert trim_to_word_budget(short, 100) == short


def test_normalize_faithfulness_score_maps_ints_and_labels():
    assert normalize_faithfulness_score(5) == 5
    assert normalize_faithfulness_score("1") == 1
    assert normalize_faithfulness_score(9) == 5
    assert normalize_faithfulness_score(0) == 1
    assert normalize_faithfulness_score("contradicted") == 1
    assert normalize_faithfulness_score("unsupported") == 2
    assert normalize_faithfulness_score("supported") == 4


def test_absolute_grade_parses_json_and_disables_lora():
    judge = QwenVLLMJudge.__new__(QwenVLLMJudge)
    judge.max_chars_per_text = 10000
    judge.enable_thinking = False
    judge.lora_path = "/fake/lora"
    captured = {}

    def _fake_gen(system, users, max_tokens, use_lora=False):
        captured["use_lora"] = use_lora
        return [
            '{"score": 4, "rationale": "Abstract states the interaction."}',
            '{"score": 1, "rationale": "Abstract reports opposite direction."}',
        ]

    judge._generate = _fake_gen
    feedbacks, scores = judge.absolute_grade(
        instructions=["Verify claim 1", "Verify claim 2"],
        responses=["TP53 binds MDM2.", "TP53 activates MDM2 degradation."],
        rubric="1-5 rubric",
        reference_answers=["Abstract 1", "Abstract 2"],
    )
    assert captured["use_lora"] is False
    assert scores == [4, 1]
    assert "interaction" in feedbacks[0]
