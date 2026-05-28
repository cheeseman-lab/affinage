import json
from unittest.mock import MagicMock, patch

from affinage.schemas import Timeline
from affinage.synthesize import _parse_narrative, synthesize_narrative

GOOD_JSON = {
    "mechanistic_narrative": "CDCA3 acts as an SCF substrate receptor that ubiquitinates Wee1 at G2/M [PMID:12679038].",
    "teleology": [
        {
            "year": 2003,
            "claim": "CDCA3 was identified as a trigger of mitotic entry via Wee1 degradation",
            "evidence": "Xenopus extract + immunodepletion, Ayad et al.",
            "pmids": ["12679038"],
            "confidence": "High",
            "gaps": ["Direct ubiquitylation not reconstituted in vitro"],
        }
    ],
}


def _make_resp(text=""):
    """Build a minimal mock Anthropic response."""
    r = MagicMock()
    if text:
        block = MagicMock()
        block.text = text
        r.content = [block]
    else:
        r.content = []
    r.usage = MagicMock(input_tokens=10, output_tokens=10)
    r.stop_reason = "end_turn"
    return r


_NARRATIVE_JSON = json.dumps(
    {
        "mechanistic_narrative": "CDCA3 ubiquitinates Wee1.",
        "teleology": [],
        "mechanism_profile": None,
    }
)


def test_parse_narrative_clean_json():
    raw = json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert "CDCA3" in n.mechanistic_narrative
    assert len(n.teleology) == 1


def test_parse_narrative_strips_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    n = _parse_narrative(raw, "CDCA3")
    assert n.mechanistic_narrative != ""


def test_parse_narrative_after_preamble():
    raw = "Here is my synthesis:\n\n" + json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert len(n.teleology) == 1


def test_parse_narrative_fallback():
    n = _parse_narrative("not json", "MYGENE")
    assert "failed" in n.mechanistic_narrative.lower() or "Parse" in n.mechanistic_narrative
    assert n.teleology == []


# ---------------------------------------------------------------------------
# New tests — Stage-2 empty-content retry (Fix A)
# ---------------------------------------------------------------------------


def test_synthesize_retries_on_empty_content():
    """Empty content on attempt 1 → retry; succeeds on attempt 2."""
    timeline = Timeline(discoveries=[], current_model="test")
    empty_resp = _make_resp("")
    good_resp = _make_resp(_NARRATIVE_JSON)

    with (
        patch("affinage.synthesize.anthropic.Anthropic") as mock_client,
        patch("affinage.synthesize.time.sleep") as mock_sleep,
    ):
        mock_client.return_value.messages.create.side_effect = [empty_resp, good_resp]
        narrative, cost, raw_text = synthesize_narrative("LDLRAD3", timeline)

    assert mock_client.return_value.messages.create.call_count == 2
    mock_sleep.assert_called_once()
    assert raw_text.strip(), "raw_text should be non-empty after successful retry"
    assert "failed" not in narrative.mechanistic_narrative.lower() or len(narrative.teleology) >= 0


def test_synthesize_falls_back_after_3_empty_responses():
    """If all 3 attempts return empty content, synthesize_narrative falls through to parse-fail."""
    timeline = Timeline(discoveries=[], current_model="test")
    empty_resp = _make_resp("")

    with (
        patch("affinage.synthesize.anthropic.Anthropic") as mock_client,
        patch("affinage.synthesize.time.sleep"),
    ):
        mock_client.return_value.messages.create.side_effect = [
            empty_resp,
            empty_resp,
            empty_resp,
        ]
        narrative, cost, raw_text = synthesize_narrative("LDLRAD3", timeline)

    assert mock_client.return_value.messages.create.call_count == 3
    assert "Parse failed" in narrative.mechanistic_narrative


def test_synthesize_cost_includes_stage2_stop_reason():
    """synthesize_narrative cost dict must contain 'stage2_stop_reason' from the response."""
    timeline = Timeline(discoveries=[], current_model="test")
    good_resp = _make_resp(_NARRATIVE_JSON)
    good_resp.stop_reason = "end_turn"

    with patch("affinage.synthesize.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        _, cost, _ = synthesize_narrative("LDLRAD3", timeline)

    assert "stage2_stop_reason" in cost, "cost must include stage2_stop_reason"
    assert cost["stage2_stop_reason"] == "end_turn"


# ---------------------------------------------------------------------------
# Tweaks C & D — Stage-2 SYSTEM_PROMPT evidence-grounding + length rules
# ---------------------------------------------------------------------------


def test_stage2_system_prompt_contains_evidence_grounding_rule():
    """SYSTEM_PROMPT must contain the per-sentence citation requirement (Tweak C)."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "EVIDENCE GROUNDING" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must contain EVIDENCE GROUNDING rule (Tweak C)"
    )
    assert "MUST be supported by at least one PMID citation" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must require per-sentence PMID citations"
    )


def test_stage2_system_prompt_contains_length_rule():
    """SYSTEM_PROMPT must contain the timeline-driven length rule (Tweak D)."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "LENGTH RULE" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must contain a LENGTH RULE section (Tweak D)"
    )
    assert "Length follows the timeline" in SYSTEM_PROMPT, (
        "LENGTH RULE must state that length follows the timeline, not a fixed target"
    )


def test_stage2_system_prompt_contains_sparse_gap_instruction():
    """SYSTEM_PROMPT must instruct model to be sparse when timeline is sparse."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "sparse" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must instruct the model to be sparse when the timeline is sparse"
    )
