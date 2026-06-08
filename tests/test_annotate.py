import json
from unittest.mock import MagicMock, patch

from affinage.annotate import _parse_timeline, mine_timeline

GOOD_JSON = {
    "discoveries": [
        {
            "year": 2003,
            "finding": "Identified as trigger of mitotic entry via Wee1 ubiquitination",
            "method": "Xenopus egg extract assay + immunodepletion",
            "confidence": "High",
            "pmids": ["12679038"],
        }
    ],
    "current_model": "SCF E3 ligase component that ubiquitinates Wee1 to trigger mitotic entry",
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


_TIMELINE_JSON = json.dumps(
    {
        "discoveries": [
            {
                "year": 2003,
                "finding": "Wee1 ubiquitination",
                "method": "extract assay",
                "confidence": "High",
                "pmids": ["12679038"],
            }
        ],
        "current_model": "SCF E3 ligase",
    }
)


def test_parse_timeline_from_clean_json():
    raw = json.dumps(GOOD_JSON)
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1
    assert timeline.discoveries[0].confidence == "High"


def test_parse_timeline_strips_code_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1


def test_parse_timeline_finds_json_after_preamble():
    raw = "Here are the results:\n\n" + json.dumps(GOOD_JSON)
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1


def test_parse_timeline_fallback_on_bad_json():
    timeline = _parse_timeline("not json at all", "MYGENE")
    assert timeline.discoveries == []


# ---------------------------------------------------------------------------
# New test — Stage-1 empty-text retry (mirror of Fix A applied to mine_timeline)
# ---------------------------------------------------------------------------


def test_mine_timeline_retries_on_empty_content():
    """If attempt 1 returns empty content, mine_timeline retries and succeeds on attempt 2."""
    empty_resp = _make_resp("")
    good_resp = _make_resp(_TIMELINE_JSON)

    with (
        patch("affinage.annotate.anthropic.Anthropic") as mock_client,
        patch("affinage.annotate.time.sleep") as mock_sleep,
    ):
        mock_client.return_value.messages.create.side_effect = [empty_resp, good_resp]
        timeline, cost, raw_text = mine_timeline("CDCA3", "corpus text here")

    assert mock_client.return_value.messages.create.call_count == 2
    mock_sleep.assert_called_once()
    assert raw_text.strip(), "raw_text should be non-empty after successful retry"
    assert len(timeline.discoveries) == 1


def test_mine_timeline_cost_includes_stage1_stop_reason():
    """mine_timeline cost dict must contain 'stage1_stop_reason' from the response."""
    good_resp = _make_resp(_TIMELINE_JSON)
    good_resp.stop_reason = "end_turn"

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        _, cost, _ = mine_timeline("CDCA3", "corpus text here")

    assert "stage1_stop_reason" in cost, "cost must include stage1_stop_reason"
    assert cost["stage1_stop_reason"] == "end_turn"


# ---------------------------------------------------------------------------
# Tweak A — Stage-1 alias injection
# ---------------------------------------------------------------------------


def test_mine_timeline_alias_injection_appears_in_user_prompt():
    """When aliases are passed, the user prompt sent to Anthropic contains them."""
    good_resp = _make_resp(_TIMELINE_JSON)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        mine_timeline("PC", "corpus text here", aliases=["pyruvate carboxylase", "PCB"])
        call_kwargs = mock_client.return_value.messages.create.call_args.kwargs
        user_content = call_kwargs["messages"][0]["content"]

    assert "pyruvate carboxylase" in user_content, (
        "alias 'pyruvate carboxylase' must appear in the user prompt when passed via aliases="
    )
    assert "PCB" in user_content


def test_mine_timeline_no_aliases_prompt_unchanged():
    """When aliases is None (default), the user prompt does NOT contain an alias block."""
    good_resp = _make_resp(_TIMELINE_JSON)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        mine_timeline("PC", "corpus text here")
        call_kwargs = mock_client.return_value.messages.create.call_args.kwargs
        user_content = call_kwargs["messages"][0]["content"]

    assert "HGNC aliases" not in user_content, (
        "alias block must not appear in user prompt when aliases=None"
    )


def test_mine_timeline_empty_aliases_list_prompt_unchanged():
    """When aliases=[] (empty list), the user prompt does NOT contain an alias block."""
    good_resp = _make_resp(_TIMELINE_JSON)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        mine_timeline("PC", "corpus text here", aliases=[])
        call_kwargs = mock_client.return_value.messages.create.call_args.kwargs
        user_content = call_kwargs["messages"][0]["content"]

    assert "HGNC aliases" not in user_content, (
        "alias block must not appear when aliases is an empty list"
    )


# ---------------------------------------------------------------------------
# Tweak E — Stage-1 alias acknowledgment at system-prompt level
# ---------------------------------------------------------------------------


def test_stage1_system_prompt_acknowledges_aliases_as_canonical():
    """SYSTEM_PROMPT must acknowledge that HGNC aliases/previous symbols refer to the
    SAME gene and are canonical for on-target judgments (system-prompt-level
    reinforcement of Tweak A, which injects aliases into the user prompt).
    """
    from affinage.annotate import SYSTEM_PROMPT

    # Must explicitly tie aliases to same-gene identity (not just mention alias collision)
    assert "same gene" in SYSTEM_PROMPT.lower(), (
        "SYSTEM_PROMPT must state that aliases refer to the SAME gene so the model "
        "treats them as canonical for on-target judgments (Tweak E alias acknowledgment)"
    )


# ---------------------------------------------------------------------------
# 1M-context beta — betas= forwarding and tiered cost accounting
# ---------------------------------------------------------------------------


def test_mine_timeline_forwards_beta_header():
    """When betas is set, mine_timeline passes the beta header via extra_headers."""
    good_resp = _make_resp(_TIMELINE_JSON)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        mine_timeline(
            "ATR",
            "corpus text",
            betas=["context-1m-2025-08-07"],
        )
        call_kwargs = mock_client.return_value.messages.create.call_args.kwargs

    assert "extra_headers" in call_kwargs, "extra_headers must be passed when betas is set"
    assert call_kwargs["extra_headers"]["anthropic-beta"] == "context-1m-2025-08-07"


def test_mine_timeline_no_betas_no_extra_headers():
    """When betas is None (default), extra_headers must not be passed."""
    good_resp = _make_resp(_TIMELINE_JSON)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        mine_timeline("ATR", "corpus text")
        call_kwargs = mock_client.return_value.messages.create.call_args.kwargs

    assert "extra_headers" not in call_kwargs, "extra_headers must not be present when betas=None"


def test_mine_timeline_1m_tier_pricing_applied_above_threshold():
    """Cost uses 1M-tier rates when beta flag present and input_tokens > 200K."""
    from affinage.annotate import _1M_INPUT_THRESHOLD

    big_resp = _make_resp(_TIMELINE_JSON)
    big_resp.usage = MagicMock(input_tokens=_1M_INPUT_THRESHOLD + 1, output_tokens=1000)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = big_resp
        _, cost, _ = mine_timeline(
            "ATR",
            "corpus text",
            model="claude-sonnet-4-6",
            betas=["context-1m-2025-08-07"],
        )

    # At 1M-tier: input=$6/Mtok, output=$22.5/Mtok
    expected_input_cost = ((_1M_INPUT_THRESHOLD + 1) * 6.0) / 1_000_000
    expected_output_cost = (1000 * 22.5) / 1_000_000
    expected_total = round(expected_input_cost + expected_output_cost, 4)
    assert cost["sonnet_usd"] == expected_total, (
        f"Expected 1M-tier cost {expected_total}, got {cost['sonnet_usd']}"
    )


def test_mine_timeline_standard_pricing_below_threshold():
    """Cost uses standard rates when betas set but input_tokens <= 200K."""
    from affinage.annotate import _1M_INPUT_THRESHOLD

    small_resp = _make_resp(_TIMELINE_JSON)
    small_resp.usage = MagicMock(input_tokens=_1M_INPUT_THRESHOLD, output_tokens=1000)

    with patch("affinage.annotate.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = small_resp
        _, cost, _ = mine_timeline(
            "ATR",
            "corpus text",
            model="claude-sonnet-4-6",
            betas=["context-1m-2025-08-07"],
        )

    # At standard Sonnet 4.6 rates: input=$3/Mtok, output=$15/Mtok
    expected_input_cost = (_1M_INPUT_THRESHOLD * 3.0) / 1_000_000
    expected_output_cost = (1000 * 15.0) / 1_000_000
    expected_total = round(expected_input_cost + expected_output_cost, 4)
    assert cost["sonnet_usd"] == expected_total, (
        f"Expected standard cost {expected_total}, got {cost['sonnet_usd']}"
    )
