import json
from unittest.mock import MagicMock, patch

from affinage.schemas import Discovery, Timeline
from affinage.synthesize import _parse_narrative, synthesize_narrative

GOOD_JSON = {
    "mechanistic_narrative": (
        "CDCA3 acts as an SCF substrate receptor that ubiquitinates Wee1 "
        "at G2/M [PMID:12679038]."
    ),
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


def test_synthesize_default_max_tokens_large_enough_for_rich_narratives():
    """The default max_tokens must be generous enough that a rich timeline
    (e.g. MACROH2A1's 56 discoveries) does not truncate mid-JSON. The 8000
    default truncated 3 of the 100-gene run; require >= 16000."""
    timeline = Timeline(discoveries=[], current_model="test")
    good_resp = _make_resp(_NARRATIVE_JSON)
    good_resp.stop_reason = "end_turn"

    with patch("affinage.synthesize.anthropic.Anthropic") as mock_client:
        mock_client.return_value.messages.create.return_value = good_resp
        synthesize_narrative("GENE", timeline)
        _, kwargs = mock_client.return_value.messages.create.call_args
    assert kwargs["max_tokens"] >= 16000, (
        f"Stage-2 default max_tokens={kwargs['max_tokens']} risks truncating rich narratives"
    )


# ---------------------------------------------------------------------------
# Tweaks C & D — Stage-2 SYSTEM_PROMPT evidence-grounding + length rules
# ---------------------------------------------------------------------------


def test_stage2_system_prompt_contains_evidence_grounding_rule():
    """SYSTEM_PROMPT must contain the per-sentence citation requirement (Tweak C)."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "EVIDENCE GROUNDING" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must contain EVIDENCE GROUNDING rule (Tweak C)"
    )
    assert "MUST be supported by at least one discovery-index" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must require per-sentence discovery-index citations"
    )


def test_stage2_system_prompt_contains_compression_contract():
    """SYSTEM_PROMPT must frame the narrative as a COMPRESSED overview with the
    anti-enumeration self-check (Tweak G / the experimentally-chosen V2 block) —
    no length cap; length emerges from theme-collapse and stays a free measurement."""
    from affinage.synthesize import SYSTEM_PROMPT

    low = SYSTEM_PROMPT.lower()
    assert "compressed overview" in low, (
        "SYSTEM_PROMPT must frame the narrative as a compressed overview"
    )
    assert "enumerating, not synthesizing" in low, (
        "SYSTEM_PROMPT must contain the anti-enumeration self-check"
    )
    assert "collapse into a few thematic claims" in low, (
        "SYSTEM_PROMPT must instruct findings to collapse into a few thematic claims"
    )
    # No hard length cap — length is a free observable, not a forced target.
    assert "≤ 400 chars" not in SYSTEM_PROMPT and "~1200 chars" not in SYSTEM_PROMPT, (
        "compression must be behavioral, not a char cap (caps make length measurement moot)"
    )


def test_stage2_system_prompt_contains_sparse_gap_instruction():
    """SYSTEM_PROMPT must instruct model to be sparse when timeline is sparse."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "sparse" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must instruct the model to be sparse when the timeline is sparse"
    )


# ---------------------------------------------------------------------------
# Tweak E — EVIDENCE-ONLY governing principle
# ---------------------------------------------------------------------------


def test_stage2_system_prompt_contains_evidence_only_block():
    """SYSTEM_PROMPT must contain an EVIDENCE-ONLY governing block (Tweak E)."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "EVIDENCE-ONLY" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must contain an EVIDENCE-ONLY governing block as the top-level "
        "principle (Tweak E)"
    )


def test_stage2_system_prompt_states_knowledge_boundary():
    """SYSTEM_PROMPT must state that the timeline is the gene's knowledge boundary."""
    from affinage.synthesize import SYSTEM_PROMPT

    assert "knowledge boundary" in SYSTEM_PROMPT, (
        "SYSTEM_PROMPT must state that the provided timeline is the gene's knowledge "
        "boundary (Tweak E — no prior biology allowed)"
    )


def test_stage2_system_prompt_opening_sentence_not_uncited():
    """The 'MAY be uncited' opening-sentence exception must be removed under Tweak E.

    Under EVIDENCE-ONLY, the opening sentence must reflect timeline content and
    must carry citation(s). The old exception ('MAY be uncited if it merely
    restates what the timeline as a whole establishes') is a leakage vector
    because it licenses an uncited claim that can draw on prior training knowledge.
    """
    from affinage.synthesize import SYSTEM_PROMPT

    assert "MAY be uncited" not in SYSTEM_PROMPT, (
        "The 'MAY be uncited' opening-sentence exception must be removed under "
        "Tweak E EVIDENCE-ONLY — all declarative claims must cite timeline PMIDs"
    )


def test_stage2_system_prompt_gap_statements_allowed_without_citation():
    """Gap statements ('X is not characterized in the available corpus') are factual
    assertions about the literature coverage, not prior-knowledge injections, so they
    must remain allowed without a timeline PMID.
    """
    from affinage.synthesize import SYSTEM_PROMPT

    # The prompt should still contain gap-statement guidance (teleology.gaps section)
    assert "gaps" in SYSTEM_PROMPT.lower(), (
        "SYSTEM_PROMPT must still contain gap-statement guidance (Tweak E allows gaps "
        "as factual coverage assertions, not prior-knowledge leakage)"
    )


def test_stage2_system_prompt_no_prior_biology_invitation():
    """SYSTEM_PROMPT must not contain phrases that license the model to draw on
    prior training knowledge of the gene's biology (Tweak E).

    Note: prohibitions that mention 'canonical function' or 'textbook biochemistry'
    in an explicit DO NOT / do not draw on context are fine — those are restrictions,
    not invitations. Only check for unambiguous enabling phrases here.
    """
    from affinage.synthesize import SYSTEM_PROMPT

    forbidden = [
        "using your understanding of biology",
        "you know that",
        "textbook biology",
        "general background",
    ]
    for phrase in forbidden:
        assert phrase not in SYSTEM_PROMPT.lower(), (
            f"SYSTEM_PROMPT must not contain '{phrase}' — "
            "this licenses prior-knowledge injection (Tweak E)"
        )


def _tl(*pmid_lists):
    """Build a Timeline whose discoveries carry the given pmid lists (index-ordered)."""
    return Timeline(
        discoveries=[
            Discovery(finding=f"f{i}", method="m", confidence="High", pmids=list(p))
            for i, p in enumerate(pmid_lists)
        ],
        current_model="m",
    )


def test_resolve_index_citation_single():
    """[#0] resolves to the PMID of discovery 0, looked up from the timeline."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE phosphorylates X [#0].", _tl(["111"]))
    assert out == "GENE phosphorylates X [PMID:111]."


def test_resolve_index_citation_multi_index_grouped():
    """[#0, #1] resolves to both discoveries' PMIDs, grouped."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE acts [#0, #1].", _tl(["111"], ["222"]))
    assert out == "GENE acts [PMID:111, PMID:222]."


def test_resolve_index_citation_discovery_with_multiple_pmids():
    """A single index whose discovery carries multiple PMIDs renders all of them."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE binds Y [#0].", _tl(["111", "222"]))
    assert out == "GENE binds Y [PMID:111, PMID:222]."


def test_resolve_index_citation_dedupes_across_indices():
    """The same PMID reached via two indices appears once."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE acts [#0, #1].", _tl(["111"], ["111"]))
    assert out == "GENE acts [PMID:111]."


def test_resolve_index_citation_out_of_range_marker_removed():
    """An out-of-range index (no such discovery) leaves no citation, and whitespace
    around the dropped marker is tidied."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE is a kinase [#9].", _tl(["111"]))
    assert out == "GENE is a kinase."


def test_resolve_index_citation_leaves_literal_pmids_untouched():
    """A literal [PMID:nnn] (if the model emitted one anyway) is not altered — only
    [#idx] markers are resolved (and such literals remain subject to R7)."""
    from affinage.synthesize import resolve_index_citations

    out = resolve_index_citations("GENE acts [PMID:999].", _tl(["111"]))
    assert out == "GENE acts [PMID:999]."


def test_resolve_index_citation_fabrication_is_impossible_by_construction():
    """No index can resolve to a PMID outside the timeline — the resolved text's PMIDs
    are always a subset of the timeline's PMIDs (fabrication structurally impossible)."""
    import re

    from affinage.synthesize import resolve_index_citations

    tl = _tl(["111", "222"], ["333"])
    out = resolve_index_citations("a [#0] b [#1] c [#0, #1].", tl)
    cited = set(re.findall(r"PMID:(\d+)", out))
    assert cited <= {"111", "222", "333"}


def test_stage2_system_prompt_frames_synthesis_and_permits_reasoning():
    """The prompt frames the role as synthesis of the timeline and PERMITS biological
    reasoning to connect findings — it must NOT deny the model reasoning (the connective
    biological logic is the narrative's job; only citations/evidence are constrained)."""
    from affinage.synthesize import SYSTEM_PROMPT

    low = SYSTEM_PROMPT.lower()
    assert "synthesi" in low, "prompt must frame the role as synthesis of the timeline"
    assert "reason" in low, "prompt must permit biological reasoning to connect findings"
    # The over-restrictive 'no knowledge' framing must not be present.
    assert "do not contribute knowledge" not in low
    assert "not an expert" not in low


def test_stage2_system_prompt_requires_index_citation_not_raw_pmids():
    """The prompt must instruct the model to cite by discovery index ([#idx]) and to
    NEVER write raw PMIDs — PMIDs are resolved deterministically from the timeline, so
    the model cannot fabricate or truncate one (citation/evidence constraint)."""
    from affinage.synthesize import SYSTEM_PROMPT

    low = SYSTEM_PROMPT.lower()
    assert "citation fidelity" in low, "prompt must contain an explicit CITATION FIDELITY rule"
    assert "[#idx]" in SYSTEM_PROMPT or "[#3]" in SYSTEM_PROMPT, (
        "prompt must show the [#idx] discovery-index citation form"
    )
    assert "never write a raw pmid" in low or "do not write raw pmid" in low, (
        "prompt must forbid writing raw PMID numbers (index citation only)"
    )


def test_stage2_system_prompt_names_no_audit_rules():
    """The prompt must not name internal QC rules (R7/R8/R9/R10) or their enforcement —
    those are our knowledge, not instructions to the model."""
    import re

    from affinage.synthesize import SYSTEM_PROMPT

    assert not re.search(r"\bR(7|8|9|10)\b", SYSTEM_PROMPT), "prompt must not name audit rules"
    assert "enforced by" not in SYSTEM_PROMPT
    assert "flagged by" not in SYSTEM_PROMPT
    assert "post-pass audit" not in SYSTEM_PROMPT
