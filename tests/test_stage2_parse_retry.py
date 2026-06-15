"""Stage-2 parse-failure recovery (the ZBTB45 class: model emits the record as
two top-level JSON objects → json.loads 'Extra data' → fallback stub).

Sync path (synthesize_narrative) must resample on parse failure; batch path
(collect_stage2_results) must re-synthesize the failure via the sync path. Both
recover without merging objects. No network — the anthropic client is mocked."""

from __future__ import annotations

from unittest.mock import MagicMock

import affinage.batch as batch
import affinage.synthesize as syn
from affinage.schemas import Discovery, Timeline

# The ZBTB45-style malformed output: narrative split from the structured fields.
_TWO_OBJECTS = (
    '{\n  "mechanistic_narrative": "ZBTB45 regulates glial fate [#0]."\n}\n\n'
    '{\n  "teleology": [],\n  "mechanism_profile": {"partners": ["MED31"]}\n}'
)
_VALID = (
    '{\n  "mechanistic_narrative": "ZBTB45 regulates glial fate [#0].",\n'
    '  "teleology": [],\n  "mechanism_profile": {"partners": ["MED31"]}\n}'
)
_TL = Timeline(
    discoveries=[Discovery(year=2020, finding="glial fate", method="KO", confidence="High")],
    current_model="m",
)


def _blocks(text):
    b = MagicMock()
    b.text = text
    return [b]


def _resp(text):
    r = MagicMock()
    r.content = _blocks(text)
    r.usage = MagicMock(input_tokens=10, output_tokens=20)
    r.stop_reason = "end_turn"
    return r


def _client_returning(texts):
    """anthropic.Anthropic() whose messages.create returns each text in turn."""
    client = MagicMock()
    client.messages.create.side_effect = [_resp(t) for t in texts]
    return client


def test_sync_resamples_on_parse_failure(monkeypatch):
    monkeypatch.setattr(syn.time, "sleep", lambda *_: None)
    # attempt 1 = malformed two-object output; attempt 2 = valid
    monkeypatch.setattr(
        syn.anthropic, "Anthropic", lambda *a, **k: _client_returning([_TWO_OBJECTS, _VALID])
    )
    narrative, cost, raw = syn.synthesize_narrative("ZBTB45", _TL, api_key="x")
    assert not syn._is_parse_failure(narrative)
    assert "glial fate" in narrative.mechanistic_narrative
    assert raw == _VALID  # the clean resample, not the malformed first try


def test_sync_falls_back_after_three_parse_failures(monkeypatch):
    monkeypatch.setattr(syn.time, "sleep", lambda *_: None)
    monkeypatch.setattr(
        syn.anthropic,
        "Anthropic",
        lambda *a, **k: _client_returning([_TWO_OBJECTS, _TWO_OBJECTS, _TWO_OBJECTS]),
    )
    narrative, _, _ = syn.synthesize_narrative("ZBTB45", _TL, api_key="x")
    assert syn._is_parse_failure(narrative)  # stub after exhausting retries


def test_batch_resynthesizes_parse_failure(monkeypatch):
    """collect_stage2_results re-synthesizes a batch parse-failure via the sync path."""
    # batch returns ONE succeeded item whose text is the malformed two-object output
    item = MagicMock()
    item.custom_id = "ZBTB45"
    item.result.type = "succeeded"
    item.result.message = _resp(_TWO_OBJECTS)
    client = MagicMock()
    client.messages.batches.results.return_value = [item]
    monkeypatch.setattr(batch.anthropic, "Anthropic", lambda *a, **k: client)

    # the sync re-synthesis returns a clean narrative
    from affinage.schemas import Narrative

    good = Narrative(mechanistic_narrative="ZBTB45 regulates glial fate.", teleology=[])
    called = {}

    def _resynth(gene, timeline, **kw):
        called["gene"] = gene
        return good, {"opus_input_tokens": 5, "opus_output_tokens": 6, "opus_usd": 0.01}, "rawX"

    monkeypatch.setattr(batch, "synthesize_narrative", _resynth)

    results = batch.collect_stage2_results(
        "b1", api_key="x", stage1_results={"ZBTB45": (_TL, "raw", {})}
    )
    narr, raw, usage = results["ZBTB45"]
    assert called["gene"] == "ZBTB45"
    assert not batch._is_parse_failure(narr)
    assert usage["resynth_parse_fail"] is True


def test_batch_no_resynth_when_parse_ok(monkeypatch):
    item = MagicMock()
    item.custom_id = "BRCA1"
    item.result.type = "succeeded"
    item.result.message = _resp(_VALID)
    client = MagicMock()
    client.messages.batches.results.return_value = [item]
    monkeypatch.setattr(batch.anthropic, "Anthropic", lambda *a, **k: client)
    # synthesize_narrative must NOT be called when the batch result parses fine
    monkeypatch.setattr(
        batch,
        "synthesize_narrative",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("should not resynth")),
    )
    results = batch.collect_stage2_results(
        "b1", api_key="x", stage1_results={"BRCA1": (_TL, "raw", {})}
    )
    assert not batch._is_parse_failure(results["BRCA1"][0])
