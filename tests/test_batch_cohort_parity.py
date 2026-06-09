"""Stringent parity check: the genome BATCH path must build the exact same
Stage-1 / Stage-2 prompts as the sync (winning-cohort) path, with ambiguous
aliases filtered identically. The batch path historically drifted (raw aliases;
a weaker Stage-2 prompt) — these tests lock the equivalence.

No network: the anthropic client is mocked; we capture the submitted Request
params and compare to the shared prompt builders.
"""

from __future__ import annotations

import json
from unittest.mock import MagicMock

import affinage.batch as batch
from affinage.annotate import build_stage1_user_prompt
from affinage.schemas import Discovery, Timeline
from affinage.synthesize import build_stage2_user_prompt

# alias_owners where MCT4 is ambiguous (claimed by two genes), MCT5 unique.
_OWNERS = {"MCT4": {"SLC16A3", "SLC16A4"}, "MCT5": {"SLC16A4"}}


def _mock_anthropic(monkeypatch):
    """Patch anthropic.Anthropic so batches.create captures requests and returns
    a fake batch id. Returns the capture dict."""
    cap = {}

    def _create(requests):
        cap["requests"] = requests
        return MagicMock(id="batch_fake")

    client = MagicMock()
    client.messages.batches.create.side_effect = _create
    monkeypatch.setattr(batch.anthropic, "Anthropic", lambda *a, **k: client)
    monkeypatch.setattr(batch, "_alias_owners_cached", lambda: _OWNERS)
    return cap


def _write_prep(tmp_path, gene, corpus, aliases):
    p = tmp_path / f"{gene}.json"
    p.write_text(json.dumps({
        "corpus": corpus,
        "prefetch_data": {"hgnc": {"alias_symbol": aliases, "prev_symbol": []}},
    }))
    return p


def test_stage1_batch_prompt_equals_shared_builder_with_filtered_aliases(tmp_path, monkeypatch):
    cap = _mock_anthropic(monkeypatch)
    path = _write_prep(tmp_path, "SLC16A4", "PAPERS ABOUT SLC16A4", ["MCT4", "MCT5"])

    batch.submit_stage1_batch({"SLC16A4": path}, api_key="x")

    sent = cap["requests"][0]["params"]["messages"][0]["content"]
    # ambiguous MCT4 dropped, unique MCT5 kept — identical to run_cohort's filter
    expected = build_stage1_user_prompt("SLC16A4", "PAPERS ABOUT SLC16A4", ["MCT5"])
    assert sent == expected
    assert "MCT4" not in sent  # the contamination rope is gone
    assert "MCT5" in sent


def test_stage1_batch_uses_same_system_prompt_as_sync():
    import affinage.annotate as ann
    assert batch.STAGE1_PROMPT is ann.SYSTEM_PROMPT


def test_stage2_batch_prompt_equals_shared_builder(tmp_path, monkeypatch):
    cap = _mock_anthropic(monkeypatch)
    tl = Timeline(
        discoveries=[Discovery(year=2020, finding="does X", method="WB", confidence="High")],
        current_model="m",
    )
    batch.submit_stage2_batch(
        {"BRCA1": (tl, "raw", {})}, {"BRCA1": tmp_path / "x.json"}, api_key="x"
    )

    sent = cap["requests"][0]["params"]["messages"][0]["content"]
    assert sent == build_stage2_user_prompt("BRCA1", tl)
    # the richer instruction the batch path previously lacked
    assert "[#idx]" in sent
    assert "never write raw PMIDs"[:20] in sent.replace("\n", " ")


def test_stage2_batch_uses_same_system_prompt_as_sync():
    import affinage.synthesize as syn
    assert batch.STAGE2_PROMPT is syn.SYSTEM_PROMPT


def test_zero_discovery_retry_resamples_same_corpus(tmp_path, monkeypatch):
    """The batch retry must resample the SAME corpus (no relaxation note), like
    run_cohort's inline retry — not the old relaxed-corpus variant."""
    cap = {}

    def _fake_mine(gene, corpus, **kw):
        cap["corpus"] = corpus
        return Timeline(discoveries=[], current_model="m"), {
            "sonnet_input_tokens": 1, "sonnet_output_tokens": 1, "sonnet_usd": 0.0,
        }, "raw"

    monkeypatch.setattr(batch, "mine_timeline", _fake_mine)
    monkeypatch.setattr(batch, "_alias_owners_cached", lambda: {})
    corpus = "PAPER A about the gene\nPAPER B about the gene"
    path = tmp_path / "G.json"
    path.write_text(json.dumps({"corpus": corpus, "n_papers": 10,
                                "prefetch_data": {"hgnc": {}}}))
    stage1 = {"G": (Timeline(discoveries=[], current_model="m"), "raw",
                    {"input_tokens": 1, "output_tokens": 1, "usd": 0.0})}
    batch.retry_zero_discoveries(stage1, {"G": path})
    assert cap["corpus"] == corpus  # verbatim — no "NOTE:" relaxation appended
    assert "NOTE:" not in cap["corpus"]


def test_retry_triggers_on_nonempty_corpus_not_paper_count(tmp_path, monkeypatch):
    """Trigger parity with run_cohort: retry fires on any non-empty corpus, not a
    >5-paper threshold; an empty corpus is never retried."""
    seen = []
    monkeypatch.setattr(batch, "_alias_owners_cached", lambda: {})
    monkeypatch.setattr(
        batch, "mine_timeline",
        lambda gene, corpus, **kw: (seen.append(gene),
                                    (Timeline(discoveries=[], current_model="m"),
                                     {"sonnet_input_tokens": 0, "sonnet_output_tokens": 0,
                                      "sonnet_usd": 0.0}, "raw"))[1],
    )
    sparse = tmp_path / "SPARSE.json"   # only 2 papers, but non-empty corpus -> retried
    sparse.write_text(json.dumps({"corpus": "one paper", "n_papers": 2,
                                  "prefetch_data": {"hgnc": {}}}))
    empty = tmp_path / "EMPTY.json"     # blank corpus -> never retried
    empty.write_text(json.dumps({"corpus": "   ", "n_papers": 0,
                                 "prefetch_data": {"hgnc": {}}}))
    z = (Timeline(discoveries=[], current_model="m"), "raw",
         {"input_tokens": 0, "output_tokens": 0, "usd": 0.0})
    batch.retry_zero_discoveries({"SPARSE": z, "EMPTY": z},
                                 {"SPARSE": sparse, "EMPTY": empty})
    assert "SPARSE" in seen and "EMPTY" not in seen


def test_prompt_aliases_matches_unambiguous_aliases(monkeypatch):
    monkeypatch.setattr(batch, "_alias_owners_cached", lambda: _OWNERS)
    from affinage.alias_filter import unambiguous_aliases
    hgnc = {"alias_symbol": ["MCT4", "MCT5"], "prev_symbol": []}
    got = batch._prompt_aliases("SLC16A4", hgnc)
    assert got == unambiguous_aliases("SLC16A4", ["MCT4", "MCT5"], _OWNERS)
    assert got == ["MCT5"]
