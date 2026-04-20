import json
from pathlib import Path

import pytest

from affinage.diff import RunDecision, compute_diff, copy_forward, get_latest_result
from affinage.schemas import GeneRecord, Narrative, TeleologyStep, Timeline, Discovery


def _make_record(gene: str, pmids: list[str], tmp_path: Path) -> Path:
    """Write a minimal GeneRecord JSON to tmp_path and return its path."""
    record = GeneRecord(
        gene=gene,
        timeline=Timeline(
            discoveries=[
                Discovery(year=2020, finding="test finding", method="test method", confidence="High")
            ],
            current_model="test model",
        ),
        narrative=Narrative(open_model="test narrative", teleology=[]),
        corpus_meta=[{"pmid": p, "title": f"Paper {p}", "citation_count": 1} for p in pmids],
        cost={"total_usd": 0.10},
        run_date="2026-04-18T12:00:00",
    )
    path = tmp_path / f"{gene}_2026-04-18T120000.json"
    path.write_text(json.dumps(record.model_dump()))
    return path


def test_get_latest_result_returns_none_when_missing(tmp_path):
    assert get_latest_result("BRCA1", results_dir=tmp_path) is None


def test_get_latest_result_returns_newest(tmp_path):
    _make_record("BRCA1", ["111"], tmp_path)
    # Write a second (newer) record with different run_date in filename
    record2 = GeneRecord(
        gene="BRCA1",
        timeline=Timeline(discoveries=[], current_model="v2"),
        corpus_meta=[{"pmid": "222", "title": "newer", "citation_count": 0}],
        cost={},
        run_date="2026-04-19T12:00:00",
    )
    newer_path = tmp_path / "BRCA1_2026-04-19T120000.json"
    newer_path.write_text(json.dumps(record2.model_dump()))

    result = get_latest_result("BRCA1", results_dir=tmp_path)
    assert result is not None
    assert result.run_date == "2026-04-19T12:00:00"


def test_compute_diff_no_prior_result(tmp_path):
    papers = [{"pmid": "111"}, {"pmid": "222"}]
    diff = compute_diff("BRCA1", papers, results_dir=tmp_path)
    assert diff.decision == RunDecision.RUN
    assert diff.prior_record is None
    assert "no prior" in diff.reason


def test_compute_diff_no_new_pmids(tmp_path):
    _make_record("BRCA1", ["111", "222"], tmp_path)
    papers = [{"pmid": "111"}, {"pmid": "222"}]
    diff = compute_diff("BRCA1", papers, results_dir=tmp_path)
    assert diff.decision == RunDecision.SKIP
    assert diff.new_pmids == []


def test_compute_diff_new_pmids_triggers_run(tmp_path):
    _make_record("BRCA1", ["111", "222"], tmp_path)
    papers = [{"pmid": "111"}, {"pmid": "222"}, {"pmid": "333"}]
    diff = compute_diff("BRCA1", papers, results_dir=tmp_path)
    assert diff.decision == RunDecision.RUN
    assert "333" in diff.new_pmids


def test_compute_diff_case_insensitive(tmp_path):
    _make_record("BRCA1", ["111"], tmp_path)
    diff = compute_diff("brca1", [{"pmid": "111"}], results_dir=tmp_path)
    assert diff.decision == RunDecision.SKIP


def test_compute_diff_papers_without_pmids_ignored(tmp_path):
    _make_record("BRCA1", ["111"], tmp_path)
    papers = [{"pmid": "111"}, {"pmid": ""}, {"title": "no pmid paper"}]
    diff = compute_diff("BRCA1", papers, results_dir=tmp_path)
    assert diff.decision == RunDecision.SKIP


def test_copy_forward_updates_run_date_and_zeroes_cost(tmp_path):
    _make_record("BRCA1", ["111"], tmp_path)
    prior = get_latest_result("BRCA1", results_dir=tmp_path)
    forwarded = copy_forward(prior)
    assert forwarded.run_date != prior.run_date
    assert forwarded.cost.get("skipped") is True
    assert forwarded.cost.get("total_usd") == 0.0
    assert forwarded.timeline == prior.timeline
