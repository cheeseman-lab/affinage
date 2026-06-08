from pathlib import Path

import pytest

from affinage.db import init_db, upsert_record
from affinage.diff import RunDecision, compute_diff, copy_forward, get_latest_result
from affinage.schemas import Discovery, GeneRecord, Narrative, Timeline


def _make_record(gene: str, pmids: list[str], db_path: Path) -> GeneRecord:
    """Insert a minimal GeneRecord into db_path and return it."""
    record = GeneRecord(
        gene=gene,
        timeline=Timeline(
            discoveries=[
                Discovery(
                    year=2020, finding="test finding", method="test method", confidence="High"
                )
            ],
            current_model="test model",
        ),
        narrative=Narrative(mechanistic_narrative="test narrative", teleology=[]),
        corpus_meta=[{"pmid": p, "title": f"Paper {p}", "citation_count": 1} for p in pmids],
        cost={"total_usd": 0.10},
        run_date="2026-04-18T12:00:00",
    )
    upsert_record(record, db_path)
    return record


@pytest.fixture
def db_path(tmp_path):
    path = tmp_path / "test.db"
    init_db(path)
    return path


def test_get_latest_result_returns_none_when_missing(db_path):
    assert get_latest_result("BRCA1", db_path=db_path) is None


def test_get_latest_result_returns_record(db_path):
    _make_record("BRCA1", ["111", "222"], db_path)
    result = get_latest_result("BRCA1", db_path=db_path)
    assert result is not None
    assert result.gene == "BRCA1"
    assert result.run_date == "2026-04-18T12:00:00"


def test_compute_diff_no_prior_result(db_path):
    papers = [{"pmid": "111"}, {"pmid": "222"}]
    diff = compute_diff("BRCA1", papers, db_path=db_path)
    assert diff.decision == RunDecision.RUN
    assert diff.prior_record is None
    assert "no prior" in diff.reason


def test_compute_diff_no_new_pmids(db_path):
    _make_record("BRCA1", ["111", "222"], db_path)
    papers = [{"pmid": "111"}, {"pmid": "222"}]
    diff = compute_diff("BRCA1", papers, db_path=db_path)
    assert diff.decision == RunDecision.SKIP
    assert diff.new_pmids == []


def test_compute_diff_new_pmids_triggers_run(db_path):
    _make_record("BRCA1", ["111", "222"], db_path)
    papers = [{"pmid": "111"}, {"pmid": "222"}, {"pmid": "333"}]
    diff = compute_diff("BRCA1", papers, db_path=db_path)
    assert diff.decision == RunDecision.RUN
    assert "333" in diff.new_pmids


def test_compute_diff_case_insensitive(db_path):
    _make_record("BRCA1", ["111"], db_path)
    diff = compute_diff("brca1", [{"pmid": "111"}], db_path=db_path)
    assert diff.decision == RunDecision.SKIP


def test_compute_diff_papers_without_pmids_ignored(db_path):
    _make_record("BRCA1", ["111"], db_path)
    papers = [{"pmid": "111"}, {"pmid": ""}, {"title": "no pmid paper"}]
    diff = compute_diff("BRCA1", papers, db_path=db_path)
    assert diff.decision == RunDecision.SKIP


def test_copy_forward_updates_run_date_and_zeroes_cost(db_path):
    prior = _make_record("BRCA1", ["111"], db_path)
    forwarded = copy_forward(prior)
    assert forwarded.run_date != prior.run_date
    assert forwarded.cost.get("skipped") is True
    assert forwarded.cost.get("total_usd") == 0.0
    assert forwarded.timeline == prior.timeline
