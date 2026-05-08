from pathlib import Path

import pytest

from affinage.db import get_all_records, get_record, init_db, upsert_record
from affinage.schemas import GeneRecord, Narrative, Timeline, Discovery


@pytest.fixture
def db_path(tmp_path):
    path = tmp_path / "test.db"
    init_db(path)
    return path


def _record(gene: str, n_disc: int = 1) -> GeneRecord:
    return GeneRecord(
        gene=gene,
        timeline=Timeline(
            discoveries=[
                Discovery(year=2020, finding=f"finding {i}", method="WB", confidence="High")
                for i in range(n_disc)
            ],
            current_model="test model",
        ),
        narrative=Narrative(mechanistic_narrative="open model text", teleology=[]),
        corpus_meta=[{"pmid": "12345", "title": "A paper", "citation_count": 10}],
        cost={"total_usd": 0.25},
        run_date="2026-04-20T10:00:00",
        stage1_raw='{"discoveries": []}',
        stage2_raw='{"mechanistic_narrative": ""}',
    )


def test_round_trip(db_path):
    rec = _record("BRCA1")
    upsert_record(rec, db_path)
    result = get_record("BRCA1", db_path)
    assert result is not None
    assert result.gene == "BRCA1"
    assert result.run_date == rec.run_date
    assert len(result.timeline.discoveries) == 1
    assert result.narrative.mechanistic_narrative == "open model text"
    assert result.corpus_meta[0]["pmid"] == "12345"


def test_get_record_missing(db_path):
    assert get_record("NOTEXIST", db_path) is None


def test_get_all_records_empty(db_path):
    assert get_all_records(db_path) == []


def test_get_all_records_ordered(db_path):
    for gene in ["RHOA", "AKT1", "CDC20"]:
        upsert_record(_record(gene), db_path)
    records = get_all_records(db_path)
    assert [r.gene for r in records] == ["AKT1", "CDC20", "RHOA"]


def test_upsert_is_idempotent(db_path):
    upsert_record(_record("BRCA1"), db_path)
    upsert_record(_record("BRCA1"), db_path)
    assert len(get_all_records(db_path)) == 1


def test_upsert_replaces_existing(db_path):
    upsert_record(_record("BRCA1", n_disc=1), db_path)
    updated = _record("BRCA1", n_disc=5)
    updated.run_date = "2026-04-21T00:00:00"
    upsert_record(updated, db_path)
    result = get_record("BRCA1", db_path)
    assert len(result.timeline.discoveries) == 5
    assert result.run_date == "2026-04-21T00:00:00"


def test_nullable_narrative(db_path):
    rec = _record("UNKNOWN")
    rec.narrative = None
    upsert_record(rec, db_path)
    result = get_record("UNKNOWN", db_path)
    assert result.narrative is None
