"""Tests for scripts/backfill_parse_failures.py — the recoverable-gene selector
must target only parse-failure narratives that HAVE a timeline (>=1 discovery),
never the degenerate 0-discovery direct-variant stubs."""

from __future__ import annotations

from affinage.db import init_db, upsert_record
from affinage.schemas import Discovery, GeneRecord, Narrative, Timeline
from affinage.synthesize import PARSE_FAIL_NARRATIVE
from scripts.backfill_parse_failures import find_recoverable


def _rec(gene, disc, text):
    return GeneRecord(
        gene=gene,
        timeline=Timeline(discoveries=disc, current_model="m"),
        narrative=Narrative(mechanistic_narrative=text, teleology=[]),
        prefetch_data={},
        corpus_meta=[],
        cost={"total_usd": 0.0},
        run_date="2026-06-09",
        stage1_raw="",
        stage2_raw="",
    )


def test_find_recoverable_targets_only_parsefail_with_discoveries(tmp_path):
    db = tmp_path / "v.db"
    init_db(db)
    # recoverable: parse-fail stub WITH discoveries
    upsert_record(
        _rec(
            "ZBTB45",
            [Discovery(year=2020, finding="x", method="KO", confidence="High")],
            PARSE_FAIL_NARRATIVE,
        ),
        db,
    )
    # NOT recoverable: parse-fail stub with 0 discoveries (degenerate direct case)
    upsert_record(_rec("DIRECT0", [], PARSE_FAIL_NARRATIVE), db)
    # NOT a candidate: a real narrative
    upsert_record(
        _rec(
            "GOOD",
            [Discovery(year=2020, finding="y", method="WB", confidence="High")],
            "GOOD is a real kinase narrative.",
        ),
        db,
    )
    # NOT a candidate: an honest refusal stub (not a parse failure)
    upsert_record(
        _rec("REFUSED", [], "Insufficient on-target evidence to synthesize a narrative."), db
    )

    assert find_recoverable(db) == ["ZBTB45"]


def test_find_recoverable_empty_when_none(tmp_path):
    db = tmp_path / "clean.db"
    init_db(db)
    upsert_record(
        _rec(
            "AAA",
            [Discovery(year=2020, finding="z", method="WB", confidence="High")],
            "A real narrative here.",
        ),
        db,
    )
    assert find_recoverable(db) == []
