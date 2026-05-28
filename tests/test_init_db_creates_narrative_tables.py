"""TDD tests for init_db creating all 10 denormalized narrative tables.

Bug: init_db only created genes/gene_retry/gene_round2/gene_audit_flag.
The 10 denormalized tables were missing on fresh DBs, causing
_reindex_gene_narrative_tables to silently swallow OperationalError and
leave narrative data only in genes.narrative_json. This test suite
verifies the fix: init_db creates all 10 tables so upsert_record fully
populates them on any fresh DB (including variant DBs at results/cohort/).
"""

from pathlib import Path

from affinage.db import init_db, upsert_record
from affinage.schemas import (
    Discovery,
    GeneRecord,
    Narrative,
    TeleologyStep,
    Timeline,
)

DENORMALIZED_TABLES = [
    "gene_mechanistic_narrative",
    "gene_discovery",
    "discovery_pmid",
    "gene_teleology",
    "teleology_pmid",
    "teleology_gap",
    "gene_term",
    "gene_partner",
    "gene_complex",
    "gene_corpus_paper",
]


def _tables_in_db(db_path: Path) -> set[str]:
    import sqlite3

    with sqlite3.connect(db_path) as conn:
        rows = conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'"
        ).fetchall()
    return {r[0] for r in rows}


def _minimal_record() -> GeneRecord:
    """Build a minimal valid GeneRecord with TP53 data for end-to-end test."""
    return GeneRecord(
        gene="TP53",
        timeline=Timeline(
            discoveries=[
                Discovery(
                    year=1979,
                    finding="TP53 phosphorylates X.",
                    method="Co-IP + kinase assay",
                    journal="Nature",
                    confidence="High",
                    confidence_rationale="Tier 1 biochemistry with replication",
                    pmids=["123456", "789012"],
                    is_preprint=False,
                )
            ],
            current_model="TP53 acts as a tumour suppressor by phosphorylating X.",
        ),
        narrative=Narrative(
            mechanistic_narrative="TP53 phosphorylates X.",
            teleology=[
                TeleologyStep(
                    year=1979,
                    claim="TP53 phosphorylates X.",
                    evidence="Co-IP + kinase assay in HEK293",
                    pmids=["123456"],
                    confidence="High",
                    gaps=["downstream substrate identity unresolved"],
                )
            ],
        ),
        corpus_meta=[
            {
                "pmid": "123456",
                "title": "TP53 founding paper",
                "source": "Nature",
                "date": "1979",
                "citation_count": 5000,
                "is_preprint": False,
            }
        ],
        cost={"total_usd": 0.20},
        run_date="2026-05-27T00:00:00",
        stage1_raw="{}",
        stage2_raw="{}",
    )


# ---------------------------------------------------------------------------
# Test 1: init_db creates all 10 denormalized tables on a fresh DB
# ---------------------------------------------------------------------------


def test_init_db_creates_all_denormalized_tables(tmp_path: Path) -> None:
    """init_db must create all 10 denormalized narrative tables on a fresh DB."""
    db = tmp_path / "fresh.db"
    init_db(db)
    tables = _tables_in_db(db)
    for table in DENORMALIZED_TABLES:
        assert table in tables, f"init_db did not create table: {table}"


# ---------------------------------------------------------------------------
# Test 2: upsert_record populates gene_mechanistic_narrative + discovery_pmid
# ---------------------------------------------------------------------------


def test_upsert_record_populates_gene_mechanistic_narrative_on_fresh_db(
    tmp_path: Path,
) -> None:
    """On a fresh DB, upsert_record must write the mechanistic_narrative and
    PMIDs into the denormalized tables (not just into genes.narrative_json)."""
    import sqlite3

    db = tmp_path / "fresh.db"
    init_db(db)
    record = _minimal_record()
    upsert_record(record, db)

    with sqlite3.connect(db) as conn:
        # gene_mechanistic_narrative must contain TP53's narrative
        nar_row = conn.execute(
            "SELECT mechanistic_narrative FROM gene_mechanistic_narrative WHERE gene = 'TP53'"
        ).fetchone()
        assert nar_row is not None, "No row in gene_mechanistic_narrative for TP53"
        assert nar_row[0] == "TP53 phosphorylates X.", (
            f"Wrong mechanistic_narrative: {nar_row[0]!r}"
        )

        # discovery_pmid must contain the PMIDs from the timeline discovery
        pmid_rows = conn.execute(
            "SELECT pmid FROM discovery_pmid WHERE gene = 'TP53'"
        ).fetchall()
        pmids = {r[0] for r in pmid_rows}
        assert "123456" in pmids, f"PMID 123456 missing from discovery_pmid; got {pmids}"
        assert "789012" in pmids, f"PMID 789012 missing from discovery_pmid; got {pmids}"
