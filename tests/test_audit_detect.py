"""Tests for affinage.audit_detect.detect_flags.

These lock the reusable R4-R9 orchestration extracted from
scripts/detect_audit_flags.py, including the context_db split that lets
a variant narrative DB (no gene_uniprot / gene_hgnc_alias) borrow
gene-intrinsic context from a separate reference DB.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

from affinage import audit_detect


def _make_db(
    path: Path,
    narratives: dict[str, str],
    uniprot: dict[str, str] | None = None,
    aliases: dict[str, list[str]] | None = None,
    discovery_pmids: dict[str, list[str]] | None = None,
) -> None:
    """Build a minimal SQLite with the tables detect_flags reads."""
    con = sqlite3.connect(path)
    con.executescript(
        """
        CREATE TABLE gene_mechanistic_narrative (
            gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE gene_uniprot (
            gene TEXT PRIMARY KEY, accession TEXT, full_name TEXT,
            length_aa INT, mass_kda REAL, function_text TEXT,
            subcellular_location TEXT, url TEXT);
        CREATE TABLE gene_hgnc_alias (
            gene TEXT, alias TEXT, kind TEXT,
            PRIMARY KEY (gene, alias, kind));
        CREATE TABLE discovery_pmid (
            gene TEXT, idx INT, pmid TEXT,
            PRIMARY KEY (gene, idx, pmid));
        """
    )
    for g, txt in narratives.items():
        con.execute(
            "INSERT INTO gene_mechanistic_narrative (gene, mechanistic_narrative) VALUES (?, ?)",
            (g, txt),
        )
    for g, fn in (uniprot or {}).items():
        con.execute(
            "INSERT INTO gene_uniprot (gene, function_text) VALUES (?, ?)", (g, fn)
        )
    for g, al in (aliases or {}).items():
        for a in al:
            con.execute(
                "INSERT INTO gene_hgnc_alias (gene, alias, kind) VALUES (?, ?, 'alias_symbol')",
                (g, a),
            )
    for g, pmids in (discovery_pmids or {}).items():
        for i, p in enumerate(pmids):
            con.execute(
                "INSERT INTO discovery_pmid (gene, idx, pmid) VALUES (?, ?, ?)",
                (g, i, str(p)),
            )
    con.commit()
    con.close()


def test_detect_flags_fires_r8_and_spares_clean(tmp_path):
    """A refusal narrative with rich UniProt fires R8 (recall_miss);
    a clean gene with a normal narrative is not flagged."""
    db = tmp_path / "narr.db"
    _make_db(
        db,
        narratives={
            # R8: refusal opener + rich UniProt (>=200 chars) => recall_miss
            "BADGENE": "No on-target evidence was found in the retrieved corpus.",
            # clean: a normal protein narrative, modest UniProt
            "GOODGENE": "GOODGENE is a kinase that phosphorylates substrates at the spindle.",
        },
        uniprot={
            "BADGENE": "X" * 400,  # rich curated function => R8 fires
            "GOODGENE": "Y" * 50,
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "BADGENE" in by_gene, "refusal-with-rich-UniProt gene must be flagged"
    assert by_gene["BADGENE"]["Subtype"] == "recall_miss"
    assert by_gene["BADGENE"]["Tier"] == "2_RERUN"
    assert "R8" in by_gene["BADGENE"]["Rules_Fired"]
    assert by_gene["BADGENE"]["UniProt_Band"] == "medium"  # 400 chars => 200<=n<1000

    assert "GOODGENE" not in by_gene, "a clean gene must never be flagged"


def test_context_db_supplies_uniprot_length_for_r8(tmp_path):
    """The whole reason context_db exists: narrative_db has the refusal
    text but NO gene_uniprot row (up_chars=0 => R8 cannot fire). The
    context_db carries the rich UniProt function for the same gene, so
    detect_flags(narrative_db, context_db) DOES fire R8, while
    detect_flags(narrative_db) alone does NOT."""
    narrative_db = tmp_path / "variant.db"
    context_db = tmp_path / "reference.db"

    # Variant DB: refusal narrative, but no gene_uniprot row for X.
    _make_db(
        narrative_db,
        narratives={"XGENE": "Unable to synthesize an on-target mechanism."},
        uniprot={},  # deliberately empty -> up_chars 0
    )
    # Reference DB: same gene has rich curated UniProt function.
    _make_db(
        context_db,
        narratives={"XGENE": "Unable to synthesize an on-target mechanism."},
        uniprot={"XGENE": "Z" * 500},
    )

    without_ctx = {r["Gene"] for r in audit_detect.detect_flags(narrative_db)}
    assert "XGENE" not in without_ctx, (
        "without context_db, up_chars=0 so R8 must NOT fire"
    )

    with_ctx = {
        r["Gene"]: r
        for r in audit_detect.detect_flags(narrative_db, context_db=context_db)
    }
    assert "XGENE" in with_ctx, "context_db UniProt length must make R8 fire"
    assert with_ctx["XGENE"]["Subtype"] == "recall_miss"
    assert with_ctx["XGENE"]["UniProt_Band"] == "medium"  # 500 chars from context
