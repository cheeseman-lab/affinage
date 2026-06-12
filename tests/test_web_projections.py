import json
import sqlite3

import pytest

from affinage.db import materialize_web_projections


def _make_db(path, rows):
    """Build a minimal DB with a genes table carrying prefetch_data_json blobs."""
    with sqlite3.connect(path) as conn:
        conn.execute(
            "CREATE TABLE genes ("
            "gene TEXT PRIMARY KEY, run_date TEXT NOT NULL DEFAULT '', "
            "timeline_json TEXT NOT NULL DEFAULT '{}', "
            "prefetch_data_json TEXT NOT NULL DEFAULT '{}')"
        )
        conn.executemany(
            "INSERT INTO genes (gene, prefetch_data_json) VALUES (?, ?)",
            [(g, json.dumps(blob)) for g, blob in rows],
        )
        conn.commit()


@pytest.fixture
def db_path(tmp_path):
    path = tmp_path / "proj.db"
    _make_db(
        path,
        [
            (
                "TP53",
                {
                    "uniprot": {
                        "accession": "P04637",
                        "full_name": "Cellular tumor antigen p53",
                        "length_aa": 393,
                        "mass_kda": 43.7,
                        "function": "Acts as a tumor suppressor.",
                        "subcellular_location": ["Nucleus", "Cytoplasm"],
                        "url": "https://www.uniprot.org/uniprotkb/P04637/entry",
                    },
                    "hgnc": {
                        "alias_symbol": ["p53", "LFS1"],
                        "prev_symbol": ["TRP53"],
                    },
                    "omim": [
                        {
                            "mim_id": "191170",
                            "title": "TP53",
                            "url": "https://omim.org/entry/191170",
                        },
                    ],
                },
            ),
            (
                "MYGENE",
                {
                    # Empty uniprot -> no gene_uniprot row; hgnc string location
                    "uniprot": {},
                    "hgnc": {"alias_symbol": ["FOO"], "prev_symbol": []},
                },
            ),
        ],
    )
    return path


def test_columns(db_path):
    materialize_web_projections(db_path)
    with sqlite3.connect(db_path) as conn:
        up_cols = [r[1] for r in conn.execute("PRAGMA table_info(gene_uniprot)")]
        al_cols = [r[1] for r in conn.execute("PRAGMA table_info(gene_hgnc_alias)")]
    assert up_cols == [
        "gene",
        "accession",
        "full_name",
        "length_aa",
        "mass_kda",
        "function_text",
        "subcellular_location",
        "url",
    ]
    assert al_cols == ["gene", "alias", "kind"]


def test_uniprot_function_mapping(db_path):
    summary = materialize_web_projections(db_path)
    assert summary["gene_uniprot"] == 1  # MYGENE empty-uniprot skipped
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        row = conn.execute("SELECT * FROM gene_uniprot WHERE gene = 'TP53'").fetchone()
    assert row["full_name"] == "Cellular tumor antigen p53"
    assert row["function_text"] == "Acts as a tumor suppressor."
    assert row["length_aa"] == 393
    assert row["subcellular_location"] == "Nucleus; Cytoplasm"


def test_empty_uniprot_skipped(db_path):
    materialize_web_projections(db_path)
    with sqlite3.connect(db_path) as conn:
        n = conn.execute("SELECT COUNT(*) FROM gene_uniprot WHERE gene = 'MYGENE'").fetchone()[0]
    assert n == 0


def test_alias_kinds(db_path):
    summary = materialize_web_projections(db_path)
    # TP53: 2 alias + 1 prev; MYGENE: 1 alias
    assert summary["gene_hgnc_alias"] == 4
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute(
            "SELECT alias, kind FROM gene_hgnc_alias WHERE gene = 'TP53' ORDER BY kind, alias"
        ).fetchall()
    got = {(r["alias"], r["kind"]) for r in rows}
    assert got == {("p53", "alias"), ("LFS1", "alias"), ("TRP53", "prev")}


def test_omim_rows(db_path):
    summary = materialize_web_projections(db_path)
    assert summary["gene_omim"] == 1  # only TP53 has an omim list
    with sqlite3.connect(db_path) as conn:
        cols = [r[1] for r in conn.execute("PRAGMA table_info(gene_omim)")]
        conn.row_factory = sqlite3.Row
        row = conn.execute("SELECT * FROM gene_omim WHERE gene = 'TP53'").fetchone()
    assert cols == ["gene", "mim_id", "title", "url"]
    assert row["mim_id"] == "191170"
    assert row["title"] == "TP53"


def test_idempotent(db_path):
    first = materialize_web_projections(db_path)
    second = materialize_web_projections(db_path)
    assert first == second
    with sqlite3.connect(db_path) as conn:
        n = conn.execute("SELECT COUNT(*) FROM gene_hgnc_alias").fetchone()[0]
    assert n == second["gene_hgnc_alias"]
