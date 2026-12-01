import sqlite3

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from affinage_web import api, db
from affinage_web import server as mcp_server


def _build_db(path, narrative="HJURP deposits CENP-A."):
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE genes (gene TEXT PRIMARY KEY, run_date TEXT NOT NULL);
        CREATE TABLE gene_mechanistic_narrative (gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE gene_term (gene TEXT, axis TEXT, term_id TEXT, term_label TEXT,
                                support_count INT);
        CREATE TABLE gene_partner (gene TEXT, partner TEXT);
        CREATE TABLE gene_complex (gene TEXT, complex_name TEXT);
        CREATE TABLE gene_discovery (gene TEXT, idx INT, year INT, finding TEXT, method TEXT,
                                     journal TEXT, confidence TEXT, confidence_rationale TEXT,
                                     is_preprint INT);
        CREATE TABLE discovery_pmid (gene TEXT, idx INT, pmid TEXT);
        CREATE TABLE gene_corpus_paper (gene TEXT, pmid TEXT, title TEXT, journal TEXT, year INT,
                                        citations INT, is_preprint INT);
        CREATE TABLE gene_hgnc_alias (gene TEXT, alias TEXT, kind TEXT);
        """
    )
    conn.executemany(
        "INSERT INTO genes VALUES (?, ?)",
        [("HJURP", "2026-04-28T10:00:00"), ("C18ORF21", "2026-04-29T08:30:00")],
    )
    conn.executemany(
        "INSERT INTO gene_mechanistic_narrative VALUES (?, ?)",
        [("HJURP", narrative), ("C18ORF21", "")],
    )
    conn.execute("INSERT INTO gene_term VALUES ('HJURP', 'localization', 'GO:0000775', 'cen', 3)")
    conn.execute(
        "INSERT INTO gene_discovery VALUES ('HJURP', 0, 2009, 'f', 'm', 'Cell', 'High', '', 0)"
    )
    conn.execute("INSERT INTO discovery_pmid VALUES ('HJURP', 0, '19410544')")
    conn.execute(
        "INSERT INTO gene_corpus_paper VALUES ('HJURP', '19410544', 't', 'Cell', 2009, 500, 0)"
    )
    conn.execute("INSERT INTO gene_partner VALUES ('HJURP', 'CENPA')")
    conn.execute("INSERT INTO gene_hgnc_alias VALUES ('HJURP', 'FAKTS', 'alias_symbol')")
    conn.commit()
    conn.close()


def _point_db_at(path, monkeypatch):
    monkeypatch.setenv("AFFINAGE_DB_PATH", str(path))
    monkeypatch.setattr(db, "_local", type(db._local)())
    for cache in ("_known", "_alias_to_canon", "_stats_cache", "_version_cache"):
        monkeypatch.setattr(db, cache, None)


@pytest.fixture
def client(tmp_path, monkeypatch):
    path = tmp_path / "affinage.db"
    _build_db(path)
    _point_db_at(path, monkeypatch)
    app = FastAPI()
    app.include_router(api.router)
    return TestClient(app)


def test_mechanism_profile_404_on_unknown_symbol(client):
    assert client.get("/api/mechanism_profile/NOTAREALGENE1").status_code == 404
    assert client.get("/api/mechanistic_narrative/NOTAREALGENE1").status_code == 404


def test_mechanism_profile_known_gene(client):
    r = client.get("/api/mechanism_profile/HJURP")
    assert r.status_code == 200
    assert r.json()["partners"] == ["CENPA"]
    assert r.json()["localization"][0]["term_id"] == "GO:0000775"


def test_mechanism_profile_empty_for_known_uncharacterized_gene(client):
    r = client.get("/api/mechanism_profile/C18ORF21")
    assert r.status_code == 200
    assert r.json()["partners"] == []


def test_mechanism_profile_resolves_alias(client):
    r = client.get("/api/mechanism_profile/FAKTS")
    assert r.status_code == 200
    assert r.json()["gene"] == "HJURP"


@pytest.mark.parametrize("endpoint", ["discoveries", "corpus"])
def test_list_endpoints_separate_unknown_from_empty(client, endpoint):
    assert client.get(f"/api/{endpoint}/NOTAREALGENE1").status_code == 404
    known_empty = client.get(f"/api/{endpoint}/C18ORF21")
    assert known_empty.status_code == 200
    assert known_empty.json() == []
    via_alias = client.get(f"/api/{endpoint}/FAKTS")
    assert via_alias.status_code == 200
    assert len(via_alias.json()) == 1


def test_mcp_tools_report_unknown_symbol(client):
    for tool in (
        mcp_server.get_mechanism_profile,
        mcp_server.get_discoveries,
        mcp_server.get_corpus,
    ):
        assert "Gene not found" in tool("NOTAREALGENE1")
    assert "CENPA" in mcp_server.get_mechanism_profile("HJURP")
    assert "19410544" in mcp_server.get_discoveries("HJURP")
    assert "No discoveries" in mcp_server.get_discoveries("C18ORF21")


def test_version_payload(client):
    v = client.get("/api/version").json()
    assert v["genes"] == 2
    assert v["corpus_cutoff"] == "2026-04-29"
    assert v["run_date_min"] == "2026-04-28T10:00:00"
    assert v["run_date_max"] == "2026-04-29T08:30:00"
    assert len(v["content_sha256"]) == 64
    assert v["snapshot"] == f"2026-04-29-{v['content_sha256'][:12]}"
    assert v["service_version"]


def test_version_tracks_content(tmp_path, monkeypatch):
    digests = []
    for name, narrative in [("a.db", "x"), ("b.db", "x"), ("c.db", "y")]:
        _build_db(tmp_path / name, narrative=narrative)
        _point_db_at(tmp_path / name, monkeypatch)
        digests.append(db.get_version()["content_sha256"])
    assert digests[0] == digests[1]
    assert digests[0] != digests[2]


def test_version_503_without_db(tmp_path, monkeypatch):
    _point_db_at(tmp_path / "missing.db", monkeypatch)
    app = FastAPI()
    app.include_router(api.router)
    assert TestClient(app).get("/api/version").status_code == 503
