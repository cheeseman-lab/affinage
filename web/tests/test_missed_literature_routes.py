import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from affinage_web import submissions as S
from affinage_web import submissions_routes as R
from affinage_web import doi as doimod
from affinage_web.doi import ResolvedDOI


@pytest.fixture
def client(tmp_path, monkeypatch):
    dbp = tmp_path / "subs.db"
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_DB_PATH", str(dbp))
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_ENABLED", "1")
    monkeypatch.setenv("AFFINAGE_ADMIN_TOKEN", "secret")
    # canonical-symbol resolution without the main DB
    monkeypatch.setattr(R.db, "resolve_symbol", lambda s: (s.upper(), None))
    monkeypatch.setattr(doimod, "validate_and_resolve",
                        lambda raw: ResolvedDOI("10.1/x", "T", "Smith et al., Nature 2024", 2024))
    app = FastAPI()
    app.include_router(R.router)
    return TestClient(app)


def _post(client, **over):
    body = {"submitter": "Iain", "doi": "10.1/x", "reason": "missed", "website": ""}
    body.update(over)
    return client.post("/gene/LENG8/missed-literature", json=body)


def test_submit_ok(client):
    r = _post(client)
    assert r.status_code == 200
    assert r.json()["gene"] == "LENG8"


def test_duplicate_409(client):
    _post(client)
    assert _post(client).status_code == 409


def test_bad_doi_400(client, monkeypatch):
    def boom(raw): raise doimod.DOIError("bad", 400)
    monkeypatch.setattr(doimod, "validate_and_resolve", boom)
    assert _post(client, doi="x").status_code == 400


def test_honeypot_silently_dropped(client):
    r = _post(client, website="http://spam")
    assert r.status_code == 200 and r.json().get("dropped") is True
    assert S.list_for_gene("LENG8") == []  # honeypot stored nothing (env points at tmp db)


def test_missing_fields_400(client):
    assert _post(client, submitter="").status_code == 400


def test_killswitch_403(client, monkeypatch):
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_ENABLED", "0")
    assert _post(client).status_code == 403


def test_rate_limit_429(client, monkeypatch):
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_RATE_PER_HOUR", "1")
    monkeypatch.setattr(doimod, "validate_and_resolve",
                        lambda raw: ResolvedDOI(f"10.1/{raw}", "T", "c", 2024))
    assert client.post("/gene/LENG8/missed-literature",
                       json={"submitter": "a", "doi": "a", "reason": "r"}).status_code == 200
    assert client.post("/gene/LENG8/missed-literature",
                       json={"submitter": "a", "doi": "b", "reason": "r"}).status_code == 429


def test_delete_requires_token(client):
    sid = _post(client).json()["id"]
    assert client.delete(f"/missed-literature/{sid}").status_code == 401
    assert client.delete(f"/missed-literature/{sid}",
                         headers={"X-Admin-Token": "secret"}).status_code == 200
