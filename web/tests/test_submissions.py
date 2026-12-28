import pytest

from affinage_web import submissions as S
from affinage_web.doi import ResolvedDOI

R = ResolvedDOI(doi="10.1/x", title="T", citation="Smith et al., Nature 2024", year=2024)


@pytest.fixture
def path(tmp_path):
    p = tmp_path / "subs.db"
    S.init_db(p)
    return p


def test_add_then_list(path):
    row = S.add("LENG8", "Iain", "Missed key paper", R, "iphash", path=path)
    assert row["gene"] == "LENG8" and row["title"] == "T"
    rows = S.list_for_gene("LENG8", path=path)
    assert len(rows) == 1 and rows[0]["citation"] == "Smith et al., Nature 2024"


def test_dedupe_same_gene_doi(path):
    S.add("LENG8", "A", "r", R, "h", path=path)
    with pytest.raises(S.DuplicateError):
        S.add("LENG8", "B", "r2", R, "h", path=path)


def test_hide_removes_from_list(path):
    row = S.add("LENG8", "A", "r", R, "h", path=path)
    assert S.hide(row["id"], path=path) is True
    assert S.list_for_gene("LENG8", path=path) == []


def test_recent_count(path):
    S.add("LENG8", "A", "r", R, "samehash", path=path)
    assert S.recent_count("samehash", path=path) == 1
    assert S.recent_count("other", path=path) == 0


def test_ip_hash_is_stable_and_salted(monkeypatch):
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_SALT", "s1")
    h1 = S.ip_hash("1.2.3.4")
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_SALT", "s2")
    assert S.ip_hash("1.2.3.4") != h1  # salt changes the hash


def test_enabled_killswitch(monkeypatch):
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_ENABLED", "0")
    assert S.enabled() is False
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_ENABLED", "1")
    assert S.enabled() is True
