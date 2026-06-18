import pytest
from affinage_web import submissions as S
from affinage_web.doi import ResolvedDOI


def test_section_lists_submissions(tmp_path, monkeypatch):
    dbp = tmp_path / "subs.db"
    monkeypatch.setenv("AFFINAGE_SUBMISSIONS_DB_PATH", str(dbp))
    S.add("LENG8", "Iain", "Missed REX paper",
          ResolvedDOI("10.1/x", "REX complex paper", "Smith et al., Nature 2024", 2024),
          "h", path=dbp)
    # Render just the template fragment via Jinja to avoid needing the full record.
    from affinage_web.api import templates
    html = templates.get_template("_missed_lit.html").render(
        gene="LENG8", submissions=S.list_for_gene("LENG8", path=dbp), submissions_enabled=True)
    assert "REX complex paper" in html
    assert "Smith et al., Nature 2024" in html
    assert 'action="/gene/LENG8/missed-literature"' in html or "missed-literature" in html
