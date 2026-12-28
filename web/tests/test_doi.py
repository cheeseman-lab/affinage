import pytest

from affinage_web import doi as doimod


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("10.1038/s41586-020-2649-2", "10.1038/s41586-020-2649-2"),
        ("https://doi.org/10.1038/Abc", "10.1038/abc"),
        ("  doi:10.1101/2024.01.01.123 ", "10.1101/2024.01.01.123"),
    ],
)
def test_normalize(raw, expected):
    assert doimod.normalize(raw) == expected


def test_bad_shape_raises_400():
    with pytest.raises(doimod.DOIError) as e:
        doimod.validate_and_resolve("not-a-doi")
    assert e.value.status == 400


def test_resolves_and_builds_citation(monkeypatch):
    msg = {
        "title": ["A great paper about LENG8"],
        "author": [{"family": "Smith", "given": "J"}, {"family": "Doe"}],
        "container-title": ["Nature"],
        "published": {"date-parts": [[2024, 5]]},
    }
    monkeypatch.setattr(doimod, "_crossref_get", lambda d: msg)
    r = doimod.validate_and_resolve("10.1038/s41586-020-2649-2")
    assert r.title == "A great paper about LENG8"
    assert r.year == 2024
    assert r.citation == "Smith et al., Nature 2024"


def test_missing_fields_degrade_gracefully(monkeypatch):
    monkeypatch.setattr(doimod, "_crossref_get", lambda d: {"title": ["T"]})
    r = doimod.validate_and_resolve("10.1234/x")
    assert r.title == "T"
    assert r.year is None
    assert r.citation  # non-empty fallback


def test_not_found_raises_404(monkeypatch):
    def boom(d):
        raise doimod.DOIError("DOI not found", 404)

    monkeypatch.setattr(doimod, "_crossref_get", boom)
    with pytest.raises(doimod.DOIError) as e:
        doimod.validate_and_resolve("10.1234/missing")
    assert e.value.status == 404
