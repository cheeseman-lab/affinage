from affinage.pubmed import build_title_query


def test_build_title_query_drops_colliding_alias():
    q = build_title_query("MOGAT2", ["MGAT2", "FOO"], canonical_universe={"MGAT2", "MOGAT2"})
    assert "MGAT2[Title]" not in q
    assert "MOGAT2[Title]" in q
    assert "FOO[Title]" in q
    assert "hasabstract" in q


def test_build_title_query_no_universe_keeps_all():
    q = build_title_query("GENE", ["ALT"], canonical_universe=set())
    assert "GENE[Title]" in q and "ALT[Title]" in q


def test_build_title_query_none_universe_does_no_filtering():
    # With None, even an alias that is itself a canonical symbol is kept
    # (back-compat: no filtering at all).
    q = build_title_query("MOGAT2", ["MGAT2"], canonical_universe=None)
    assert "MGAT2[Title]" in q
    assert "MOGAT2[Title]" in q
