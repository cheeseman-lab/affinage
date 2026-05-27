from affinage.alias_filter import safe_query_terms


def test_drops_alias_equal_to_a_different_canonical_symbol():
    terms = safe_query_terms(
        "MOGAT2", aliases=["MGAT2", "DGAT2L5"], canonical_universe={"MGAT2", "MOGAT2"}
    )
    assert "MGAT2" not in terms        # MGAT2 is itself a canonical HGNC symbol -> collision risk
    assert terms[0] == "MOGAT2"        # query symbol always first
    assert "DGAT2L5" in terms          # harmless alias kept


def test_query_symbol_always_present_and_first():
    terms = safe_query_terms("GENE", aliases=[], canonical_universe=set())
    assert terms == ["GENE"]


def test_respects_max_aliases():
    terms = safe_query_terms(
        "GENE", aliases=[f"A{i}" for i in range(10)], canonical_universe=set(), max_aliases=3
    )
    assert terms == ["GENE", "A0", "A1", "A2"]
