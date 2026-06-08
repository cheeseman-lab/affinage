from affinage.alias_filter import (
    build_alias_owners,
    safe_query_terms,
    unambiguous_aliases,
)


def test_unambiguous_aliases_drops_shared_keeps_unique():
    owners = {"MCT4": {"SLC16A3", "SLC16A4"}, "MCT5": {"SLC16A4"}, "MEIOK21": {"BRME1"}}
    # ambiguous (shared) dropped; unique kept
    assert unambiguous_aliases("SLC16A4", ["MCT4", "MCT5"], owners) == ["MCT5"]
    assert unambiguous_aliases("BRME1", ["MEIOK21"], owners) == ["MEIOK21"]
    # no owners map -> unchanged
    assert unambiguous_aliases("X", ["A", "B"], None) == ["A", "B"]
    # the gene's own symbol is never returned as an alias
    assert "SLC16A4" not in unambiguous_aliases("SLC16A4", ["SLC16A4", "MCT5"], owners)


def test_build_alias_owners_maps_tokens_to_claiming_symbols():
    docs = [
        {"symbol": "SLC16A3", "status": "Approved", "alias_symbol": ["MCT4"]},
        {"symbol": "SLC16A4", "status": "Approved", "alias_symbol": ["MCT4", "MCT5"]},
        {"symbol": "POP1", "status": "Approved"},
        {"symbol": "PYDC1", "status": "Approved", "alias_symbol": ["POP1"], "prev_symbol": []},
        {"symbol": "WITHDRAWN", "status": "Entry Withdrawn", "alias_symbol": ["ZZZ"]},
    ]
    owners = build_alias_owners(docs)
    assert owners["MCT4"] == {"SLC16A3", "SLC16A4"}  # shared alias -> ambiguous
    assert owners["MCT5"] == {"SLC16A4"}  # unique alias
    assert owners["POP1"] == {"POP1", "PYDC1"}  # approved symbol + another's alias
    assert "ZZZ" not in owners  # non-approved docs ignored


def test_alias_owners_dict_drops_shared_alias_for_both_genes():
    """The MCT4 case: drop from the spurious claimant; the rightful owner is
    protected by keeping its canonical symbol (never filtered)."""
    owners = {"MCT4": {"SLC16A3", "SLC16A4"}, "MCT5": {"SLC16A4"}}
    t4 = safe_query_terms("SLC16A4", ["MCT4", "MCT5"], owners)
    assert "MCT4" not in t4 and t4[0] == "SLC16A4" and "MCT5" in t4
    t3 = safe_query_terms("SLC16A3", ["MCT4"], owners)
    assert t3 == ["SLC16A3"]  # loses shared alias but keeps canonical symbol


def test_alias_owners_dict_keeps_unambiguous_alias():
    owners = {"FOO": {"GENEX"}}  # FOO claimed only by GENEX
    assert safe_query_terms("GENEX", ["FOO"], owners) == ["GENEX", "FOO"]


def test_drops_alias_equal_to_a_different_canonical_symbol():
    terms = safe_query_terms(
        "MOGAT2", aliases=["MGAT2", "DGAT2L5"], canonical_universe={"MGAT2", "MOGAT2"}
    )
    assert "MGAT2" not in terms  # MGAT2 is itself a canonical HGNC symbol -> collision risk
    assert terms[0] == "MOGAT2"  # query symbol always first
    assert "DGAT2L5" in terms  # harmless alias kept


def test_query_symbol_always_present_and_first():
    terms = safe_query_terms("GENE", aliases=[], canonical_universe=set())
    assert terms == ["GENE"]


def test_respects_max_aliases():
    terms = safe_query_terms(
        "GENE", aliases=[f"A{i}" for i in range(10)], canonical_universe=set(), max_aliases=3
    )
    assert terms == ["GENE", "A0", "A1", "A2"]
