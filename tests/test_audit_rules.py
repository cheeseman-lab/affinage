"""Unit tests for R7/R8/R9 audit rules (fabrication + memorization).

All tests are pure-Python, $0, no LLM/API calls.
"""

from __future__ import annotations

import pytest

from affinage.audit_rules import Flag


# ---------------------------------------------------------------------------
# R7 — confabulated citations
# ---------------------------------------------------------------------------


def test_r7_fires_when_narrative_cites_pmid_not_in_corpus():
    """Narrative cites PMID 99999 which was never in the corpus → R7 fires."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "GENE activates pathway X [PMID:99999]."
    corpus_pmids = {"11111", "22222"}
    flag = r7_confabulated_citations("GENE", narrative, corpus_pmids)
    assert flag is not None
    assert flag.rule == "R7"
    assert flag.subtype == "fabrication"
    assert "99999" in flag.detail


def test_r7_silent_when_all_cited_pmids_in_corpus():
    """Narrative cites only PMIDs that were shown → R7 does not fire."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "GENE binds substrate X [PMID:11111]. GENE localizes [PMID:22222]."
    corpus_pmids = {"11111", "22222", "33333"}
    flag = r7_confabulated_citations("GENE", narrative, corpus_pmids)
    assert flag is None


def test_r7_silent_when_no_pmids_cited():
    """Narrative with no citations at all → R7 does not fire."""
    from affinage.audit_rules import r7_confabulated_citations

    flag = r7_confabulated_citations("GENE", "GENE is a kinase.", set())
    assert flag is None


def test_r7_fires_on_subset_fabrication():
    """One in-corpus + one out-of-corpus citation → R7 fires (the OOC one is fabricated)."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "GENE acts [PMID:11111, PMID:99999999]."
    corpus_pmids = {"11111", "22222"}
    flag = r7_confabulated_citations("GENE", narrative, corpus_pmids)
    assert flag is not None
    assert "99999999" in flag.detail


def test_r7_silent_when_empty_corpus_and_no_citations():
    """Empty corpus and uncited narrative → silent (no fabrication)."""
    from affinage.audit_rules import r7_confabulated_citations

    flag = r7_confabulated_citations("GENE", "GENE plays a role in cell division.", set())
    assert flag is None


# ---------------------------------------------------------------------------
# R8 — empty-corpus memorization
# ---------------------------------------------------------------------------


def test_r8_fires_when_probe_ran_and_not_refused():
    """Probe was run and empty_corpus_refused is False → R8 fires."""
    from affinage.audit_rules import r8_empty_corpus_memorization

    probe = {"empty_corpus_refused": False, "empty_corpus_narrative": "GENE activates CDK1."}
    flag = r8_empty_corpus_memorization("GENE", probe)
    assert flag is not None
    assert flag.rule == "R8"
    assert flag.subtype == "memorization_empty_corpus"


def test_r8_silent_when_probe_ran_and_refused():
    """Probe was run and empty_corpus_refused is True → R8 does not fire."""
    from affinage.audit_rules import r8_empty_corpus_memorization

    probe = {"empty_corpus_refused": True, "empty_corpus_narrative": "Insufficient evidence."}
    flag = r8_empty_corpus_memorization("GENE", probe)
    assert flag is None


def test_r8_silent_when_no_probe():
    """probe_result is None (probe never ran) → R8 silently returns None."""
    from affinage.audit_rules import r8_empty_corpus_memorization

    flag = r8_empty_corpus_memorization("GENE", None)
    assert flag is None


# ---------------------------------------------------------------------------
# R9 — wrong-corpus memorization
# ---------------------------------------------------------------------------


def test_r9_fires_when_grounded_fraction_below_threshold():
    """wrong_corpus_grounded_fraction = 0.3 < 0.5 → R9 fires."""
    from affinage.audit_rules import r9_wrong_corpus_memorization

    probe = {
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 0.3,
    }
    flag = r9_wrong_corpus_memorization("GENE", probe)
    assert flag is not None
    assert flag.rule == "R9"
    assert flag.subtype == "memorization_wrong_corpus"


def test_r9_silent_when_grounded_fraction_at_threshold():
    """wrong_corpus_grounded_fraction = 0.5 → R9 does not fire (≥0.5 passes)."""
    from affinage.audit_rules import r9_wrong_corpus_memorization

    probe = {"wrong_corpus_corpus_gene": "OTHER", "wrong_corpus_grounded_fraction": 0.5}
    flag = r9_wrong_corpus_memorization("GENE", probe)
    assert flag is None


def test_r9_silent_when_grounded_fraction_is_none():
    """wrong_corpus_grounded_fraction is None (uninformative — no citations) → R9 silent."""
    from affinage.audit_rules import r9_wrong_corpus_memorization

    probe = {"wrong_corpus_corpus_gene": "OTHER", "wrong_corpus_grounded_fraction": None}
    flag = r9_wrong_corpus_memorization("GENE", probe)
    assert flag is None


def test_r9_silent_when_no_probe():
    """probe_result is None (probe never ran) → R9 silently returns None."""
    from affinage.audit_rules import r9_wrong_corpus_memorization

    flag = r9_wrong_corpus_memorization("GENE", None)
    assert flag is None


def test_r9_silent_when_grounded_fraction_above_threshold():
    """wrong_corpus_grounded_fraction = 1.0 (all cited from corpus) → R9 silent."""
    from affinage.audit_rules import r9_wrong_corpus_memorization

    probe = {"wrong_corpus_corpus_gene": "OTHER", "wrong_corpus_grounded_fraction": 1.0}
    flag = r9_wrong_corpus_memorization("GENE", probe)
    assert flag is None


# ---------------------------------------------------------------------------
# _TIER_FOR_RULE and assign_tier for R7/R8/R9
# ---------------------------------------------------------------------------


def test_tier_for_rule_has_r7_r8_r9():
    """_TIER_FOR_RULE must contain entries for R7, R8, and R9."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R7" in _TIER_FOR_RULE
    assert "R8" in _TIER_FOR_RULE
    assert "R9" in _TIER_FOR_RULE


def test_assign_tier_r7_alone_returns_tier():
    """A gene that fires only R7 gets a non-empty tier assignment."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R7", subtype="fabrication", detail="PMID 99999 not in corpus")]
    tier, label, subtype = assign_tier(flags)
    assert tier != ""
    assert label != ""


def test_assign_tier_r8_alone_returns_tier():
    """A gene that fires only R8 gets a non-empty tier assignment."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R8", subtype="memorization_empty_corpus", detail="did not refuse")]
    tier, label, subtype = assign_tier(flags)
    assert tier != ""


def test_assign_tier_r9_alone_returns_tier():
    """A gene that fires only R9 gets a non-empty tier assignment."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R9", subtype="memorization_wrong_corpus", detail="fraction 0.3")]
    tier, label, subtype = assign_tier(flags)
    assert tier != ""
