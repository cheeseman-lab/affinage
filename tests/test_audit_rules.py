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


# ---------------------------------------------------------------------------
# R10 — uncited synthesis (training-data leakage)
# ---------------------------------------------------------------------------


def test_r10_fires_on_uncited_leakage():
    """4 sentences, 2 with [PMID:X] and 2 without. 50% uncited > 30% threshold → R10 fires."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "GENE activates CDK1 [PMID:11111]. "
        "GENE is a kinase. "
        "GENE phosphorylates CCNB1 [PMID:22222]. "
        "GENE localizes to the nucleus."
    )
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "uncited_synthesis"
    assert "2/4" in flag.detail


def test_r10_does_not_fire_on_mostly_cited():
    """4 sentences, 1 uncited, 3 cited. 25% < 30% threshold → returns None."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "GENE activates CDK1 [PMID:11111]. "
        "GENE phosphorylates CCNB1 [PMID:22222]. "
        "GENE localizes to the nucleus. "
        "GENE interacts with AURKA [PMID:33333]."
    )
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r10_silent_on_short_narrative():
    """2 claims even if both uncited — min_claims=3 not met → returns None."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = "GENE is a kinase. GENE localizes to the centrosome."
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r10_silent_on_empty_narrative():
    """Empty string → 0 claims → returns None."""
    from affinage.audit_rules import r10_uncited_synthesis

    flag = r10_uncited_synthesis("GENE", "")
    assert flag is None


def test_r10_threshold_at_boundary():
    """Exactly 30% uncited (3/10) → does NOT fire (strict >). 4/10 = 40% does fire."""
    from affinage.audit_rules import r10_uncited_synthesis

    # 3 uncited out of 10 = exactly 30% → should NOT fire (strict >)
    cited = " [PMID:11111]"
    sentences_cited = [f"GENE does action {i}{cited}." for i in range(7)]
    sentences_uncited = [f"GENE has property {i}." for i in range(3)]
    narrative_30 = " ".join(sentences_cited + sentences_uncited)
    flag_30 = r10_uncited_synthesis("GENE", narrative_30)
    assert flag_30 is None, "exactly 30% should not fire (strict >)"

    # 4 uncited out of 10 = 40% → should fire
    sentences_cited_4 = [f"GENE does action {i}{cited}." for i in range(6)]
    sentences_uncited_4 = [f"GENE has property {i}." for i in range(4)]
    narrative_40 = " ".join(sentences_cited_4 + sentences_uncited_4)
    flag_40 = r10_uncited_synthesis("GENE", narrative_40)
    assert flag_40 is not None, "40% uncited should fire"


def test_r10_real_OO_PC_narrative_would_fire():
    """OO PC narrative: 4 claims, 3 uncited (75% > 30%) → R10 must fire.

    This is the diagnostic failure case R10 was built to catch: the Opus→Opus
    configuration produced a narrative with uncited declarative biochemistry
    leaking from model training rather than being synthesised from corpus papers.
    """
    from affinage.audit_rules import r10_uncited_synthesis

    oo_pc_narrative = (
        "Pyruvate carboxylase (PC) is a mitochondrial enzyme that catalyzes the "
        "ATP-dependent carboxylation of pyruvate to oxaloacetate, a key anaplerotic "
        "and gluconeogenic reaction. "
        "In the liver of diet-induced obese mice, PC protein levels are elevated in "
        "association with hyperglycemia, implicating PC in increased hepatic glucose "
        "output during obesity. "
        "Eight weeks of treadmill exercise training attenuates hepatic PC protein "
        "abundance concurrent with reduced hyperglycemia and restored Akt "
        "phosphorylation, linking PC expression to insulin-responsive gluconeogenic "
        "flux [PMID:28710665]. "
        "Direct loss-of-function evidence for PC in this context has not been "
        "reported in the available literature."
    )
    flag = r10_uncited_synthesis("PC", oo_pc_narrative)
    assert flag is not None, (
        "R10 must fire on the OO PC narrative: 3/4 claims are uncited (75% > 30% threshold)"
    )
    assert flag.rule == "R10"
    assert flag.subtype == "uncited_synthesis"


def test_tier_for_rule_has_r10():
    """_TIER_FOR_RULE must contain an entry for R10."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R10" in _TIER_FOR_RULE


def test_assign_tier_r10_alone_returns_validity_tier():
    """A gene that fires only R10 gets tier 4_VALIDITY."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R10", subtype="uncited_synthesis", detail="3/4 claims uncited (75%)")]
    tier, label, subtype = assign_tier(flags)
    assert tier == "4_VALIDITY"
    assert label != ""


# ---------------------------------------------------------------------------
# R10 — uncited_synthesis
# ---------------------------------------------------------------------------


def test_r10_silent_when_all_sentences_cited():
    """All sentences have [PMID:...] citations → R10 does not fire."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "GENE phosphorylates CDK1 at Tyr15 to inhibit mitotic entry [PMID:11111]. "
        "GENE is recruited to the spindle checkpoint via MAD2 interaction [PMID:22222]. "
        "Depletion of GENE causes premature mitotic entry [PMID:33333]."
    )
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r10_silent_with_one_uncited_opening_and_three_cited():
    """One uncited opening + three cited sentences → 0.25 fraction, below 0.30 → no flag."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "GENE is a mitotic kinase involved in cell cycle regulation. "
        "GENE phosphorylates CDK1 at Tyr15 [PMID:11111]. "
        "GENE interacts with CDC25C [PMID:22222]. "
        "Depletion causes spindle defects [PMID:33333]."
    )
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r10_fires_when_majority_uncited():
    """3 uncited sentences out of 4 total → fraction 0.75, above 0.30 → R10 fires."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "PC is a mitochondrial enzyme that catalyzes the ATP-dependent carboxylation of pyruvate. "
        "It is a biotin-dependent carboxylase found in all organisms. "
        "PC plays a central role in gluconeogenesis and lipogenesis. "
        "PC is required for anaplerosis in cancer cells [PMID:12345]."
    )
    flag = r10_uncited_synthesis("GENE", narrative)
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "uncited_synthesis"


def test_r10_fires_at_custom_threshold():
    """uncited_fraction_threshold is tunable: 1/3 ≈ 0.33 fires at default (0.30) but not at 0.40."""
    from affinage.audit_rules import r10_uncited_synthesis

    narrative = (
        "GENE is a protein kinase. "
        "GENE phosphorylates CDK1 [PMID:11111]. "
        "GENE localizes to the nucleus [PMID:22222]."
    )
    flag_default = r10_uncited_synthesis("GENE", narrative)
    assert flag_default is not None  # 1/3 ≈ 0.33 > 0.30 default threshold → fires

    flag_lenient = r10_uncited_synthesis("GENE", narrative, uncited_fraction_threshold=0.40)
    assert flag_lenient is None  # 1/3 ≈ 0.33 < 0.40 lenient threshold → silent


# ---------------------------------------------------------------------------
# R11 — model_safety_refusal
# ---------------------------------------------------------------------------


def test_r11_silent_when_both_none():
    """Both stop_reasons are None (older records) → R11 silently returns None."""
    from affinage.audit_rules import r11_model_safety_refusal

    flag = r11_model_safety_refusal("GENE", None, None)
    assert flag is None


def test_r11_fires_when_stage1_is_refusal():
    """stage1_stop_reason='refusal' → R11 fires."""
    from affinage.audit_rules import r11_model_safety_refusal

    flag = r11_model_safety_refusal("GENE", "refusal", "end_turn")
    assert flag is not None
    assert flag.rule == "R11"
    assert flag.subtype == "model_safety_refusal"


def test_r11_fires_when_stage2_is_refusal():
    """stage2_stop_reason='refusal' → R11 fires."""
    from affinage.audit_rules import r11_model_safety_refusal

    flag = r11_model_safety_refusal("GENE", "end_turn", "refusal")
    assert flag is not None
    assert flag.rule == "R11"
    assert flag.subtype == "model_safety_refusal"


def test_r11_silent_when_both_end_turn():
    """Both stop_reasons are 'end_turn' (normal completion) → R11 does not fire."""
    from affinage.audit_rules import r11_model_safety_refusal

    flag = r11_model_safety_refusal("GENE", "end_turn", "end_turn")
    assert flag is None
