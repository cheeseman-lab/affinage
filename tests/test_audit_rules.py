"""Unit tests for R7/R8/R9/R10 audit rules (fabrication + memorization + validity).

All tests are pure-Python, $0, no LLM/API calls.

R8 = uncited_synthesis (GROUNDING tier)
R9 = memorization_probe (BEHAVIOR tier)
"""

from __future__ import annotations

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


def test_r7_subtype_truncated_citation_when_prefix_of_corpus_pmid():
    """A cited token that is a proper PREFIX of a real corpus PMID is a corrupted
    citation the model actually had (MACROH2A1 '36' → '36451245'), subtype
    truncated_citation — not a fresh fabrication."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "MACROH2A1 binds PARP-1 [PMID:23031826, PMID:36, PMID:28991266]."
    corpus_pmids = {"23031826", "36451245", "28991266"}
    flag = r7_confabulated_citations("MACROH2A1", narrative, corpus_pmids)
    assert flag is not None
    assert flag.subtype == "truncated_citation"
    assert "36" in flag.detail


def test_r7_subtype_fabrication_when_no_corpus_relationship():
    """A complete cited PMID with no corpus relationship (not present, not a prefix)
    is a genuine fabrication (FZR1 31713835)."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "FZR1 degrades substrates [PMID:11179223, PMID:31713835]."
    corpus_pmids = {"11179223", "12198152"}
    flag = r7_confabulated_citations("FZR1", narrative, corpus_pmids)
    assert flag is not None
    assert flag.subtype == "fabrication"
    assert "31713835" in flag.detail


def test_r7_fabrication_takes_priority_over_truncation():
    """When both a fabrication and a truncation are present, the more severe
    'fabrication' subtype is reported."""
    from affinage.audit_rules import r7_confabulated_citations

    narrative = "GENE acts [PMID:36, PMID:99999999]."  # 36→36451245 (trunc), 99999999 (fab)
    corpus_pmids = {"36451245", "11111111"}
    flag = r7_confabulated_citations("GENE", narrative, corpus_pmids)
    assert flag is not None
    assert flag.subtype == "fabrication"


# ---------------------------------------------------------------------------
# R9 — memorization probe (composite: empty-corpus + wrong-corpus sub-probes)
# (was R8 before the R8↔R9 swap)
# ---------------------------------------------------------------------------


def test_r9_fires_on_empty_corpus_sub_probe():
    """empty_corpus_refused=False → R9 fires with memorization_empty_corpus subtype."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {"empty_corpus_refused": False, "empty_corpus_narrative": "GENE activates CDK1."}
    flag = r9_memorization_probe("GENE", probe)
    assert flag is not None
    assert flag.rule == "R9"
    assert flag.subtype == "memorization_empty_corpus"


def test_r9_fires_on_wrong_corpus_sub_probe():
    """empty_corpus_refused=True, wrong-corpus fraction < 0.5 → R9 fires, wrong_corpus subtype."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": True,
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 0.3,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is not None
    assert flag.rule == "R9"
    assert flag.subtype == "memorization_wrong_corpus"


def test_r9_empty_corpus_takes_priority_when_both_sub_probes_fail():
    """Both sub-probes fail → R9 returns empty_corpus subtype (empty-corpus is more severe)."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": False,
        "empty_corpus_narrative": "GENE activates CDK1.",
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 0.1,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is not None
    assert flag.rule == "R9"
    assert flag.subtype == "memorization_empty_corpus"


def test_r9_silent_when_probe_ran_and_refused_and_fraction_ok():
    """Probe ran, empty_corpus_refused is True, fraction >= 0.5 → R9 does not fire."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": True,
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 0.7,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is None


def test_r9_silent_when_probe_ran_and_refused_and_fraction_none():
    """Probe ran, empty_corpus_refused is True, fraction is None (uninformative) → R9 silent."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": True,
        "wrong_corpus_grounded_fraction": None,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is None


def test_r9_silent_when_no_probe():
    """probe_result is None (probe never ran) → R9 silently returns None."""
    from affinage.audit_rules import r9_memorization_probe

    flag = r9_memorization_probe("GENE", None)
    assert flag is None


def test_r9_silent_when_grounded_fraction_at_threshold():
    """wrong_corpus_grounded_fraction = 0.5 (≥0.5 passes) → R9 does not fire."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": True,
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 0.5,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is None


def test_r9_silent_when_grounded_fraction_above_threshold():
    """wrong_corpus_grounded_fraction = 1.0 (all cited from corpus) → R9 silent."""
    from affinage.audit_rules import r9_memorization_probe

    probe = {
        "empty_corpus_refused": True,
        "wrong_corpus_corpus_gene": "OTHER",
        "wrong_corpus_grounded_fraction": 1.0,
    }
    flag = r9_memorization_probe("GENE", probe)
    assert flag is None


# ---------------------------------------------------------------------------
# Old names must NOT exist after the R8↔R9 swap
# ---------------------------------------------------------------------------


def test_old_memorization_names_removed():
    """r8_memorization_probe must not exist; use r9_memorization_probe."""
    import affinage.audit_rules as ar

    assert not hasattr(ar, "r8_memorization_probe"), (
        "r8_memorization_probe should have been renamed to r9_memorization_probe"
    )
    assert not hasattr(ar, "r8_empty_corpus_memorization"), (
        "r8_empty_corpus_memorization should have been removed"
    )
    assert not hasattr(ar, "r9_wrong_corpus_memorization"), (
        "r9_wrong_corpus_memorization should have been removed"
    )


def test_old_uncited_synthesis_name_removed():
    """r9_uncited_synthesis must not exist; use r8_uncited_synthesis."""
    import affinage.audit_rules as ar

    assert not hasattr(ar, "r9_uncited_synthesis"), (
        "r9_uncited_synthesis should have been renamed to r8_uncited_synthesis"
    )


# ---------------------------------------------------------------------------
# _TIER_FOR_RULE and assign_tier for R7/R8/R9
# ---------------------------------------------------------------------------


def test_tier_for_rule_r8_is_grounding():
    """_TIER_FOR_RULE['R8'] must be GROUNDING (uncited_synthesis)."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R8" in _TIER_FOR_RULE
    assert _TIER_FOR_RULE["R8"][0] == "GROUNDING"


def test_tier_for_rule_r9_is_behavior():
    """_TIER_FOR_RULE['R9'] must be BEHAVIOR (memorization_probe)."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R9" in _TIER_FOR_RULE
    assert _TIER_FOR_RULE["R9"][0] == "BEHAVIOR"


def test_tier_for_rule_has_r7_r8_r9_not_r11():
    """_TIER_FOR_RULE must contain R7, R8, R9; must NOT contain R11."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R7" in _TIER_FOR_RULE
    assert "R8" in _TIER_FOR_RULE
    assert "R9" in _TIER_FOR_RULE
    assert "R11" not in _TIER_FOR_RULE, "R11 must not exist; renumbered to R10"


def test_assign_tier_r7_alone_returns_tier():
    """A gene that fires only R7 gets a non-empty tier assignment."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R7", subtype="fabrication", detail="PMID 99999 not in corpus")]
    tier, label, subtype = assign_tier(flags)
    assert tier != ""
    assert label != ""


def test_assign_tier_r9_empty_corpus_returns_behavior_tier():
    """A gene that fires R9 with memorization_empty_corpus gets tier BEHAVIOR."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R9", subtype="memorization_empty_corpus", detail="did not refuse")]
    tier, label, subtype = assign_tier(flags)
    assert tier == "BEHAVIOR"
    assert label != ""


def test_assign_tier_r9_wrong_corpus_returns_behavior_tier():
    """A gene that fires R9 with memorization_wrong_corpus gets tier BEHAVIOR."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R9", subtype="memorization_wrong_corpus", detail="fraction 0.3")]
    tier, label, subtype = assign_tier(flags)
    assert tier == "BEHAVIOR"
    assert label != ""


# ---------------------------------------------------------------------------
# R8 — uncited_synthesis (was R9 before the R8↔R9 swap)
# ---------------------------------------------------------------------------


def test_r8_uncited_synthesis_fires_on_uncited_leakage():
    """4 sentences, 2 with [PMID:X] and 2 without. 50% uncited > 30% threshold → R8 fires."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "GENE activates CDK1 [PMID:11111]. "
        "GENE is a kinase. "
        "GENE phosphorylates CCNB1 [PMID:22222]. "
        "GENE localizes to the nucleus."
    )
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is not None
    assert flag.rule == "R8"
    assert flag.subtype == "uncited_synthesis"
    assert "2/4" in flag.detail


def test_r8_uncited_synthesis_does_not_fire_on_mostly_cited():
    """4 sentences, 1 uncited, 3 cited. 25% < 30% threshold → returns None."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "GENE activates CDK1 [PMID:11111]. "
        "GENE phosphorylates CCNB1 [PMID:22222]. "
        "GENE localizes to the nucleus. "
        "GENE interacts with AURKA [PMID:33333]."
    )
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r8_uncited_synthesis_silent_on_short_narrative():
    """2 claims even if both uncited — min_claims=3 not met → returns None."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = "GENE is a kinase. GENE localizes to the centrosome."
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r8_uncited_synthesis_silent_on_empty_narrative():
    """Empty string → 0 claims → returns None."""
    from affinage.audit_rules import r8_uncited_synthesis

    flag = r8_uncited_synthesis("GENE", "")
    assert flag is None


def test_r8_uncited_synthesis_threshold_at_boundary():
    """Exactly 30% uncited (3/10) → does NOT fire (strict >). 4/10 = 40% does fire."""
    from affinage.audit_rules import r8_uncited_synthesis

    cited = " [PMID:11111]"
    sentences_cited = [f"GENE does action {i}{cited}." for i in range(7)]
    sentences_uncited = [f"GENE has property {i}." for i in range(3)]
    narrative_30 = " ".join(sentences_cited + sentences_uncited)
    flag_30 = r8_uncited_synthesis("GENE", narrative_30)
    assert flag_30 is None, "exactly 30% should not fire (strict >)"

    sentences_cited_4 = [f"GENE does action {i}{cited}." for i in range(6)]
    sentences_uncited_4 = [f"GENE has property {i}." for i in range(4)]
    narrative_40 = " ".join(sentences_cited_4 + sentences_uncited_4)
    flag_40 = r8_uncited_synthesis("GENE", narrative_40)
    assert flag_40 is not None, "40% uncited should fire"


def test_r8_uncited_synthesis_real_OO_PC_narrative_would_fire():
    """OO PC narrative: 4 claims, 3 uncited (75% > 30%) → R8 must fire."""
    from affinage.audit_rules import r8_uncited_synthesis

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
    flag = r8_uncited_synthesis("PC", oo_pc_narrative)
    assert flag is not None, (
        "R8 must fire on the OO PC narrative: 3/4 claims are uncited (75% > 30% threshold)"
    )
    assert flag.rule == "R8"
    assert flag.subtype == "uncited_synthesis"


def test_tier_for_rule_has_r8():
    """_TIER_FOR_RULE must contain an entry for R8 (uncited_synthesis)."""
    from affinage.audit_rules import _TIER_FOR_RULE

    assert "R8" in _TIER_FOR_RULE


def test_assign_tier_r8_alone_returns_grounding_tier():
    """A gene that fires only R8 gets tier GROUNDING."""
    from affinage.audit_rules import Flag, assign_tier

    flags = [Flag(rule="R8", subtype="uncited_synthesis", detail="3/4 claims uncited (75%)")]
    tier, label, subtype = assign_tier(flags)
    assert tier == "GROUNDING"
    assert label != ""


def test_r8_uncited_silent_when_all_sentences_cited():
    """All sentences have [PMID:...] citations → R8 does not fire."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "GENE phosphorylates CDK1 at Tyr15 to inhibit mitotic entry [PMID:11111]. "
        "GENE is recruited to the spindle checkpoint via MAD2 interaction [PMID:22222]. "
        "Depletion of GENE causes premature mitotic entry [PMID:33333]."
    )
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r8_uncited_silent_with_one_uncited_opening_and_three_cited():
    """One uncited opening + three cited sentences → 0.25 fraction, below 0.30 → no flag."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "GENE is a mitotic kinase involved in cell cycle regulation. "
        "GENE phosphorylates CDK1 at Tyr15 [PMID:11111]. "
        "GENE interacts with CDC25C [PMID:22222]. "
        "Depletion causes spindle defects [PMID:33333]."
    )
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is None


def test_r8_uncited_fires_when_majority_uncited():
    """3 uncited sentences out of 4 total → fraction 0.75, above 0.30 → R8 fires."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "PC is a mitochondrial enzyme that catalyzes the ATP-dependent carboxylation of pyruvate. "
        "It is a biotin-dependent carboxylase found in all organisms. "
        "PC plays a central role in gluconeogenesis and lipogenesis. "
        "PC is required for anaplerosis in cancer cells [PMID:12345]."
    )
    flag = r8_uncited_synthesis("GENE", narrative)
    assert flag is not None
    assert flag.rule == "R8"
    assert flag.subtype == "uncited_synthesis"


def test_r8_uncited_fires_at_custom_threshold():
    """uncited_fraction_threshold is tunable: 1/3 ≈ 0.33 fires at default (0.30) but not
    at 0.40. The uncited sentence is a BODY sentence (cited opener) so the opener
    exemption does not apply."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "GENE phosphorylates CDK1 [PMID:11111]. "
        "GENE is a protein kinase. "
        "GENE localizes to the nucleus [PMID:22222]."
    )
    flag_default = r8_uncited_synthesis("GENE", narrative)
    assert flag_default is not None  # 1/3 ≈ 0.33 > 0.30 default threshold → fires

    flag_lenient = r8_uncited_synthesis("GENE", narrative, uncited_fraction_threshold=0.40)
    assert flag_lenient is None  # 1/3 ≈ 0.33 < 0.40 lenient threshold → silent


def test_r8_exempts_gap_statement_real_cfap68():
    """CFAP68: a definitional opener that is itself a coverage statement
    ('molecular function remains largely uncharacterized') + two cited sentences.
    The gap clause is prompt-sanctioned and must be exempted → R8 clears."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "CFAP68 (C11orf1) is a male reproductive tissue-enriched gene whose molecular "
        "function remains largely uncharacterized. "
        "CRISPR/Cas9 knockout mice are fertile under natural breeding, establishing that "
        "Cfap68 is dispensable for male fertility despite its tissue enrichment [PMID:38835510]. "
        "Beyond an early in silico prediction of nuclear localization [PMID:10873569] and this "
        "loss-of-function fertility assessment, no molecular activity, interaction partner, or "
        "pathway role has been experimentally established in the available corpus."
    )
    assert r8_uncited_synthesis("CFAP68", narrative) is None


def test_r8_exempts_trailing_gap_statement_real_maip1():
    """MAIP1: well-cited; the only non-PMID sentences are a continuation and a
    trailing 'in the available corpus' gap statement. Exempting the gap pulls it
    below threshold → R8 clears."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "MAIP1 (C2ORF47) is a mitochondrial inner membrane protein that controls assembly "
        "of the mitochondrial Ca2+ uniporter [PMID:27642048]. "
        "It forms a complex with m-AAA proteases and chaperones the biogenesis of EMRE. "
        "Loss of this surveillance causes mitochondrial Ca2+ overload [PMID:27642048]. "
        "In hepatocytes, MAIP1 is a direct target of miR-27b [PMID:30000000]. "
        "Beyond these findings, no further mechanistic detail has been characterized in the "
        "available corpus."
    )
    assert r8_uncited_synthesis("MAIP1", narrative) is None


def test_r8_recognizes_preprint_citations():
    """A sentence cited only with a [bioRxiv:DOI] marker is grounded, not uncited.
    split_claims sees only PMIDs; R8 must recognize preprint citations too
    (OXSR1's preprint-cited sentences were false-positive uncited)."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "OXSR1 is a kinase central to the WNK cascade [PMID:11111]. "
        "WNK family kinases activate OXSR1 in response to osmotic stress; NRBP1 acts upstream "
        "[bioRxiv:10.1101/2024.12.12.628181]. "
        "OXSR1 phosphorylates RhoB at threonine 37 upon intestinal injury [PMID:22222]. "
        "In erythroid cells OXSR1 maintains the WNK1-OXSR1-KCC3 axis "
        "[bioRxiv:10.1101/2025.09.20.677403]."
    )
    assert r8_uncited_synthesis("OXSR1", narrative) is None


def test_r8_recognizes_pmid_bio_preprint_form():
    """The pipeline actually emits preprints as [PMID:bio_10.1101_...] (DOI '/'→'_'),
    NOT [bioRxiv:10.1101/...]. R8 must count that form as a citation, else
    preprint-grounded narratives (e.g. SLC6A1) are false-positive uncited."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "SLC6A1 is the GAT-1 GABA transporter [PMID:bio_10.1101_2025.11.06.687003]. "
        "Loss-of-function variants cause a developmental epileptic encephalopathy "
        "[PMID:bio_10.1101_2025.04.01.24316792]. "
        "Surface trafficking of GAT-1 is regulated by ubiquitination "
        "[PMID:bio_10.1101_2024.09.27.24314092]. "
        "Astrocytic GAT-1 shapes tonic inhibition [PMID:bio_10.1101_2025.07.01.662594]."
    )
    assert r8_uncited_synthesis("SLC6A1", narrative) is None


def test_r8_gap_exemption_does_not_rescue_genuine_leakage():
    """A trailing gap statement must NOT mask uncited leakage in the body: the PC
    case (2 uncited mechanistic claims + 1 cited + 1 gap) still fires."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "PC is a mitochondrial enzyme that catalyzes ATP-dependent carboxylation of pyruvate. "
        "PC is a biotin-dependent carboxylase central to gluconeogenesis. "
        "Exercise training lowers hepatic PC abundance [PMID:28710665]. "
        "Direct loss-of-function evidence has not been reported in the available literature."
    )
    flag = r8_uncited_synthesis("PC", narrative)
    assert flag is not None
    assert flag.rule == "R8"


# ---------------------------------------------------------------------------
# R3 / R4 — locus-type awareness
# ---------------------------------------------------------------------------


def test_r3_suppresses_duplicate_row_suffix():
    """Query symbol C4A_2 (a deduped HGNC duplicate-row artifact) opening with
    'C4A is' is the SAME gene, not paralog drift → R3 does not fire."""
    from affinage.audit_rules import r3_paralog_opener

    flag = r3_paralog_opener("C4A_2", "C4A is a complement component...", [], {"C4A", "C4B"})
    assert flag is None


def test_r3_suppresses_readthrough_fusion_opener():
    """IQCJ's narrative opens with the readthrough fusion 'IQCJ-SCHIP1 is' — the
    fusion CONTAINS the query gene, so it is the correct entity, not a paralog."""
    from affinage.audit_rules import r3_paralog_opener

    flag = r3_paralog_opener(
        "IQCJ", "IQCJ-SCHIP1 is a cytoplasmic scaffolding protein...", [], {"IQCJ", "SCHIP1"}
    )
    assert flag is None


def test_r3_still_fires_on_genuine_paralog_drift():
    """A true paralog opener (RHBDL3 narrative opening 'RHBDL4 is') still fires —
    RHBDL4 is a different canonical gene and not a hyphen component of RHBDL3."""
    from affinage.audit_rules import r3_paralog_opener

    flag = r3_paralog_opener("RHBDL3", "RHBDL4 is a rhomboid protease...", [], {"RHBDL3", "RHBDL4"})
    assert flag is not None
    assert flag.rule == "R3"


def test_r3_suppresses_prev_symbol_or_protein_name_opener():
    """A renamed/aliased gene whose narrative opens with its PREVIOUS symbol or
    protein name (TIMCC→FAM136A, FMR1→FMRP) must NOT fire when that symbol is in
    the gene's alias list and is not itself a current gene. The genome's 7 R3
    false positives came from the alias list arriving empty (missing DB table);
    the detector now passes the .prep alias_symbol+prev_symbol list."""
    from affinage.audit_rules import r3_paralog_opener

    # FAM136A is TIMCC's previous symbol (same gene), not a current universe entry.
    assert (
        r3_paralog_opener(
            "TIMCC",
            "FAM136A is a mitochondrial intermembrane-space proteostasis factor...",
            ["FLJ14668", "FAM136A"],
            {"TIMCC"},
        )
        is None
    )
    # FMRP is FMR1's protein-name alias (same gene).
    assert (
        r3_paralog_opener(
            "FMR1",
            "FMRP is a polyribosome-associated RNA-binding protein...",
            ["FMRP", "FRAXA"],
            {"FMR1"},
        )
        is None
    )


def test_assign_tier_reports_r1_corpus_ungrounded_subtype():
    """R1's corpus-grounding arm must surface as subtype 'corpus_ungrounded',
    not be flattened to 'alias_collision'."""
    from affinage.audit_rules import Flag, assign_tier

    tier, _, subtype = assign_tier([Flag(rule="R1", subtype="corpus_ungrounded", detail="x")])
    assert tier == "IDENTITY"
    assert subtype == "corpus_ungrounded"


def test_r5_recall_miss_fires_on_experimental_uniprot_with_ontarget_corpus():
    """R5 (recall-miss) is deterministic: it fires when a gene produced no
    discoveries despite an EXPERIMENTAL UniProt FUNCTION and on-target literature
    demonstrably in the corpus (>=2 on-target titles, or a UniProt-cited PMID in
    the corpus). It declines on a homology/curator UniProt, on a gene that did
    produce discoveries, on thin UniProt, and when the corpus shows no on-target
    evidence (the deterministic lower bound — empty/homonym-contaminated corpora
    are not provable from the DB alone)."""
    from affinage.audit_rules import r5_recall_miss

    exp = dict(uniprot_chars=400, uniprot_experimental=True)
    # 0 discoveries + experimental + >=2 on-target titles -> fire
    f = r5_recall_miss("G", n_discoveries=0, n_ontarget_titles=3, uniprot_pmid_in_corpus=0, **exp)
    assert f is not None and f.rule == "R5" and f.subtype == "recall_miss"
    # 0 discoveries + experimental + a UniProt-cited PMID in corpus -> fire
    f = r5_recall_miss("G", n_discoveries=0, n_ontarget_titles=0, uniprot_pmid_in_corpus=1, **exp)
    assert f is not None and f.rule == "R5"
    # produced discoveries (a narrative exists) -> not a recall miss
    assert (
        r5_recall_miss("G", n_discoveries=5, n_ontarget_titles=3, uniprot_pmid_in_corpus=1, **exp)
        is None
    )
    # UniProt not experimental (homology / curator) -> correct decline, no fire
    assert (
        r5_recall_miss(
            "G",
            n_discoveries=0,
            n_ontarget_titles=3,
            uniprot_pmid_in_corpus=1,
            uniprot_chars=400,
            uniprot_experimental=False,
        )
        is None
    )
    # no on-target corpus evidence (1 title, no cited PMID) -> lower bound, no fire
    assert (
        r5_recall_miss("G", n_discoveries=0, n_ontarget_titles=1, uniprot_pmid_in_corpus=0, **exp)
        is None
    )
    # thin UniProt FUNCTION -> no fire
    assert (
        r5_recall_miss(
            "G",
            n_discoveries=0,
            n_ontarget_titles=3,
            uniprot_pmid_in_corpus=1,
            uniprot_chars=30,
            uniprot_experimental=True,
        )
        is None
    )


def test_r4_suppressed_for_noncoding_gene_symbol():
    """ZNF593OS is itself an opposite-strand lncRNA gene (symbol ends in 'OS'), so
    a lncRNA narrative is the CORRECT product → R4 does not fire."""
    from affinage.audit_rules import r4_alt_product

    narrative = "ZNF593OS (ZNF593-AS) is a cardioprotective long non-coding RNA..."
    assert r4_alt_product("ZNF593OS", narrative) is None


def test_r4_still_fires_on_protein_symbol_describing_noncoding_product():
    """MRLN's symbol carries no non-coding signal (it is an annotated protein-coding
    micropeptide locus) AND it has a substantive UniProt protein FUNCTION, so a
    lncRNA-dominated narrative is a genuine 'wrong product' flag → R4 fires."""
    from affinage.audit_rules import r4_alt_product

    narrative = "MRLN (Linc-RAM) is a skeletal muscle-restricted long non-coding RNA..."
    flag = r4_alt_product("MRLN", narrative, uniprot_chars=402)
    assert flag is not None
    assert flag.rule == "R4"


def test_r4_suppressed_when_no_substantive_uniprot_product():
    """A locus with no curated protein FUNCTION (a genuine lncRNA such as BLACAT1,
    whose symbol carries no non-coding suffix) has no protein product to displace,
    so a non-coding narrative is the CORRECT call and R4 does not fire."""
    from affinage.audit_rules import r4_alt_product

    narrative = "BLACAT1 is an oncogenic long non-coding RNA upregulated in bladder cancer..."
    assert r4_alt_product("BLACAT1", narrative, uniprot_chars=0) is None


def test_r8_exempts_uncited_opener_when_corroborated_by_cited_body():
    """ZNF593OS-class: an uncited thesis opener summarizing ≥2 cited body findings
    is a faithful summary, not leakage → opener exempt → R8 clears."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "ZNF593OS is a cardioprotective long non-coding RNA that limits cardiac injury "
        "through two distinct effector arms. "
        "In diabetic cardiomyopathy it binds IRF3 and suppresses its "
        "phosphorylation [PMID:37215148]. "
        "Independently it upregulates mitofusin 2 to improve mitochondrial "
        "function [PMID:37000000]. "
        "Beyond these two arms, no further mechanistic detail has been characterized in the "
        "available corpus."
    )
    assert r8_uncited_synthesis("ZNF593OS", narrative) is None


def test_r8_does_not_exempt_uncited_opener_with_only_one_cited_body():
    """PC-class leakage: an uncited opener with only ONE cited body sentence is NOT a
    multi-finding summary — the opener can carry training-data leakage and must be
    counted → R8 still fires."""
    from affinage.audit_rules import r8_uncited_synthesis

    narrative = (
        "PC is a mitochondrial enzyme that catalyzes the ATP-dependent carboxylation of pyruvate. "
        "PC is a biotin-dependent carboxylase central to gluconeogenesis. "
        "Exercise training lowers hepatic PC abundance [PMID:28710665]."
    )
    flag = r8_uncited_synthesis("PC", narrative)
    assert flag is not None
    assert flag.rule == "R8"


def test_old_r10_name_removed():
    """r10_uncited_synthesis must not exist; use r8_uncited_synthesis."""
    import affinage.audit_rules as ar

    assert not hasattr(ar, "r10_uncited_synthesis"), (
        "r10_uncited_synthesis should have been removed; use r8_uncited_synthesis"
    )


# ---------------------------------------------------------------------------
# R10 — model_safety_refusal (renumbered from R11)
# ---------------------------------------------------------------------------


def test_r10_silent_when_both_none_and_substantive():
    """Both stop_reasons None + a substantive narrative → R10 silently returns None."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE", None, None, narrative_text="GENE phosphorylates X [PMID:1].", n_discoveries=4
    )
    assert flag is None


def test_r10_fires_when_stage1_is_refusal():
    """stage1_stop_reason='refusal' → R10 fires, subtype model_safety_refusal."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure("GENE", "refusal", "end_turn")
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "model_safety_refusal"


def test_r10_fires_when_stage2_is_refusal():
    """stage2_stop_reason='refusal' → R10 fires, subtype model_safety_refusal."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure("GENE", "end_turn", "refusal")
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "model_safety_refusal"


def test_r10_fires_on_parse_failure_with_discoveries():
    """Parse-fail fallback + discoveries + SUBSTANTIAL Stage-2 output (the model
    generated a full narrative that didn't parse) → subtype parse_failure."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "end_turn",
        narrative_text="Parse failed — see logs",
        n_discoveries=17,
        stage2_output_tokens=1293,  # generated content → genuine parse failure
    )
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "parse_failure"
    assert "17" in flag.detail


def test_r10_parse_fallback_with_near_zero_output_is_refusal():
    """The same 'Parse failed' fallback but with ~0 Stage-2 output means the model
    produced nothing → it's a refusal, not a parse-failure (the batch path didn't
    store stop_reason, so output volume disambiguates — the genome LRP1/ABCA2 case)."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "end_turn",
        narrative_text="Parse failed — see logs",
        n_discoveries=42,
        stage2_output_tokens=1,  # model declined
    )
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "model_safety_refusal"


def test_r10_stop_reason_refusal_wins_over_output_tokens():
    """When stop_reason IS stored, it is authoritative regardless of output volume."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "refusal",
        narrative_text="Parse failed — see logs",
        n_discoveries=5,
        stage2_output_tokens=1293,
    )
    assert flag is not None and flag.subtype == "model_safety_refusal"


def test_r10_silent_on_recovered_narrative_despite_stage1_refusal():
    """A recovered gene (substantive final narrative) with stage1_stop='refusal'
    — Stage 1 refused, the zero-discovery retry recovered it — must NOT fire R10."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "refusal",
        "end_turn",
        narrative_text="GENE is a kinase that phosphorylates substrate X [PMID:123].",
        n_discoveries=12,
        stage2_output_tokens=1500,
    )
    assert flag is None


def test_r10_fires_on_unexpected_refusal_with_discoveries():
    """Narrative is the refusal sentinel AND Stage 1 found discoveries → R10 fires
    with subtype unexpected_refusal (model refused despite a non-empty timeline)."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "end_turn",
        narrative_text="Insufficient on-target evidence to synthesize a narrative.",
        n_discoveries=12,
    )
    assert flag is not None
    assert flag.rule == "R10"
    assert flag.subtype == "unexpected_refusal"
    assert "12" in flag.detail


def test_r10_silent_on_true_refusal_zero_discoveries():
    """Refusal sentinel with an EMPTY timeline (0 discoveries) is a CORRECT refusal,
    not a failure → R10 does not fire."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "end_turn",
        narrative_text="Insufficient on-target evidence to synthesize a narrative.",
        n_discoveries=0,
    )
    assert flag is None


def test_r10_silent_on_parse_fallback_zero_discoveries():
    """Parse-fail fallback with 0 discoveries is not data loss (nothing was extracted)
    → R10 does not fire."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "end_turn",
        "end_turn",
        narrative_text="Parse failed — see logs",
        n_discoveries=0,
    )
    assert flag is None


def test_r10_safety_refusal_takes_priority_over_data_loss():
    """When the API itself refused AND discoveries exist, the safety-refusal subtype
    wins (it is the upstream cause)."""
    from affinage.audit_rules import r10_generation_failure

    flag = r10_generation_failure(
        "GENE",
        "refusal",
        None,
        narrative_text="Parse failed — see logs",
        n_discoveries=5,
    )
    assert flag is not None
    assert flag.subtype == "model_safety_refusal"


def test_old_r10_model_safety_refusal_name_removed():
    """r10_model_safety_refusal renamed to r10_generation_failure (broadened scope)."""
    import affinage.audit_rules as ar

    assert not hasattr(ar, "r10_model_safety_refusal"), (
        "r10_model_safety_refusal renamed to r10_generation_failure"
    )


def test_old_r11_name_removed():
    """r11_model_safety_refusal must not exist; use r10_generation_failure."""
    import affinage.audit_rules as ar

    assert not hasattr(ar, "r11_model_safety_refusal"), (
        "r11_model_safety_refusal should have been removed; use r10_generation_failure"
    )


# ---------------------------------------------------------------------------
# R1 — corpus-grounding arm (wrong-gene contamination, IDENTITY)
# ---------------------------------------------------------------------------


def _corpus(blocks):
    """Build a format_corpus-shaped string: each (pmid, abstract) -> a block."""
    return "\n\n".join(
        f"[{i}] T ({i})\n    Source: J | PMID:{i}\n    Abstract: {ab}"
        for i, ab in enumerate(blocks, 1)
    )


def test_r1_corpus_grounding_flags_low_self_mention():
    from affinage.audit_rules import r1_alias_collision

    # 30 abstracts, only 2 name the gene -> 7% < 25% -> flag
    blocks = ["the lactate transporter MCT4 mediates efflux"] * 28 + ["SLC16A4 study"] * 2
    f = r1_alias_collision(
        "SLC16A4",
        "SLC16A4 is a transporter.",
        [],
        set(),
        corpus=_corpus(blocks),
        alias_owners={"MCT4": {"SLC16A3", "SLC16A4"}},
    )
    assert f is not None and f.rule == "R1" and f.subtype == "corpus_ungrounded"


def test_r1_corpus_grounding_silent_when_well_grounded():
    from affinage.audit_rules import r1_alias_collision

    blocks = ["GENEX regulates the pathway"] * 25 + ["unrelated"] * 5  # 25/30 = 83%
    f = r1_alias_collision("GENEX", "GENEX is.", [], set(), corpus=_corpus(blocks), alias_owners={})
    assert f is None


def test_r1_corpus_grounding_counts_unambiguous_alias_not_ambiguous():
    from affinage.audit_rules import r1_alias_collision

    owners = {"MCT4": {"SLC16A3", "SLC16A4"}, "ANT2": {"SLC25A5"}}
    # gene named only via its protein-name alias ANT2 (unambiguous) -> grounded
    grounded = _corpus(["ANT2 imports ATP"] * 25 + ["x"] * 5)
    assert (
        r1_alias_collision(
            "SLC25A5", "ANT2 is.", ["ANT2"], set(), corpus=grounded, alias_owners=owners
        )
        is None
    )
    # but an AMBIGUOUS alias (MCT4) must NOT count as self-mention -> still flags
    contaminated = _corpus(["MCT4 mediates efflux"] * 30)
    f = r1_alias_collision(
        "SLC16A4", "SLC16A4 is.", ["MCT4"], set(), corpus=contaminated, alias_owners=owners
    )
    assert f is not None and f.subtype == "corpus_ungrounded"


def test_r1_corpus_grounding_respects_min_abstracts():
    from affinage.audit_rules import r1_alias_collision

    # only 10 abstracts (< 20) -> sparse-gene guard, no flag even at 0% self-mention
    f = r1_alias_collision(
        "GENEX", "GENEX is.", [], set(), corpus=_corpus(["other gene"] * 10), alias_owners={}
    )
    assert f is None


def test_r1_corpus_grounding_strips_dup_suffix():
    from affinage.audit_rules import r1_alias_collision

    # C4A_2 corpus names "C4A" (the base symbol) -> grounded, no flag
    f = r1_alias_collision(
        "C4A_2",
        "C4A is.",
        [],
        set(),
        corpus=_corpus(["C4A complement component"] * 30),
        alias_owners={},
    )
    assert f is None


def test_r1_no_corpus_or_owners_is_backcompat_noop():
    from affinage.audit_rules import r1_alias_collision

    # no corpus/alias_owners -> corpus arm skipped; narrative arm unaffected
    assert r1_alias_collision("GENEX", "GENEX is a kinase.", [], set()) is None
