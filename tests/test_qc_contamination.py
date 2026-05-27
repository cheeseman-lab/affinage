from affinage.qc_rules import contamination_signal


def test_disjoint_corpus_flags_contamination():
    sig = contamination_signal(corpus_pmids={"x", "y", "z"}, g2p_pmids={"a", "b", "c", "d", "e"})
    assert sig["g2p_overlap"] == 0.0
    assert sig["disjoint"] is True


def test_overlapping_corpus_is_clean():
    sig = contamination_signal(
        corpus_pmids={"a", "b", "x"}, g2p_pmids={"a", "b", "c", "d", "e"}
    )
    assert sig["g2p_overlap"] > 0.05
    assert sig["disjoint"] is False


def test_insufficient_g2p_never_flags():
    # Fewer than R3_MIN_G2P curated PMIDs -> no signal (avoids false alarms).
    sig = contamination_signal(corpus_pmids={"x"}, g2p_pmids={"a", "b"})
    assert sig["disjoint"] is False
    assert sig["g2p_overlap"] is None  # sentinel, not 1.0 (don't corrupt aggregation)


def test_empty_corpus_is_not_flagged():
    # Zero retrieved papers must NOT be called contaminated (mirrors R3's skip).
    sig = contamination_signal(corpus_pmids=set(), g2p_pmids={"a", "b", "c", "d", "e"})
    assert sig["disjoint"] is False
    assert sig["g2p_overlap"] is None
