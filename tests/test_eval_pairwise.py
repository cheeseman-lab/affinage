from affinage.eval_pairwise import (
    LOSS,
    TIE,
    WIN,
    adjudicate,
    aggregate,
    build_pairs,
    score_gene,
)


def test_build_pairs_blinds_and_swaps():
    ab, ba = build_pairs("BRCA1", "AFFINAGE_TEXT", "UNIPROT_TEXT")
    # ordering 1: Affinage in slot A; ordering 2: Affinage in slot B
    assert ab.response_a == "AFFINAGE_TEXT" and ab.affinage_is == "A"
    assert ba.response_b == "AFFINAGE_TEXT" and ba.affinage_is == "B"
    # nothing in the instruction or text reveals which source is which
    assert "Affinage" not in ab.instruction and "UniProt" not in ab.instruction
    assert "BRCA1" in ab.instruction


def test_adjudicate_win_requires_both_orderings():
    ab, ba = build_pairs("G", "AFF", "UNI")
    # judge picks Affinage's slot in both orderings -> WIN
    assert adjudicate("A", "B", ab, ba) == WIN
    # judge picks UniProt's slot in both -> LOSS
    assert adjudicate("B", "A", ab, ba) == LOSS


def test_adjudicate_position_flip_is_tie():
    ab, ba = build_pairs("G", "AFF", "UNI")
    # judge picks slot A in BOTH orderings = position bias (chose Affinage then
    # UniProt) -> must be a TIE, not a win
    assert adjudicate("A", "A", ab, ba) == TIE
    # explicit ties anywhere -> TIE
    assert adjudicate("tie", "B", ab, ba) == TIE
    assert adjudicate("A", "tie", ab, ba) == TIE


class _FixedJudge:
    """Always prefers the slot holding the given text (no position bias)."""

    def __init__(self, prefer: str):
        self.prefer = prefer

    def grade(self, instruction, response_a, response_b, rubric):
        return "A" if response_a == self.prefer else "B"


def test_score_gene_win_when_affinage_consistently_preferred():
    r = score_gene("G", "AFF", "UNI", _FixedJudge(prefer="AFF"))
    assert r["verdict"] == WIN
    r2 = score_gene("G", "AFF", "UNI", _FixedJudge(prefer="UNI"))
    assert r2["verdict"] == LOSS


def test_aggregate_win_rate_over_decided():
    results = [
        {"gene": "a", "verdict": WIN},
        {"gene": "b", "verdict": WIN},
        {"gene": "c", "verdict": LOSS},
        {"gene": "d", "verdict": TIE},
    ]
    agg = aggregate(results)
    assert agg["counts"] == {WIN: 2, LOSS: 1, TIE: 1}
    assert agg["affinage_win_rate_over_decided"] == 2 / 3  # ties excluded from denominator
