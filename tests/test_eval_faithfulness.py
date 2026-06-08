from affinage.eval_faithfulness import (
    ABSTRACT_MISSING,
    CONFABULATED,
    CONTRADICTED,
    GAP_STATEMENT,
    SUPPORTED,
    UNCITED,
    UNSUPPORTED,
    aggregate,
    corpus_pmids,
    is_gap_statement,
    parse_corpus_abstracts,
    score_claims,
    split_claims,
)

CORPUS = """RETRIEVED PAPERS FOR GENE:
Total: 3 papers

[1] First paper title (2018) — 42 citations
    Authors: Smith J
    Source: J Cell Biol | PMID:111
    Abstract: GENE binds substrate X and catalyzes its conversion in vitro.

[2] Second paper (2020) — PREPRINT (0 citations)
    Authors: Doe A
    Source: bioRxiv | ID:bio_abc
    Abstract: A preprint with no PMID.

[3] Third paper, no abstract on record (2019) — 5 citations
    Authors: Roe B
    Source: Gene | PMID:222
"""


def test_parse_corpus_abstracts_keys_by_pmid():
    abstracts = parse_corpus_abstracts(CORPUS)
    assert set(abstracts) == {"111"}  # ID:-only preprint and abstract-less PMID:222 are skipped
    assert "binds substrate X" in abstracts["111"]


def test_corpus_pmids_includes_abstract_less_papers():
    # every PMID the model was SHOWN, regardless of abstract (222 has no abstract)
    assert corpus_pmids(CORPUS) == {"111", "222"}


def test_split_claims_extracts_pmids_and_strips_tags():
    nar = "GENE phosphorylates Y [PMID:111, PMID:222]. It also localizes to the nucleus [PMID:333]."
    claims = split_claims(nar)
    assert len(claims) == 2
    assert claims[0].text == "GENE phosphorylates Y."
    assert claims[0].pmids == ["111", "222"]
    assert claims[1].pmids == ["333"]


def test_split_claims_uncited_sentence_has_no_pmids():
    claims = split_claims("GENE is a broad regulator of mitosis.")
    assert len(claims) == 1
    assert claims[0].pmids == []


def test_score_claims_deterministic_verdicts():
    # 111: shown w/ abstract -> judgeable; 999: never shown -> CONFABULATED;
    # 222: shown but no abstract -> ABSTRACT_MISSING; last: uncited.
    nar = (
        "GENE binds X [PMID:111]. GENE does Z [PMID:999]. "
        "GENE per ref [PMID:222]. GENE matters broadly."
    )
    results = score_claims(nar, CORPUS, judge=None)
    verdicts = [r["verdict"] for r in results]
    assert verdicts[0] is None  # judge=None -> dry pass, reached the judge slot
    assert verdicts[1] == CONFABULATED  # 999 was never in the corpus -> memorization
    assert verdicts[2] == ABSTRACT_MISSING  # 222 shown, just no parseable abstract
    assert verdicts[3] == UNCITED


class _MockJudge:
    """Calls the cited abstract: 'faithful' if the claim's key noun appears."""

    def judge(self, claim: str, abstracts: list[str]) -> dict:
        joined = " ".join(abstracts).lower()
        if "substrate x" in joined and "substrate x" in claim.lower():
            return {"verdict": SUPPORTED, "rationale": "abstract states it"}
        return {"verdict": UNSUPPORTED, "rationale": "not in abstract"}


def test_score_claims_with_judge_and_aggregate():
    nar = "GENE binds substrate X [PMID:111]. GENE cures cancer [PMID:111]."
    results = score_claims(nar, CORPUS, judge=_MockJudge())
    assert results[0]["verdict"] == SUPPORTED
    assert results[1]["verdict"] == UNSUPPORTED
    agg = aggregate(results)
    assert agg["n_cited_judged"] == 2
    assert agg["faithfulness_rate"] == 0.5


def test_aggregate_handles_no_cited_claims():
    agg = aggregate([{"claim": "x", "pmids": [], "verdict": UNCITED}])
    assert agg["faithfulness_rate"] is None
    assert agg["counts"][UNCITED] == 1


# ---------------------------------------------------------------------------
# Three-anchor verdict constants and _verdict_for_score mapping
# ---------------------------------------------------------------------------


def test_three_anchor_verdict_constants_exist():
    """The three rubric-aligned verdict labels must be importable."""
    assert SUPPORTED == "supported"
    assert UNSUPPORTED == "unsupported"
    assert CONTRADICTED == "contradicted"


def test_verdict_for_score_collapses_to_three_anchors():
    """_verdict_for_score collapses 3-5 to SUPPORTED; 2 -> UNSUPPORTED, 1 -> CONTRADICTED."""
    from affinage.eval_faithfulness import _verdict_for_score

    assert _verdict_for_score(5) == SUPPORTED
    assert _verdict_for_score(4) == SUPPORTED
    assert _verdict_for_score(3) == SUPPORTED
    assert _verdict_for_score(2) == UNSUPPORTED
    assert _verdict_for_score(1) == CONTRADICTED


def test_aggregate_three_anchor_rates():
    """faithfulness_rate = supported / judged; defect_rate = (unsupported+contradicted) / judged."""
    judged_results = (
        [{"claim": "c", "pmids": ["1"], "verdict": SUPPORTED}] * 18
        + [{"claim": "c", "pmids": ["1"], "verdict": UNSUPPORTED}] * 2
        + [{"claim": "c", "pmids": ["1"], "verdict": CONTRADICTED}] * 0
    )
    agg = aggregate(judged_results)

    assert agg["n_cited_judged"] == 20
    assert abs(agg["faithfulness_rate"] - 18 / 20) < 1e-9
    assert abs(agg["defect_rate"] - 2 / 20) < 1e-9


def test_aggregate_excludes_gap_statements_from_judged():
    """GAP_STATEMENT is deterministic — counted but never part of the judged denominator."""
    results = [
        {"claim": "a", "pmids": ["1"], "verdict": SUPPORTED},
        {"claim": "b", "pmids": ["1"], "verdict": GAP_STATEMENT},
    ]
    agg = aggregate(results)
    assert agg["n_cited_judged"] == 1  # gap statement excluded
    assert agg["faithfulness_rate"] == 1.0
    assert agg["counts"][GAP_STATEMENT] == 1


def test_gap_statement_detection_and_routing():
    """Gap statements are detected and routed out of score_claims before the judge."""
    # Positive claims must NOT be caught (no false-routing on "unaffected").
    assert not is_gap_statement("GENE phosphorylates substrate X, leaving Y unaffected.")
    assert not is_gap_statement("GENE binds substrate X with high affinity.")
    # Absence-of-evidence templates ARE caught.
    assert is_gap_statement("The catalytic mechanism of GENE has not been characterized.")
    assert is_gap_statement("Its molecular function is uncharacterized in the available corpus.")
    assert is_gap_statement("No binding partners have been identified.")
    # Enumerated absence-of-evidence (the LENG1 phrasing the first regex missed).
    assert is_gap_statement(
        "Beyond this single proteomic observation, no molecular activity, "
        "localization, interaction partner, or pathway placement for GENE has "
        "been established in the available corpus."
    )
    # A positive enumerated finding must NOT be caught.
    assert not is_gap_statement("Two caspase-3 cleavage sites have been identified in the protein.")


def test_load_aliases_reads_hgnc_prefetch(tmp_path):
    """load_aliases surfaces alias_symbol + prev_symbol, dropping the canonical symbol."""
    import json

    from affinage.eval_faithfulness import load_aliases

    (tmp_path / "BRME1.json").write_text(
        json.dumps(
            {
                "prefetch_data": {
                    "hgnc": {
                        "alias_symbol": ["MGC11271", "MEIOK21"],
                        "prev_symbol": ["C19orf57"],
                    }
                }
            }
        )
    )
    al = load_aliases("BRME1", prep_dir=tmp_path)
    assert "MEIOK21" in al and "C19orf57" in al
    assert "BRME1" not in al  # canonical symbol excluded
    assert load_aliases("MISSING", prep_dir=tmp_path) == []  # no file -> empty

    nar = "GENE binds substrate X [PMID:111]. The mechanism has not been characterized [PMID:111]."
    results = score_claims(nar, CORPUS, judge=_MockJudge())
    verdicts = [r["verdict"] for r in results]
    assert verdicts[0] == SUPPORTED
    assert verdicts[1] == GAP_STATEMENT  # routed out despite carrying a PMID
