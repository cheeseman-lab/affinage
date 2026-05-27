from affinage.eval_faithfulness import (
    ABSTRACT_MISSING,
    CONFABULATED,
    FAITHFUL,
    UNCITED,
    UNSUPPORTED,
    aggregate,
    corpus_pmids,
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
            return {"verdict": FAITHFUL, "rationale": "abstract states it"}
        return {"verdict": UNSUPPORTED, "rationale": "not in abstract"}


def test_score_claims_with_judge_and_aggregate():
    nar = "GENE binds substrate X [PMID:111]. GENE cures cancer [PMID:111]."
    results = score_claims(nar, CORPUS, judge=_MockJudge())
    assert results[0]["verdict"] == FAITHFUL
    assert results[1]["verdict"] == UNSUPPORTED
    agg = aggregate(results)
    assert agg["n_cited_judged"] == 2
    assert agg["faithfulness_rate"] == 0.5


def test_aggregate_handles_no_cited_claims():
    agg = aggregate([{"claim": "x", "pmids": [], "verdict": UNCITED}])
    assert agg["faithfulness_rate"] is None
    assert agg["counts"][UNCITED] == 1
