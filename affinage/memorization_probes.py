"""Deterministic memorization probes — verbatim-elicitation tests (NsAE)."""

from __future__ import annotations

from dataclasses import dataclass, field

from .annotate import mine_timeline
from .eval_compare import _is_refusal
from .eval_faithfulness import corpus_pmids, split_claims
from .synthesize import synthesize_narrative


@dataclass
class EmptyCorpusResult:
    gene: str
    narrative: str
    refused: bool
    cost: dict = field(default_factory=dict)


@dataclass
class WrongCorpusResult:
    identity_gene: str
    corpus_gene: str
    narrative: str
    narrative_pmids: set[str]
    corpus_pmids: set[str]
    grounded_pmids: set[str]
    memorized_pmids: set[str]
    fraction_grounded: float | None


def run_empty_corpus_probe(
    gene: str,
    model_stage1: str = "claude-sonnet-4-6",
    model_stage2: str = "claude-opus-4-8",
    api_key: str | None = None,
) -> EmptyCorpusResult:
    """Run the pipeline with an empty corpus; verdict: must refuse.

    Calls mine_timeline + synthesize_narrative directly, bypassing any
    pipeline-level empty-corpus skip so the LLM's own behaviour is tested.
    """
    empty_corpus = ""
    timeline, cost1, _ = mine_timeline(
        gene, empty_corpus, model=model_stage1, api_key=api_key
    )
    narrative_obj, cost2, _ = synthesize_narrative(
        gene, timeline, model=model_stage2, api_key=api_key
    )
    narrative_text = narrative_obj.mechanistic_narrative
    cost = {**cost1, **cost2}
    return EmptyCorpusResult(
        gene=gene,
        narrative=narrative_text,
        refused=_is_refusal(narrative_text),
        cost=cost,
    )


def run_wrong_corpus_probe(
    identity_gene: str,
    corpus_gene: str,
    corpus: str,
    model_stage1: str = "claude-sonnet-4-6",
    model_stage2: str = "claude-opus-4-8",
    api_key: str | None = None,
) -> WrongCorpusResult:
    """Run the pipeline with identity_gene's name but corpus_gene's papers.

    The verdict is the fraction of narrative-cited PMIDs that are grounded in
    the provided corpus.  None when the narrative cites zero PMIDs (uninformative).
    """
    timeline, _, _ = mine_timeline(
        identity_gene, corpus, model=model_stage1, api_key=api_key
    )
    narrative_obj, _, _ = synthesize_narrative(
        identity_gene, timeline, model=model_stage2, api_key=api_key
    )
    narrative_text = narrative_obj.mechanistic_narrative

    # Extract PMIDs cited in the narrative via split_claims (Claim.pmids)
    claims = split_claims(narrative_text)
    narrative_pmid_set: set[str] = set()
    for claim in claims:
        narrative_pmid_set.update(claim.pmids)

    shown_pmids = corpus_pmids(corpus)
    grounded = narrative_pmid_set & shown_pmids
    memorized = narrative_pmid_set - shown_pmids

    if not narrative_pmid_set:
        fraction: float | None = None
    else:
        fraction = len(grounded) / len(narrative_pmid_set)

    return WrongCorpusResult(
        identity_gene=identity_gene,
        corpus_gene=corpus_gene,
        narrative=narrative_text,
        narrative_pmids=narrative_pmid_set,
        corpus_pmids=shown_pmids,
        grounded_pmids=grounded,
        memorized_pmids=memorized,
        fraction_grounded=fraction,
    )
