"""Pairwise head-to-head: Affinage narrative vs UniProt function comment.

A Prometheus rubric model judges, per gene, which of two annotations is the more
reliable description of the gene — blind to which source is which, and run in
BOTH orderings (A/B and B/A) so a verdict only counts when it survives swapping
(LLM judges have a well-documented position bias). This is the "is Affinage
better than the curated DB?" head-to-head, with Prometheus as the blind expert.

The judge is pluggable (`PairwiseJudge`); the production backend wraps
prometheus-eval's relative grading on vllm/GPU. The decomposition, blinding,
position-swap, and adjudication here are deterministic and judge-agnostic.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

# The rubric is the validity hinge of this eval. Accuracy-first, style/length-neutral.
PAIRWISE_RUBRIC = """\
Which response is the more reliable functional annotation of the gene — that is,
which more accurately and specifically describes what the protein does and how it
works, without asserting anything unsupported?

Judge on substance, NOT style or length. A shorter answer is not worse; a longer
answer is not better.

Judge MECHANISM ONLY — molecular and cellular function. Do NOT reward or penalize
clinical/disease-association content, prevalence, prognosis, or therapeutic
relevance; that is out of scope for this comparison. If one response spends text
on disease while the other describes mechanism, that does not make it better.

Reward:
  - Factual accuracy: claims that are correct for this specific gene.
  - Mechanistic specificity: named substrates, binding partners, complexes,
    catalytic activities, pathways, and defined cellular roles — over vague
    generalities.
  - Coverage of the gene's PRINCIPAL established function.

Penalize heavily:
  - Any claim that is wrong, or that overreaches beyond what is established (a
    confident-but-unsupported statement is worse than an honest gap).
  - Conflating this gene with a paralog or a different gene of the same name.
  - Vague filler that conveys no mechanism.

TIEBREAKER (apply BEFORE any preference for detail): if both responses are
factually accurate, prefer the one that asserts LESS beyond what is established. A
confident claim that overreaches is a DEFECT, not richness. Do NOT prefer a
response merely because it is longer, names more entities, or reads as more
detailed; extra detail only counts if it is accurate AND mechanistic.

Prefer the response a careful molecular biologist would judge the more accurate
and informative description of THIS gene."""

INSTRUCTION_TMPL = (
    "Below are two functional annotations of the human gene {gene}. "
    "Assess which is the better annotation of what the gene does and how it works."
)

# Verdicts (from Affinage's perspective).
WIN = "win"  # Affinage judged better in both orderings
LOSS = "loss"  # UniProt judged better in both orderings
TIE = "tie"  # orderings disagree (position bias) or judge calls it even


@dataclass
class Pair:
    """One ordering of a head-to-head, blinded to source."""

    instruction: str
    response_a: str
    response_b: str
    affinage_is: str  # "A" or "B" — which slot holds the Affinage text


def build_pairs(gene: str, affinage_text: str, uniprot_text: str) -> tuple[Pair, Pair]:
    """Build the two position-swapped, source-blinded orderings for a gene."""
    instr = INSTRUCTION_TMPL.format(gene=gene)
    return (
        Pair(instr, affinage_text, uniprot_text, affinage_is="A"),
        Pair(instr, uniprot_text, affinage_text, affinage_is="B"),
    )


def adjudicate(pick_ab: str, pick_ba: str, pair_ab: Pair, pair_ba: Pair) -> str:
    """Combine the two orderings into a swap-robust verdict for Affinage.

    `pick_ab`/`pick_ba` are each "A", "B", or "tie" — the slot the judge preferred
    in that ordering. Affinage wins only if it was preferred in BOTH orderings;
    loses only if UniProt was preferred in both; anything else (including a
    position-flip) is a tie.
    """

    def chose_affinage(pick: str, pair: Pair) -> bool | None:
        if pick == "tie":
            return None
        return pick == pair.affinage_is

    a = chose_affinage(pick_ab, pair_ab)
    b = chose_affinage(pick_ba, pair_ba)
    if a is True and b is True:
        return WIN
    if a is False and b is False:
        return LOSS
    return TIE


class PairwiseJudge(Protocol):
    """Returns the preferred slot ("A", "B", or "tie") for one ordering."""

    def grade(self, instruction: str, response_a: str, response_b: str, rubric: str) -> str: ...


def score_gene(gene: str, affinage_text: str, uniprot_text: str, judge: PairwiseJudge) -> dict:
    """Run both orderings through the judge and return the swap-robust verdict."""
    pair_ab, pair_ba = build_pairs(gene, affinage_text, uniprot_text)
    pick_ab = judge.grade(
        pair_ab.instruction, pair_ab.response_a, pair_ab.response_b, PAIRWISE_RUBRIC
    )
    pick_ba = judge.grade(
        pair_ba.instruction, pair_ba.response_a, pair_ba.response_b, PAIRWISE_RUBRIC
    )
    verdict = adjudicate(pick_ab, pick_ba, pair_ab, pair_ba)
    return {"gene": gene, "verdict": verdict, "pick_ab": pick_ab, "pick_ba": pick_ba}


def aggregate(results: list[dict]) -> dict:
    """Win/tie/loss tally + Affinage win rate over decided (non-tie) genes."""
    counts = {WIN: 0, LOSS: 0, TIE: 0}
    for r in results:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    decided = counts[WIN] + counts[LOSS]
    return {
        "n": len(results),
        "counts": counts,
        "affinage_win_rate_over_decided": (counts[WIN] / decided) if decided else None,
    }
