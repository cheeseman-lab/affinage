"""Claim-level faithfulness evaluation.

Measures FAITHFULNESS — does each narrative claim match the abstract it cites,
*as the model actually saw it* — NOT biological correctness. Faithfulness is the
defensible, sample-scalable reliability metric: it catches the failure modes that
matter most (negation-flips, memorization/uncited claims, and overconfidence
beyond the source), all of which are claims unsupported by their cited abstract.
Correctness (is the claim true?) needs a gold standard and is handled separately
by the pairwise Affinage-vs-UniProt judge.

The cited abstracts are read from the per-gene prep cache (`results/.prep/{GENE}
.json` -> `corpus`), i.e. the exact text fed to Stage 1 — so a "faithful" verdict
means the claim is grounded in what the model was given, with no PubMed re-fetch.

The judge is pluggable (see `FaithfulnessJudge`); the production backend is a
Prometheus rubric model, but the deterministic decomposition here is judge-agnostic.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

PREP_DIR = Path("results/.prep")

# Five rubric-aligned verdicts a judge may return for a cited claim (scores 5→1).
SUPPORTED = "supported"         # score 5: fully and precisely supported
LOOSELY = "loosely_supported"   # score 4: minor looseness
PARTIAL = "partial_overreach"   # score 3: gist supported, specifics overstated
UNSUPPORTED = "unsupported"     # score 2: abstract neither states nor implies
CONTRADICTED = "contradicted"   # score 1: abstract states the opposite

# Legacy alias kept for callers that imported FAITHFUL before the 5-point refactor.
FAITHFUL = SUPPORTED

# Verdicts assigned deterministically, before any judge call:
UNCITED = "uncited"  # claim carries no PMID (e.g. the opening synthesis sentence)
CONFABULATED = "confabulated"  # claim cites only PMIDs NEVER shown to the model -> memorization
ABSTRACT_MISSING = "abstract_missing"  # cited PMID was shown but had no parseable abstract (benign)


@dataclass
class Claim:
    text: str
    pmids: list[str] = field(default_factory=list)


def parse_corpus_abstracts(corpus: str) -> dict[str, str]:
    """Parse the `format_corpus()` text the model read into {pmid: abstract}.

    Each paper block looks like:
        [3] Some title (2018) — 42 citations
            Authors: ...
            Source: J Cell Biol | PMID:12345678
            Abstract: <one-line abstract text>
    Blocks are separated by blank lines; a block without a PMID or an abstract
    (e.g. preprints carrying an ID: instead, or papers with no abstract) is skipped.
    """
    out: dict[str, str] = {}
    for block in corpus.split("\n\n"):
        pmid_m = re.search(r"\bPMID:\s*(\d+)", block)
        abs_m = re.search(r"^\s*Abstract:\s*(.+)$", block, re.MULTILINE | re.DOTALL)
        if pmid_m and abs_m:
            out[pmid_m.group(1)] = abs_m.group(1).strip()
    return out


def corpus_pmids(corpus: str) -> set[str]:
    """Every PMID the model was SHOWN — abstract or not (format_corpus prints a
    `PMID:` line for each paper). Used to separate confabulated citations (PMID
    never shown) from abstract-less papers (shown, but no text to score)."""
    return set(re.findall(r"\bPMID:\s*(\d+)", corpus))


def split_claims(narrative: str) -> list[Claim]:
    """Split a narrative into claim units (sentences), each tagged with the PMIDs
    cited within it. Citation groups like "[PMID:111, PMID:222]" are stripped from
    the claim text and recorded as the claim's `pmids`.

    Sentence splitting is intentionally simple (split on '. ' boundaries); the
    narratives are short declarative prose, so this is adequate. A claim with no
    PMID is returned with an empty `pmids` list (a synthesis sentence).
    """
    text = narrative.strip()
    if not text:
        return []
    # Split into sentences while keeping terminal punctuation. Avoid splitting
    # inside a citation bracket by splitting on a period followed by whitespace
    # and a capital letter or end-of-string.
    sentences = re.split(r"(?<=[.])\s+(?=[A-Z(])", text)
    claims: list[Claim] = []
    for s in sentences:
        s = s.strip()
        if not s:
            continue
        pmids = re.findall(r"PMID:\s*(\d+)", s)
        # strip citation brackets and any bare PMID tags from the claim text
        clean = re.sub(r"\[\s*(?:PMID:\s*\d+\s*,?\s*)+\]", "", s)
        clean = re.sub(r"PMID:\s*\d+", "", clean)
        clean = re.sub(r"\[\s*\]", "", clean)
        clean = re.sub(r"\s+([.,;:])", r"\1", clean)  # drop space before punctuation
        clean = re.sub(r"\s{2,}", " ", clean).strip()
        claims.append(Claim(text=clean, pmids=list(dict.fromkeys(pmids))))
    return claims


def _verdict_for_score(score: int) -> str:
    """Map a 1-5 Prometheus rubric score to a five-point verdict label."""
    if score >= 5:
        return SUPPORTED
    if score == 4:
        return LOOSELY
    if score == 3:
        return PARTIAL
    if score == 2:
        return UNSUPPORTED
    return CONTRADICTED


class FaithfulnessJudge(Protocol):
    """A judge scores whether a claim is supported by its cited abstract(s)."""

    def judge(self, claim: str, abstracts: list[str]) -> dict:
        """Return {"verdict": FAITHFUL|UNSUPPORTED|CONTRADICTED, "rationale": str}."""
        ...


def load_corpus(gene: str, prep_dir: Path = PREP_DIR) -> str | None:
    """Load the cached corpus text the model read for `gene`, or None if absent."""
    path = prep_dir / f"{gene.upper()}.json"
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text()).get("corpus")
    except (json.JSONDecodeError, OSError):
        return None


def score_claims(
    narrative: str, corpus: str, judge: FaithfulnessJudge | None = None
) -> list[dict]:
    """Decompose `narrative` and score each claim against the cited abstracts in
    `corpus`. Deterministic verdicts (UNCITED, ABSTRACT_MISSING) are assigned
    without the judge; cited claims with available abstracts are sent to `judge`
    (left as None to do a dry decomposition pass with verdict=None)."""
    abstracts = parse_corpus_abstracts(corpus)
    shown = corpus_pmids(corpus)
    results: list[dict] = []
    for c in split_claims(narrative):
        if not c.pmids:
            results.append({"claim": c.text, "pmids": [], "verdict": UNCITED})
            continue
        cited = [abstracts[p] for p in c.pmids if p in abstracts]
        if cited:
            if judge is None:
                results.append({"claim": c.text, "pmids": c.pmids, "verdict": None})
            else:
                v = judge.judge(c.text, cited)
                results.append({"claim": c.text, "pmids": c.pmids, **v})
        elif any(p in shown for p in c.pmids):
            # cited PMID(s) were shown to the model but carried no parseable
            # abstract — benign, just unjudgeable.
            results.append({"claim": c.text, "pmids": c.pmids, "verdict": ABSTRACT_MISSING})
        else:
            # none of the cited PMIDs were ever in the corpus — memorization.
            results.append({"claim": c.text, "pmids": c.pmids, "verdict": CONFABULATED})
    return results


def aggregate(results: list[dict]) -> dict:
    """Summarize per-claim verdicts.

    `faithfulness_rate` is (supported + loosely_supported) / judged, where
    judged = claims that reached the judge (excludes UNCITED synthesis sentences,
    ABSTRACT_MISSING, and CONFABULATED, which are reported in deterministic counts).

    `headline` is a 5-point score distribution dict keyed by string score
    ("1"–"5"), mapping each Prometheus score bucket to its claim count.
    """
    counts: dict[str, int] = {}
    for r in results:
        v = r.get("verdict")
        counts[str(v)] = counts.get(str(v), 0) + 1

    judged = (
        counts.get(SUPPORTED, 0)
        + counts.get(LOOSELY, 0)
        + counts.get(PARTIAL, 0)
        + counts.get(UNSUPPORTED, 0)
        + counts.get(CONTRADICTED, 0)
    )
    faithful_n = counts.get(SUPPORTED, 0) + counts.get(LOOSELY, 0)
    headline = {
        "5": counts.get(SUPPORTED, 0),
        "4": counts.get(LOOSELY, 0),
        "3": counts.get(PARTIAL, 0),
        "2": counts.get(UNSUPPORTED, 0),
        "1": counts.get(CONTRADICTED, 0),
    }
    return {
        "n_claims": len(results),
        "counts": counts,
        "n_cited_judged": judged,
        "faithfulness_rate": (faithful_n / judged) if judged else None,
        "headline": headline,
    }
