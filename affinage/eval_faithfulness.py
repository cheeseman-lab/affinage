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

# Three rubric-aligned verdicts a judge may return for a cited claim (scores 3→1).
# A narrative claim legitimately synthesizes across its cited papers and standard
# gene nomenclature, so the judge scores CONSISTENCY with the cited abstract, not
# verbatim overlap. The defect signal is contradiction (1) and invented specifics
# (2); everything consistent — even when stated more broadly — is supported (3).
SUPPORTED = "supported"  # score 3-5: abstract is consistent with the claim
UNSUPPORTED = "unsupported"  # score 2: a specific invented detail, absent from the abstract
CONTRADICTED = "contradicted"  # score 1: abstract states the opposite (or a different gene/paralog)

# Legacy alias kept for callers that imported FAITHFUL before the rubric refactor.
FAITHFUL = SUPPORTED

# Verdicts assigned deterministically, before any judge call:
UNCITED = "uncited"  # claim carries no PMID (e.g. the opening synthesis sentence)
CONFABULATED = "confabulated"  # claim cites only PMIDs NEVER shown to the model -> memorization
ABSTRACT_MISSING = "abstract_missing"  # cited PMID was shown but had no parseable abstract (benign)
# claim asserts what the literature has NOT shown — not verifiable against an abstract
GAP_STATEMENT = "gap_statement"


@dataclass
class Claim:
    text: str
    pmids: list[str] = field(default_factory=list)


# A gap statement describes what the corpus has NOT established (a teleology.gap
# surfaced into the narrative). It is structurally unscorable against an abstract —
# an abstract cannot affirm a negative — so it is routed out before the judge
# rather than penalized as "unsupported". The patterns are deliberately
# conservative (anchored negative-existence templates, not a bare "un\w+") so
# positive claims containing "unaffected"/"unperturbed" are never caught.
_GAP_RE = re.compile(
    r"(?:has|have|had)\s+not\s+(?:yet\s+)?been\s+\w+"
    r"|not\s+(?:yet\s+)?(?:been\s+)?(?:characteri[sz]ed|identified|established|determined|defined|reported|described|elucidated|known)"
    r"|remains?\s+(?:largely\s+|poorly\s+|currently\s+|to\s+date\s+)?(?:unknown|unclear|uncharacteri[sz]ed|undefined|undetermined|elusive|to\s+be\s+(?:determined|established|defined|elucidated))"
    r"|(?:is|are)\s+(?:largely\s+|poorly\s+|currently\s+|as\s+yet\s+)?(?:unknown|unclear|uncharacteri[sz]ed|undefined|undetermined)"
    r"|no\s+(?:known\s+|identified\s+|established\s+|reported\s+|specific\s+|direct\s+)?(?:substrate|binding\s+partner|interactor|structure|structural\s+\w+|mechanism|enzymatic\s+\w+|catalytic\s+\w+|downstream|cellular\s+function|molecular\s+function|ligand)s?\s+(?:has|have|is|are|been|identified|established|characteri[sz]ed|reported|known)"
    # general "no <comma-separated nouns> ... has/have been <established/identified/...>"
    # (catches enumerated gap statements:
    # "no activity, localization, or pathway ... has been established")
    r"|no\s+[\w\s,/()-]{3,90}?\s+(?:has|have)\s+been\s+(?:established|identified|characteri[sz]ed|reported|determined|described|defined|elucidated|documented)"
    r"|uncharacteri[sz]ed\s+in\s+the\s+(?:available\s+)?(?:corpus|literature)"
    r"|(?:its|the)\s+(?:molecular|cellular|biochemical|precise|exact|specific)?\s*function\s+(?:remains?|is)\s+(?:largely\s+)?(?:unknown|unclear|uncharacteri[sz]ed|undefined)",
    re.IGNORECASE,
)


def is_gap_statement(text: str) -> bool:
    """True if a claim asserts an absence-of-evidence (a teleology gap), which an
    abstract cannot confirm or deny and so must not be sent to the judge."""
    return bool(_GAP_RE.search(text))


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
    """Map a 1-5 Prometheus rubric score to a three-anchor verdict label.

    Prometheus emits on its native 1-5 head, but the rubric collapses 3-5 to a
    single SUPPORTED meaning (consistent with the abstract, stated narrowly →
    precisely). Only 2 (invented specific) and 1 (contradiction) are defects.
    """
    if score >= 3:
        return SUPPORTED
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


def load_aliases(gene: str, prep_dir: Path = PREP_DIR) -> list[str]:
    """Load the gene's HGNC alias and previous symbols from the prep cache.

    The judge is blind to gene synonyms — it reads a paper indexed under an alias
    (e.g.\\ MEIOK21 for BRME1) as being about a different gene and wrongly scores
    the claim unsupported. Surfacing these aliases in the judge instruction fixes
    that failure mode. Returns a de-duplicated list excluding the canonical symbol.
    """
    path = prep_dir / f"{gene.upper()}.json"
    if not path.exists():
        return []
    try:
        pf = json.loads(path.read_text()).get("prefetch_data", {}) or {}
        hgnc = pf.get("hgnc", {}) or {}
    except (json.JSONDecodeError, OSError):
        return []
    out: list[str] = []
    for key in ("alias_symbol", "prev_symbol"):
        v = hgnc.get(key) or []
        out.extend(v if isinstance(v, list) else [v])
    seen, uniq = set(), []
    for a in out:
        a = (a or "").strip()
        if a and a.upper() != gene.upper() and a.upper() not in seen:
            seen.add(a.upper())
            uniq.append(a)
    return uniq


def score_claims(narrative: str, corpus: str, judge: FaithfulnessJudge | None = None) -> list[dict]:
    """Decompose `narrative` and score each claim against the cited abstracts in
    `corpus`. Deterministic verdicts (UNCITED, ABSTRACT_MISSING) are assigned
    without the judge; cited claims with available abstracts are sent to `judge`
    (left as None to do a dry decomposition pass with verdict=None)."""
    abstracts = parse_corpus_abstracts(corpus)
    shown = corpus_pmids(corpus)
    results: list[dict] = []
    for c in split_claims(narrative):
        if is_gap_statement(c.text):
            results.append({"claim": c.text, "pmids": c.pmids, "verdict": GAP_STATEMENT})
            continue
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

    `faithfulness_rate` is supported / judged, where judged = claims that reached
    the judge (excludes UNCITED synthesis sentences, GAP_STATEMENT, ABSTRACT_MISSING,
    and CONFABULATED, which are reported in deterministic counts). `defect_rate` is
    (unsupported + contradicted) / judged — the real correctness signal.
    """
    counts: dict[str, int] = {}
    for r in results:
        v = r.get("verdict")
        counts[str(v)] = counts.get(str(v), 0) + 1

    judged = counts.get(SUPPORTED, 0) + counts.get(UNSUPPORTED, 0) + counts.get(CONTRADICTED, 0)
    supported_n = counts.get(SUPPORTED, 0)
    defect_n = counts.get(UNSUPPORTED, 0) + counts.get(CONTRADICTED, 0)
    return {
        "n_claims": len(results),
        "counts": counts,
        "n_cited_judged": judged,
        "faithfulness_rate": (supported_n / judged) if judged else None,
        "defect_rate": (defect_n / judged) if judged else None,
    }
