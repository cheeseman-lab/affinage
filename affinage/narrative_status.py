"""Canonical classification of a Stage-2 narrative outcome.

The single source of truth for "did this gene get a substantive narrative, or
was it a refusal / failure?" — used by the ablation comparison, the cohort
aggregator, and the paper figures so every report counts the same way.

The subtle case this exists to get right: a narrative resting on **zero
discoveries is a refusal by the Stage-2 contract**. ``synthesize.py`` instructs
the model, on an empty timeline, to emit exactly
``REFUSAL_NARRATIVE`` with an empty mechanism profile — it must NOT fabricate.
A strong instruction-follower (e.g. Opus 4.8) emits that canonical stub; a weaker
one may honor the *spirit* but not the *letter*, paraphrasing the refusal into
prose ("X is uncharacterized; no mechanistic characterization has been
reported"). Both are refusals. Counting by narrative length alone mis-buckets the
prose form as "substantive" and inflates a weaker model's coverage. Gating on the
discovery count (and the canonical stub) classifies both forms as refusals, so
the only thing that varies between models on these genes is refusal-FORMAT
adherence, not coverage.
"""

from __future__ import annotations

# Must match the refusal string instructed in affinage/synthesize.py's SYSTEM_PROMPT.
REFUSAL_NARRATIVE = "Insufficient on-target evidence to synthesize a narrative."

# Stage-2 generation/parse failure stubs written by the pipeline (not the model).
FAIL_PREFIXES = ("Stage 2 failed", "Parse failed")

# Narratives at or below this length are refusal/parse-fail sentinels, never real.
SENTINEL_MAX = 65

# Outcome categories.
SUBSTANTIVE = "substantive"
REFUSAL = "refusal"
PARSE_FAIL = "parse_fail"
API_REFUSAL = "api_refusal"


def classify_narrative(
    text: str | None,
    n_discoveries: int | None,
    *,
    stage1_stop: str | None = None,
    stage2_stop: str | None = None,
) -> str:
    """Classify a Stage-2 outcome into one of SUBSTANTIVE / REFUSAL / PARSE_FAIL /
    API_REFUSAL.

    Order matters:
      1. ``api_refusal`` — the API itself returned stop_reason='refusal'.
      2. ``refusal`` — empty timeline (0 discoveries) OR the canonical refusal
         stub. This is the tightened rule: 0 discoveries => refusal regardless of
         prose length, so a paraphrased refusal is not mistaken for coverage.
      3. ``parse_fail`` — had discoveries but no usable narrative (a fail stub or
         a sub-sentinel length): generation/parse failure, not a clean refusal.
      4. ``substantive`` — discoveries present and a real narrative.
    """
    t = (text or "").strip()
    if stage2_stop == "refusal" or stage1_stop == "refusal":
        return API_REFUSAL
    if (n_discoveries or 0) <= 0 or t == REFUSAL_NARRATIVE:
        return REFUSAL
    if len(t) <= SENTINEL_MAX or t.startswith(FAIL_PREFIXES):
        return PARSE_FAIL
    return SUBSTANTIVE


def is_substantive(
    text: str | None,
    n_discoveries: int | None,
    *,
    stage1_stop: str | None = None,
    stage2_stop: str | None = None,
) -> bool:
    """True iff the gene received a substantive (non-refusal, non-failure) narrative."""
    return (
        classify_narrative(text, n_discoveries, stage1_stop=stage1_stop, stage2_stop=stage2_stop)
        == SUBSTANTIVE
    )
