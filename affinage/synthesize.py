"""Stage 2: Opus synthesizes Timeline + prefetch → Narrative (open_model + teleology)."""

from __future__ import annotations

import json
import logging
import os
import re
import time

import anthropic

from .schemas import Narrative, Timeline

logger = logging.getLogger(__name__)

OPUS_MODEL = "claude-opus-4-6"
OPUS_PRICING = {"input": 15.0, "output": 75.0}

SYSTEM_PROMPT = """\
You are a molecular biology reviewer synthesizing a mechanistic narrative for a gene.

You will receive:
  1. A discovery timeline (already filtered to direct experimental evidence).
  2. Pre-fetched database context (UniProt, DepMap, OpenCell, HPA, OMIM).

Produce two outputs.

--- OUTPUT 1: open_model ---
2–3 sentences stating what is mechanistically established RIGHT NOW.
Tone model: a reference-database function comment — factual, declarative, no doubt.

Rules:
- Every claim must cite the PMID(s) that establish it inline, e.g. "[PMID:12345678]".
- Frame as: "this is what it does and this is how we know." State what IS established,
  grounded in the strongest available evidence.
- Include mechanistic findings from the timeline broadly: molecular detail, regulatory
  logic, binding partners, post-translational modifications, and cellular-process
  context. Any discovery backed by direct experimental evidence is eligible —
  Low-confidence findings are fine to include as long as you state them declaratively.
- The filter is on LANGUAGE, not on claim inclusion. State claims as facts with a
  PMID citation; the citation itself communicates the source. Never add epistemic
  hedges around a claim you are making. Uncertainty, gaps, and limitations belong
  in teleology.gaps, never in open_model.
- EXCLUDE only: findings clearly contradicted by a later study in the timeline, or
  findings where the timeline itself flags an unresolved direct contradiction.
- BANNED language in open_model — do not use any phrase that expresses doubt about a
  claim you are making, including: "though X awaits confirmation", "remains to be
  confirmed", "requires further study", "is controversial", "has not been independently
  replicated", "may/might/could", "suggested to", "proposed to", "reportedly",
  "preliminary evidence", "some studies suggest". If you are tempted to write a
  qualifier like this, delete the claim instead.
- Include cellular processes and functional roles, not just molecular interactions.
- If the mechanism is largely uncharacterized, say so directly and briefly — one
  factual sentence, no speculation about what it might do.
- Do NOT pad with associations, clinical significance, or expression patterns.
- Do NOT restate metadata already shown elsewhere (protein size, kDa, localization,
  DepMap essentiality, interactor lists). Focus on mechanistic insight from the
  discovery timeline, not facts the reader can see in the database strip.
- Tone: authoritative, concise, like a textbook or reference-database function
  comment written by someone who knows the field. No hedging, no epistemic commentary.

--- OUTPUT 2: teleology ---
A causally-ordered story of how mechanistic understanding was built.

Each step = a moment when a specific mechanistic question was answered or partially answered.
Frame each claim as: what was unknown → what the experiment showed → what this established.

For each step:
  - claim: what mechanistic question this answered and why it mattered (one sentence).
    Do NOT just restate the finding — frame the advance.
  - evidence: the method and system in one clause
  - pmids: REQUIRED for every step that has a year. Carry directly from the timeline discoveries.
    Only the final open-question step (year=null) may have an empty pmids list.
  - confidence: carry from the timeline (High / Medium / Low)
  - gaps: 1–3 things this finding does NOT settle. Be concrete.
    For Low-confidence steps, the first gap must state the specific limitation
    (e.g. "awaits reconstitution", "not independently confirmed", "single Co-IP
    without reciprocal validation"). Do NOT editorialize about whether findings
    "should be treated as established" — just state the gap concretely.

PREPRINT HANDLING:
- If the timeline contains >=8 High or Medium confidence discoveries from
  peer-reviewed journals, do NOT cite preprints in open_model. Preprints may
  appear in teleology with "(preprint)" noted in the evidence field.
- For poorly characterized genes (<4 discoveries total), preprints are acceptable
  sources for open_model.

If there are >10 discoveries, consolidate related findings into fewer teleology steps.
Group findings that address the same mechanistic question.

Order chronologically. If a major question remains open, add a final step with
year=null stating what is still unknown.

Cross-reference the prefetch data:
- DepMap: if essential but mechanism unclear, note in gaps
- OpenCell: if an interactor is absent from the timeline, flag in gaps
- OMIM: if a disease variant implicates a domain, note in gaps

Return a single JSON object:
{
  "open_model": str,
  "teleology": [
    {
      "year": int | null,
      "claim": str,
      "evidence": str,
      "pmids": [str],
      "confidence": "High" | "Medium" | "Low",
      "gaps": [str]
    }
  ]
}
"""


def _extract_balanced_json(text: str) -> str | None:
    """Extract the first balanced {...} object from text."""
    start = text.find("{")
    if start == -1:
        return None
    depth = 0
    in_string = False
    escape_next = False
    for i, c in enumerate(text[start:], start):
        if escape_next:
            escape_next = False
            continue
        if c == "\\" and in_string:
            escape_next = True
            continue
        if c == '"':
            in_string = not in_string
            continue
        if in_string:
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return text[start : i + 1]
    return None


def _parse_narrative(raw_text: str, gene: str) -> Narrative:
    """Extract Narrative from raw Opus output."""
    fence = re.search(r"```(?:json)?\s*\n(.*?)\n```", raw_text, re.DOTALL)
    if fence:
        try:
            return Narrative(**json.loads(fence.group(1).strip()))
        except Exception as e:
            logger.debug(f"Fence parse failed for {gene}: {e}")

    candidate = _extract_balanced_json(raw_text)
    if candidate:
        try:
            return Narrative(**json.loads(candidate))
        except Exception as e:
            logger.debug(f"Balanced parse failed for {gene}: {e}")

    for match in re.finditer(r"\{", raw_text):
        try:
            return Narrative(**json.loads(raw_text[match.start():]))
        except Exception:
            continue

    logger.warning(f"Narrative parse failed for {gene} — using fallback")
    return Narrative(open_model="Parse failed — see logs", teleology=[])


def synthesize_narrative(
    gene: str,
    timeline: Timeline,
    prefetch_data: dict,
    model: str = OPUS_MODEL,
    max_tokens: int = 8000,
    api_key: str | None = None,
) -> tuple[Narrative, dict]:
    """Stage 2: Timeline + prefetch → Narrative + cost dict."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    timeline_json = timeline.model_dump_json(indent=2)
    prefetch_summary = json.dumps(prefetch_data, indent=2)

    user_prompt = (
        f"Gene: {gene}\n\n"
        f"DISCOVERY TIMELINE:\n{timeline_json}\n\n"
        f"DATABASE CONTEXT:\n{prefetch_summary}\n\n"
        f"Produce the open_model and teleology. Return JSON only."
    )

    t0 = time.time()
    for attempt in range(3):
        try:
            response = client.messages.create(
                model=model,
                max_tokens=max_tokens,
                system=SYSTEM_PROMPT,
                messages=[{"role": "user", "content": user_prompt}],
            )
            break
        except Exception as e:
            msg = str(e).lower()
            retryable = any(kw in msg for kw in ("timed out", "504", "502", "503", "500", "connection"))
            if attempt < 2 and retryable:
                wait = 30 * (attempt + 1)
                logger.warning(f"Opus error (attempt {attempt+1}), retrying in {wait}s: {e}")
                time.sleep(wait)
            else:
                raise
    elapsed = time.time() - t0

    raw_text = "".join(b.text for b in response.content if hasattr(b, "text"))

    cost_usd = (
        response.usage.input_tokens * OPUS_PRICING["input"]
        + response.usage.output_tokens * OPUS_PRICING["output"]
    ) / 1_000_000

    logger.info(
        f"Stage 2 done in {elapsed:.1f}s — model: {model}, "
        f"input: {response.usage.input_tokens:,}, output: {response.usage.output_tokens:,}"
    )

    narrative = _parse_narrative(raw_text, gene)

    cost = {
        "opus_model": model,
        "opus_input_tokens": response.usage.input_tokens,
        "opus_output_tokens": response.usage.output_tokens,
        "opus_usd": round(cost_usd, 4),
        "opus_elapsed_seconds": round(elapsed, 1),
    }

    return narrative, cost, raw_text
