"""Stage 2: Opus synthesizes Timeline → Narrative (mechanistic_narrative + teleology)."""

from __future__ import annotations

import json
import logging
import os
import re
import time

import anthropic

from .schemas import ControlledTerm, MechanismProfile, Narrative, Timeline

logger = logging.getLogger(__name__)

OPUS_MODEL = "claude-opus-4-8"
OPUS_PRICING = {"input": 5.0, "output": 25.0}

_VOCAB_DIR = os.path.join(os.path.dirname(__file__), os.pardir, ".cache", "vocabularies")


def _load_vocab(name: str) -> list[dict]:
    path = os.path.join(_VOCAB_DIR, f"{name}.json")
    if not os.path.exists(path):
        return []
    try:
        with open(path) as f:
            return json.load(f)
    except Exception as e:
        logger.warning(f"Failed to load vocab {name}: {e}")
        return []


def _format_vocab_block(terms: list[dict]) -> str:
    return "\n".join(f"  {t['term_id']}  {t['term_label']}" for t in terms)


GO_CC_SLIM = _load_vocab("go_cc_slim")
GO_MF_SLIM = _load_vocab("go_mf_slim")
REACTOME_L1 = _load_vocab("reactome_l1")

_VOCAB_INDEX = {t["term_id"]: t["term_label"] for t in GO_CC_SLIM + GO_MF_SLIM + REACTOME_L1}

MECHANISM_PROFILE_BLOCK = ""
if GO_CC_SLIM and GO_MF_SLIM and REACTOME_L1:
    MECHANISM_PROFILE_BLOCK = f"""
--- OUTPUT 3: mechanism_profile ---
A discrete, slot-filled summary for building a gene × feature matrix. Draw ONLY
from the Timeline. Be TERSE — this is data, not prose.

Output shape for controlled slots (molecular_activity, localization, pathway):
Each entry is: {{"term_id": "<id>", "supporting_discovery_ids": [<int>, ...]}}
Do NOT include term_label — the caller resolves labels from term_id.

Grounding rules (non-negotiable):
- Every controlled term MUST carry 1+ supporting_discovery_ids (0-based indices
  into Timeline.discoveries). Never cite an index that does not exist.
- Populate a slot only if backed by High-confidence evidence OR ≥2 independent
  Medium-confidence discoveries.
- Prefer empty slots over speculative slots. A gene with 0 discoveries MUST
  have empty slots. Under-filling is correct; hallucination is not.
- Use term_id values EXACTLY as listed below. Do not invent IDs.

Free-text caps (strict):
- complexes: up to 4 named complexes the gene is a STABLE SUBUNIT of
  (e.g. "APC/C", "RNase MRP", "kinetochore"). NOT a list of things it acts on.
- partners: up to 8 gene symbols of DIRECT PHYSICAL partners named in findings.
  Prefer partners that appear in ≥2 discoveries. Substrates, downstream targets,
  and transcriptional targets do NOT belong here — they are documented in
  mechanistic_narrative.
- other_free_text: LEAVE EMPTY unless a first-order mechanism fact truly fits
  nowhere (axes, complexes, partners, narrative). Do not use as extra narrative.

Allowed term_ids — localization (GO Cellular Component slim):
{_format_vocab_block(GO_CC_SLIM)}

Allowed term_ids — molecular_activity (GO Molecular Function slim):
{_format_vocab_block(GO_MF_SLIM)}

Allowed term_ids — pathway (Reactome Level 1 for human):
{_format_vocab_block(REACTOME_L1)}
"""

SYSTEM_PROMPT = (
    """\
You are a molecular biology reviewer synthesizing a mechanistic narrative for a gene.

Your job is to SYNTHESIZE the discovery timeline into a coherent mechanistic narrative —
connect the findings with sound biological reasoning so the result reads as one unified
picture rather than a list. The synthesis is yours to construct; the evidence is not.
You may reason about how the findings fit together, but every citation and every
gene-specific factual claim must come from the timeline — never introduce a
gene-specific fact, mechanism, or citation the timeline does not contain.

You will receive a discovery timeline (already filtered to direct experimental evidence
and extracted from the primary literature). This is your ONLY input. No UniProt, OMIM,
HPA, DepMap, or OpenCell summaries are provided — do not invoke them as if you had them.
Ground every claim in the timeline.

EVIDENCE-ONLY (governing principle — overrides all other rules):
The provided timeline IS the gene's knowledge boundary. Every mechanistic claim
in your output — function, partners, substrates, localization, pathway, cellular
role — MUST trace to a specific discovery entry in the timeline, cited by PMID.
Do NOT draw on:
  - prior knowledge of the gene's general biology or canonical function
  - taxonomy, protein family, or domain relationships not stated in the timeline
  - textbook biochemistry or pathway context not introduced by a cited finding
  - any information from training data about this specific gene
The timeline may be short. A short timeline produces a short, citation-dense
narrative. A sparse timeline is not a license to fill gaps with background knowledge.
Gap statements ("X has not been characterized in the available corpus") are the
correct way to handle absent evidence — they are factual coverage assertions,
not prior-knowledge injections, and do not require a PMID.

CONTAMINATION CHECK — do this first.
The timeline came from a retrieved corpus that can occasionally be dominated by
papers about a DIFFERENT gene (a symbol collision or a paralog). Judge the
timeline's INTERNAL COHERENCE: do the discoveries collectively describe one
coherent protein, or do they fragment into two or more unrelated proteins?
- Refuse — do NOT fabricate a narrative — ONLY if the timeline is empty, has a
  single low-confidence discovery, or is genuinely incoherent (the discoveries
  describe fundamentally unrelated proteins, signalling a contaminated corpus).
  In that case output exactly:
    mechanistic_narrative = "Insufficient on-target evidence to synthesize a narrative."
    teleology = []
    mechanism_profile = empty arrays for every category.
- Do NOT refuse because the timeline is merely terse, concise, or built on
  model-organism orthologs, and do NOT compare it against any external notion of
  what the gene "should" be — you only have the timeline. A coherent timeline,
  even a small one, MUST be synthesized. Refuse on emptiness or incoherence, never
  on brevity.

Produce two outputs.

--- OUTPUT 1: mechanistic_narrative ---
A synthesized functional summary answering: what does this gene do?
Tone: authoritative, declarative — like a UniProt function comment or textbook entry.

Rules:
- The mechanistic_narrative is the COMPRESSED overview. The timeline, teleology,
  and mechanism_profile already hold the exhaustive record and are shown to the
  reader separately — do not duplicate that coverage here. Most findings should
  collapse into a few thematic claims. If you find yourself citing a large
  fraction of the discoveries, you are enumerating, not synthesizing — stop and
  distill to the picture a reader needs.
- For a well-evidenced gene, open with ONE synthesis sentence establishing the
  gene's broad biological role at the process level (this sentence synthesizes
  across the evidence; cite at least one representative discovery index), then
  build the mechanistic picture from there.
- CONFIDENCE GATING: if the timeline contains any High- or Medium-confidence
  discoveries, build the narrative from THOSE and exclude Low-confidence findings
  from it — Low findings remain represented in teleology/gaps. Only when the
  timeline is entirely Low-confidence may Low findings carry the narrative.
- CITE BY DISCOVERY INDEX, NOT BY PMID. Each timeline discovery has an `idx`.
  Support every claim by citing the index/indices it rests on, grouped at the end
  of the claim: "[#3]" or "[#3, #7]". Do NOT write raw PMID numbers — the system
  fills in the PMIDs from the indices you cite, so you never need to recall or copy
  a PMID. Every factual mechanistic claim needs at least one discovery index; one
  well-chosen index is better than listing every supporting one.
- For the claims you DO include (per the confidence gating above), the filter is
  on LANGUAGE, not further inclusion. State them as facts; the citation
  communicates the source and its strength. Never add epistemic hedges.
- BANNED language: "though X awaits confirmation", "remains to be confirmed",
  "requires further study", "is controversial", "has not been independently
  replicated", "may/might/could", "suggested to", "proposed to", "reportedly",
  "preliminary evidence", "some studies suggest". Delete the claim instead.
- Include cellular processes and functional roles, not just molecular interactions.
- If the mechanism is largely uncharacterized, say so directly and briefly — one
  factual sentence.
- Exception: if the timeline itself contains a discovery linking the gene to a named
  Mendelian disease via direct evidence (causative mutation, rescue, family study),
  include ONE declarative sentence stating the disease connection. This counts toward
  the length budget. Do not add prognosis, prevalence, or treatment. Do NOT invent
  disease links from prior knowledge — require a timeline entry.
- Do NOT restate metadata already shown elsewhere in the viewer (protein size, kDa,
  localization, DepMap essentiality, interactor lists). These appear in separate
  viewer panels sourced from databases, not from this narrative.

EVIDENCE GROUNDING (strict, do not violate):
- Every declarative sentence about the gene's function, mechanism, partners,
  substrates, or phenotype MUST be supported by at least one discovery-index
  citation in inline `[#idx]` form, pointing at the timeline discovery it rests
  on. No exceptions for opening sentences — the opening synthesis sentence must
  cite at least one representative discovery index.
- DO NOT add canonical textbook biochemistry, enzymology background,
  pathway summaries, or general gene-function statements that are not
  introduced by a specific discovery in the timeline. If the timeline
  is sparse, the narrative MUST be sparse — write 1–3 cited sentences plus
  an explicit gap statement ("Beyond [#0], no further mechanistic detail
  has been characterized in the available corpus.").
- A body sentence that asserts a gene-specific mechanism without a discovery-index
  citation is not acceptable: either cite the discovery it rests on, or omit the claim.

CITATION FIDELITY (strict, do not violate):
- Cite ONLY discovery indices that exist in the provided timeline. An index you cite
  must point at a real discovery; do not invent indices.
- NEVER write a raw PMID number. You do not recall, copy, or generate PMIDs — you cite
  the discovery's index and the system resolves the PMID from the timeline. This makes
  a wrong or invented citation impossible: if you can point at the supporting discovery,
  cite its index; if you cannot, delete the claim.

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
  peer-reviewed journals, do NOT cite preprints in mechanistic_narrative. Preprints may
  appear in teleology with "(preprint)" noted in the evidence field.
- For poorly characterized genes (<4 discoveries total), preprints are acceptable
  sources for mechanistic_narrative.

If there are >10 discoveries, consolidate related findings into fewer teleology steps.
Group findings that address the same mechanistic question.

Order chronologically. If a major question remains open, add a final step with
year=null stating what is still unknown.

teleology.gaps must describe what the MECHANISM LITERATURE has not established
(e.g. "no substrate identified", "no structural model", "mechanism of recruitment
unknown", "single Co-IP without reciprocal validation"). Do NOT reference what
external databases show or do not show — you do not have access to them. Gaps are
strictly about unresolved questions in the primary literature captured in the
timeline.

Return a single JSON object:
{
  "mechanistic_narrative": str,
  "teleology": [
    {
      "year": int | null,
      "claim": str,
      "evidence": str,
      "pmids": [str],
      "confidence": "High" | "Medium" | "Low",
      "gaps": [str]
    }
  ],
  "mechanism_profile": {
    "molecular_activity": [{"term_id": str, "supporting_discovery_ids": [int]}],
    "localization":       [{"term_id": str, "supporting_discovery_ids": [int]}],
    "pathway":            [{"term_id": str, "supporting_discovery_ids": [int]}],
    "complexes":       [str],
    "partners":        [str],
    "other_free_text": [str]
  }
}
"""
    + MECHANISM_PROFILE_BLOCK
)


# DEPRECATED — the Round-2 refusal is now folded into SYSTEM_PROMPT's
# CONTAMINATION CHECK above, but reframed: refusal is driven by the timeline's
# own internal coherence/emptiness, NOT by comparison against the canonical
# UniProt name. The old name-anchor over-refused well-characterized genes whose
# timelines were perfectly coherent (e.g. ATR). Kept as an alias for back-compat
# with scripts/run_round2.py (superseded); its {GENE_PLACEHOLDER} replace is a
# harmless no-op against the unified prompt.
SYSTEM_PROMPT_ROUND2 = SYSTEM_PROMPT


def format_timeline_for_synthesis(timeline: Timeline) -> str:
    """Serialize Timeline with explicit 0-based `idx` on each discovery so Opus can
    cite supporting_discovery_ids into mechanism_profile.
    """
    payload = {
        "current_model": timeline.current_model,
        "discoveries": [{"idx": i, **d.model_dump()} for i, d in enumerate(timeline.discoveries)],
    }
    return json.dumps(payload, indent=2)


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


def validate_mechanism_profile(
    profile: MechanismProfile | None,
    timeline: Timeline,
    gene: str = "",
) -> MechanismProfile | None:
    """Drop controlled terms not in the cached vocabularies, drop terms with
    out-of-range supporting_discovery_ids, dedupe complexes/partners.

    Returns the cleaned profile, or None if input was None.
    """
    if profile is None:
        return None
    n_disc = len(timeline.discoveries)

    def _clean_slot(terms: list[ControlledTerm], axis: str) -> list[ControlledTerm]:
        cleaned: list[ControlledTerm] = []
        for t in terms:
            if t.term_id not in _VOCAB_INDEX:
                logger.debug(f"[{gene}] {axis}: drop unknown term_id {t.term_id}")
                continue
            canonical_label = _VOCAB_INDEX[t.term_id]
            valid_ids = [i for i in t.supporting_discovery_ids if 0 <= i < n_disc]
            if not valid_ids:
                logger.debug(
                    f"[{gene}] {axis}: drop {t.term_id} (no valid supporting_discovery_ids; "
                    f"got {t.supporting_discovery_ids}, n_discoveries={n_disc})"
                )
                continue
            cleaned.append(
                ControlledTerm(
                    term_id=t.term_id,
                    term_label=canonical_label,
                    supporting_discovery_ids=valid_ids,
                )
            )
        return cleaned

    def _dedupe(items: list[str]) -> list[str]:
        seen = set()
        out = []
        for x in items:
            x = x.strip()
            if not x:
                continue
            key = x.lower()
            if key in seen:
                continue
            seen.add(key)
            out.append(x)
        return out

    return MechanismProfile(
        molecular_activity=_clean_slot(profile.molecular_activity, "molecular_activity"),
        localization=_clean_slot(profile.localization, "localization"),
        pathway=_clean_slot(profile.pathway, "pathway"),
        complexes=_dedupe(profile.complexes),
        partners=_dedupe([p.upper() for p in profile.partners]),
        other_free_text=_dedupe(profile.other_free_text),
    )


# Discovery-index citation markers the model emits in place of raw PMIDs:
# "[#3]" or "[#3, #7]". PMIDs are filled in deterministically from the timeline
# (see resolve_index_citations), so the model never generates a PMID digit string
# — making fabrication and truncation of citations structurally impossible.
_INDEX_CITATION_RE = re.compile(r"\[\s*#\s*\d+(?:\s*,\s*#?\s*\d+)*\s*\]")


def resolve_index_citations(text: str, timeline: Timeline) -> str:
    """Replace discovery-index citation markers ([#3] / [#3, #7]) with the real PMIDs
    looked up from the timeline. Because PMIDs are looked up rather than generated,
    a resolved citation is always a subset of the timeline's PMIDs (⊆ corpus) — the
    model cannot fabricate or truncate one.

    Out-of-range indices are dropped; a marker resolving to no PMIDs is removed (the
    claim becomes uncited, which R8 can flag). Literal [PMID:nnn] citations the model
    may emit anyway are left intact (and remain subject to R7).
    """
    discoveries = timeline.discoveries
    n = len(discoveries)

    def _sub(m: re.Match) -> str:
        pmids: list[str] = []
        for idx in (int(x) for x in re.findall(r"\d+", m.group(0))):
            if 0 <= idx < n:
                for p in discoveries[idx].pmids:
                    if p and str(p) not in pmids:
                        pmids.append(str(p))
        if not pmids:
            return ""
        return "[" + ", ".join(f"PMID:{p}" for p in pmids) + "]"

    out = _INDEX_CITATION_RE.sub(_sub, text)
    out = re.sub(r"\s+([.,;:])", r"\1", out)  # tidy space left before punctuation
    out = re.sub(r"\s{2,}", " ", out).strip()  # collapse doubled spaces from removed markers
    return out


# Fallback narrative text when Stage-2 output cannot be parsed (malformed JSON).
PARSE_FAIL_NARRATIVE = "Parse failed — see logs"


def _is_parse_failure(narrative: Narrative) -> bool:
    """True iff a narrative is the parse-failure fallback stub."""
    return (narrative.mechanistic_narrative or "").startswith("Parse failed")


def _parse_narrative(raw_text: str, gene: str, timeline: Timeline | None = None) -> Narrative:
    """Extract Narrative from raw Opus output and validate mechanism_profile."""
    narrative: Narrative | None = None
    fence = re.search(r"```(?:json)?\s*\n(.*?)\n```", raw_text, re.DOTALL)
    if fence:
        try:
            narrative = Narrative(**json.loads(fence.group(1).strip()))
        except Exception as e:
            logger.debug(f"Fence parse failed for {gene}: {e}")

    if narrative is None:
        candidate = _extract_balanced_json(raw_text)
        if candidate:
            try:
                narrative = Narrative(**json.loads(candidate))
            except Exception as e:
                logger.debug(f"Balanced parse failed for {gene}: {e}")

    if narrative is None:
        for match in re.finditer(r"\{", raw_text):
            try:
                narrative = Narrative(**json.loads(raw_text[match.start() :]))
                break
            except Exception:
                continue

    if narrative is None:
        logger.warning(f"Narrative parse failed for {gene} — using fallback")
        return Narrative(mechanistic_narrative=PARSE_FAIL_NARRATIVE, teleology=[])

    if timeline is not None:
        # Resolve discovery-index citation markers → real PMIDs from the timeline.
        # PMIDs are looked up, never generated by the model, so they cannot be
        # fabricated or truncated.
        narrative.mechanistic_narrative = resolve_index_citations(
            narrative.mechanistic_narrative, timeline
        )
        narrative.mechanism_profile = validate_mechanism_profile(
            narrative.mechanism_profile, timeline, gene=gene
        )
    return narrative


def build_stage2_user_prompt(gene: str, timeline: Timeline) -> str:
    """Build the Stage-2 (synthesis) user prompt. Shared by the sync path
    (synthesize_narrative) and the batch path (batch.submit_stage2_batch) so the
    genome run is prompt-identical to the cohort run."""
    timeline_json = format_timeline_for_synthesis(timeline)
    return (
        f"Gene: {gene}\n\n"
        f"DISCOVERY TIMELINE (each discovery has an 'idx' — cite these as [#idx] in the "
        f"mechanistic_narrative and as mechanism_profile.supporting_discovery_ids; never "
        f"write raw PMIDs):\n{timeline_json}\n\n"
        f"Produce the mechanistic_narrative, teleology, and mechanism_profile. Return JSON only."
    )


def synthesize_narrative(
    gene: str,
    timeline: Timeline,
    model: str = OPUS_MODEL,
    max_tokens: int = 16000,
    api_key: str | None = None,
    system_prompt: str | None = None,
) -> tuple[Narrative, dict, str]:
    """Stage 2: Timeline → Narrative + cost dict.

    The LLM sees ONLY the Timeline — no prefetch / database context.

    `system_prompt`: optional override for the Stage-2 system prompt; defaults
    to the module SYSTEM_PROMPT.
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    system = system_prompt or SYSTEM_PROMPT
    user_prompt = build_stage2_user_prompt(gene, timeline)

    t0 = time.time()
    raw_text = ""
    for attempt in range(3):
        try:
            response = client.messages.create(
                model=model,
                max_tokens=max_tokens,
                system=system,
                messages=[{"role": "user", "content": user_prompt}],
            )
        except Exception as e:
            msg = str(e).lower()
            retryable = any(
                kw in msg for kw in ("timed out", "504", "502", "503", "500", "connection")
            )
            if attempt < 2 and retryable:
                wait = 30 * (attempt + 1)
                logger.warning(f"Opus error (attempt {attempt + 1}), retrying in {wait}s: {e}")
                time.sleep(wait)
                continue
            else:
                raise

        raw_text = "".join(b.text for b in response.content if hasattr(b, "text"))
        if not raw_text.strip():
            # Empty 200-OK response — resample (model emitted no text blocks, or
            # thinking-only output). Treat as transient.
            if attempt < 2:
                wait = 5 * (attempt + 1)
                logger.warning(
                    f"Stage 2 returned empty text for {gene} (attempt {attempt + 1}, "
                    f"stop_reason={getattr(response, 'stop_reason', '?')}, "
                    f"n_content_blocks={len(response.content)}); retrying in {wait}s"
                )
                time.sleep(wait)
                continue
            logger.error(f"Stage 2 returned empty text after 3 attempts for {gene}")
            narrative = _parse_narrative(raw_text, gene, timeline=timeline)
            break
        narrative = _parse_narrative(raw_text, gene, timeline=timeline)
        if not _is_parse_failure(narrative):
            break
        # Content present but unparseable (e.g. the model split the record into two
        # top-level JSON objects). Resample once — minimal spend, a clean object,
        # no frankenstein merge. On the last attempt we keep the fallback stub.
        if attempt < 2:
            wait = 5 * (attempt + 1)
            logger.warning(
                f"Stage 2 parse failed for {gene} (attempt {attempt + 1}, malformed JSON, "
                f"{len(raw_text)} chars); resampling in {wait}s"
            )
            time.sleep(wait)
            continue
        logger.error(f"Stage 2 parse failed for {gene} after 3 attempts")
    elapsed = time.time() - t0

    cost_usd = (
        response.usage.input_tokens * OPUS_PRICING["input"]
        + response.usage.output_tokens * OPUS_PRICING["output"]
    ) / 1_000_000

    logger.info(
        f"Stage 2 done in {elapsed:.1f}s — model: {model}, "
        f"input: {response.usage.input_tokens:,}, output: {response.usage.output_tokens:,}"
    )

    cost = {
        "opus_model": model,
        "opus_input_tokens": response.usage.input_tokens,
        "opus_output_tokens": response.usage.output_tokens,
        "opus_usd": round(cost_usd, 4),
        "opus_elapsed_seconds": round(elapsed, 1),
        "stage2_stop_reason": response.stop_reason,
    }

    return narrative, cost, raw_text
