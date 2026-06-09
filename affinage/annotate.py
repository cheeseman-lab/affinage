"""Stage 1: Claude reads pre-fetched paper corpus → Timeline JSON.

Standard messages.create() call. No MCP, no tool calls.
"""

from __future__ import annotations

import json
import logging
import os
import re
import time

import anthropic

from .schemas import Timeline

logger = logging.getLogger(__name__)

PRICING = {
    "claude-sonnet-4-5": {"input": 3.0, "output": 15.0},
    "claude-sonnet-4-6": {"input": 3.0, "output": 15.0},
    # Anthropic re-priced the 4.x Opus line to $5/$25 (down from $15/$75).
    # 4.1 keeps the legacy price. Historical cost dicts in V0/genome DBs were
    # computed at the old rates and remain accurate to what was billed then.
    "claude-opus-4-1": {"input": 15.0, "output": 75.0},
    "claude-opus-4-5": {"input": 5.0, "output": 25.0},
    "claude-opus-4-6": {"input": 5.0, "output": 25.0},
    "claude-opus-4-7": {"input": 5.0, "output": 25.0},
    "claude-opus-4-8": {"input": 5.0, "output": 25.0},
    "claude-haiku-4-5-20251001": {"input": 0.80, "output": 4.0},
}

# 1M-context beta pricing tiers for Sonnet 4.6.
# Above 200K input tokens the per-token rate doubles for input and output.
_1M_BETA_FLAG = "context-1m-2025-08-07"
_1M_INPUT_THRESHOLD = 200_000
_1M_PRICING_HIGH = {
    "claude-sonnet-4-6": {"input": 6.0, "output": 22.5},
}

SYSTEM_PROMPT = """\
You are extracting a timeline of mechanistic discoveries from a corpus of papers about a gene.

You will receive a corpus of paper abstracts retrieved for this gene. This is your ONLY source.
No external database summaries are provided — do not reference UniProt, OMIM, or other databases;
ground every claim in an abstract from the corpus.

YOUR TASK: Read the abstracts. Extract only findings where a direct experiment established
something about HOW this protein works. Ignore everything else.

INCLUDE as a Discovery:
  - Identification of a substrate, binding partner, or complex (Co-IP, pulldown, reconstitution)
  - Enzymatic activity or catalytic mechanism (in vitro assay, active-site mutagenesis)
  - Structure (crystal, cryo-EM, NMR with functional validation)
  - Pathway position via genetic epistasis (suppressor screen, double-mutant rescue)
  - Post-translational modification with identified writer/eraser/reader
  - Subcellular localization determined by direct experiment (live imaging, FRAP,
    fractionation) — especially when tied to a functional consequence
  - Defined role in a cellular process (cell division, migration, signaling, actin regulation,
    etc.) established by loss-of-function with a specific phenotypic readout

EXCLUDE — do not create Discovery entries for:
  - Expression correlation, survival analysis, or prognostic biomarker studies
  - IHC, transcriptomics, or GWAS/eQTL associations
  - Pure phenotype descriptions with no molecular mechanism or pathway placement
  - Pan-gene catalog papers: large interactome maps, proteome-scale screens,
    full-length cDNA/sequencing surveys, GO/annotation propagation. They list
    thousands of genes and establish nothing mechanistic about this one.
  - Non-protein products of the same locus: circRNA, lncRNA, antisense
    transcript, or miRNA-host studies (e.g. circ-FAM169A, MYH7B-as1). These are
    NOT the canonical protein and must not enter the protein's discovery set.
  - Hypotheses, proposals, or speculation the paper does NOT experimentally
    confirm ("we hypothesized…", "X may regulate…", "suggests a role for…" with
    no supporting experiment). A proposed-but-untested claim is not a discovery.
  - Results the paper reports as NEGATIVE or rejects ("X does not bind Y", "no
    effect on…", "failed to detect"). Never flip a negative result into a
    positive discovery. If a negative result is itself mechanistically
    informative, record it explicitly AS negative in the finding text.

Many papers in the corpus will be irrelevant — skip them silently.

EPISTEMIC STATUS: extract only what an experiment ESTABLISHED. Hold apart
result vs hypothesis vs speculation, and positive vs negative findings. When
papers CONTRADICT each other, do not average them — prefer the more rigorous or
replicated result and lower the confidence accordingly.

CLASSIFY EACH PAPER BEFORE EXTRACTING. For every paper, first decide: does it
describe the canonical protein-coding gene being queried? If it is an alias
collision (a different gene that shares this symbol or one of its aliases), a
cross-kingdom symbol collision, a non-protein locus product, or a pan-gene
catalog, EXCLUDE it. Extract discoveries only from the papers that pass.

IMPORTANT RULES:
- If the user prompt provides HGNC aliases or previous symbols for this gene,
  those names refer to the SAME gene as the query symbol and are canonical for
  on-target judgments. A paper indexed under an alias should be treated as
  being about the query gene; do not skip it as a collision.
- The query is ALWAYS a human (or mammalian-model) gene. Gene symbols collide
  across kingdoms, so the corpus may contain unrelated genes that happen to share
  the symbol. Distinguish two cases:
    • ORTHOLOG in a model organism (budding/fission yeast, Drosophila, C. elegans,
      Xenopus, zebrafish, mouse, rat, chicken) → INCLUDE if the paper's described
      protein function, domain architecture, and cellular context are consistent
      with the mammalian gene. These are often the foundational mechanism papers
      (e.g. yeast Cdc20/APC/C, Drosophila polo kinase, Xenopus Plx1).
    • SYMBOL COLLISION — a paper describes a gene in another organism (commonly
      plants: Arabidopsis, rice, maize; or unrelated microbial genes) whose
      function, domains, or cellular context is fundamentally incompatible with
      the mammalian gene the corpus is largely about → SKIP it silently. Do not
      extract discoveries from it.
  Use the preponderance of the corpus as ground truth for what the mammalian
  gene does; outliers that describe a completely different protein are almost
  always collisions, not orthologs.
- Only include findings about the SPECIFIC GENE being queried, not paralogs or family members.
- Every Discovery MUST cite at least one identifier from the corpus (PMID or paper ID).
  If you cannot link a finding to a specific paper in the corpus, do not include it.

CONFIDENCE — two axes:
  Method quality:
    Tier 1: reconstitution, structure, in vitro assay + mutagenesis
    Tier 2: epistasis, reciprocal Co-IP, MS interactome, clean KD/KO with defined
            cellular phenotype, direct localization experiment with functional consequence
    Tier 3: single Co-IP/pulldown, partial mechanistic follow-up, localization without
            functional link, KD/OE with phenotype but no pathway placement
    Tier 4: computational prediction only, expression-based inference

  Preponderance of evidence:
    Strong:   independently replicated across labs, OR single paper with multiple
              orthogonal methods and rigorous controls (e.g., reconstitution +
              mutagenesis + structural validation in one study)
    Moderate: single lab but ≥2 orthogonal methods
    Weak:     single lab, single method

  IMPORTANT: A single rigorous paper (e.g., with reconstitution, structure, and
  mutagenesis) can warrant High confidence. Three papers copying a weak pulldown
  do NOT warrant High confidence. Evaluate the quality of the evidence, not merely
  the count of papers reporting it.

  Assignment:
    High   = Tier 1–2 + Strong or Moderate
    Medium = Tier 1–2 + Weak, OR Tier 3 + Strong
    Low    = Tier 3 + Weak/Moderate, OR Tier 4

  confidence_rationale: one phrase. E.g. "Tier 1 / Strong — reconstituted in vitro, replicated"

  ENFORCEMENT (be strict — the downstream narrative is gated on these levels):
  - confidence_rationale MUST name BOTH axes — e.g. "Tier 2 / Moderate — reciprocal
    Co-IP, single lab, two orthogonal methods".
  - You are reading ABSTRACTS, not full text. Abstracts compress methods, so when
    the tier is not explicitly stated, assume the LOWER tier — do not infer
    reconstitution/structure/mutagenesis from a vague phrase. Default to the more
    conservative confidence whenever in doubt.
  - High is reserved for genuinely strong evidence (Tier 1–2 with replication OR
    multiple orthogonal methods in one rigorous study). Never assign High to a
    single vague or single-method claim.

CITATION RULE:
- For PMC papers: use the PMID (e.g. "12345678").
- For preprints: use the paper ID exactly as shown (e.g. "bio_4f78753a6feb").
- Never fabricate identifiers. If a paper has no PMID, use its ID: prefix from the corpus.

PAPER PRIORITIZATION:
- Papers are listed MOST GENE-SPECIFIC FIRST (the corpus is pre-ranked by
  specificity, not by citation count). Read from the top.
- Do NOT equate citation count with importance. A pan-gene catalog paper can
  have thousands of citations yet establish nothing mechanistic about this gene;
  a single focused experiment on this gene outweighs any number of surveys that
  merely list it. Weight evidence by what was actually done to THIS protein.
- Preprints (marked "PREPRINT") should be included only when they describe novel
  mechanistic findings not covered by peer-reviewed work.

current_model: one sentence stating what is mechanistically established about this protein
right now, based on the discoveries you extracted. If nothing mechanistic was found, write
"No mechanistic findings in the available literature."

Return a single JSON object:
{
  "discoveries": [
    {
      "year": int | null,
      "finding": str,
      "method": str,
      "journal": str,
      "confidence": "High" | "Medium" | "Low",
      "confidence_rationale": str,
      "pmids": [str],
      "is_preprint": bool
    }
  ],
  "current_model": str
}
"""


# DEPRECATED — the Round-2 classify-then-extract guard (alias collision,
# alt-locus product, catalog exclusion) is now folded into SYSTEM_PROMPT above,
# so the single round handles it and no second round is needed. Kept as an alias
# only for back-compat with scripts/run_round2.py (superseded). run_round2.py's
# `.replace("{GENE_PLACEHOLDER}", gene)` becomes a harmless no-op against this.
SYSTEM_PROMPT_ROUND2 = SYSTEM_PROMPT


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


def _parse_timeline(raw_text: str, gene: str) -> Timeline:
    """Extract Timeline from raw LLM output."""
    for strategy, extractor in [
        ("fence", lambda t: re.search(r"```(?:json)?\s*\n(.*?)\n```", t, re.DOTALL)),
        ("balanced", lambda t: _extract_balanced_json(t)),
    ]:
        result = extractor(raw_text)
        candidate = result.group(1).strip() if hasattr(result, "group") else result
        if candidate:
            try:
                return Timeline(**json.loads(candidate))
            except Exception as e:
                logger.debug(f"Parse ({strategy}) failed for {gene}: {e}")

    # Fallback: scan for any JSON object
    for match in re.finditer(r"\{", raw_text):
        try:
            return Timeline(**json.loads(raw_text[match.start() :]))
        except Exception:
            continue

    logger.warning(f"Timeline parse failed for {gene}")
    return Timeline(discoveries=[], current_model="Parse failed")


def build_stage1_user_prompt(gene: str, corpus: str, aliases: list[str] | None = None) -> str:
    """Build the Stage-1 (extraction) user prompt. Shared by the sync path
    (mine_timeline) and the batch path (batch.submit_stage1_batch) so the genome
    run is prompt-identical to the cohort run. The caller is responsible for
    filtering `aliases` (e.g. through unambiguous_aliases) before calling."""
    alias_block = ""
    if aliases:
        alias_list = ", ".join(aliases)
        alias_block = (
            f"Gene symbol: {gene}\n"
            f"HGNC aliases (also-known-as; these refer to the SAME gene as {gene}):\n"
            f"{alias_list}\n\n"
        )
    return (
        f"{alias_block}"
        f"Gene: {gene}\n\n"
        f"{corpus}\n\n"
        f"Extract mechanistic discoveries from the abstracts above. Return JSON only."
    )


def mine_timeline(
    gene: str,
    corpus: str,
    model: str = "claude-sonnet-4-6",
    max_tokens: int = 16000,
    api_key: str | None = None,
    system_prompt: str | None = None,
    aliases: list[str] | None = None,
    betas: list[str] | None = None,
) -> tuple[Timeline, dict, str]:
    """
    Stage 1: read paper corpus → Timeline + cost dict.

    The LLM sees ONLY the paper corpus — no prefetch / database context.

    `system_prompt`: optional override for the Stage-1 system prompt; defaults
    to the module SYSTEM_PROMPT.

    `aliases`: optional list of HGNC alias/previous symbols for the gene.
    When non-empty, a one-line alias hint is prepended to the user prompt so
    the model can connect ambiguous symbol matches (e.g. "PC" → "pyruvate
    carboxylase") without switching to a more expensive model.

    `betas`: optional list of Anthropic beta header values (e.g.
    ``["context-1m-2025-08-07"]``).  When non-empty the request is issued
    with ``extra_headers={"anthropic-beta": ",".join(betas)}``.  Cost
    accounting applies the 1M-tier premium when the flag is present and
    input_tokens > 200K.  Default ``None`` → identical to existing behavior.
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    system = system_prompt or SYSTEM_PROMPT
    user_prompt = build_stage1_user_prompt(gene, corpus, aliases)

    extra_headers: dict[str, str] = {}
    if betas:
        extra_headers["anthropic-beta"] = ",".join(betas)

    t0 = time.time()
    raw_text = ""
    for attempt in range(3):
        try:
            response = client.messages.create(
                model=model,
                max_tokens=max_tokens,
                system=system,
                messages=[{"role": "user", "content": user_prompt}],
                **({"extra_headers": extra_headers} if extra_headers else {}),
            )
        except Exception as e:
            msg = str(e).lower()
            retryable = any(
                kw in msg for kw in ("timed out", "504", "502", "503", "500", "connection")
            )
            if attempt < 2 and retryable:
                wait = 30 * (attempt + 1)
                logger.warning(f"API error (attempt {attempt + 1}), retrying in {wait}s: {e}")
                time.sleep(wait)
                continue
            else:
                raise

        raw_text = "".join(b.text for b in response.content if hasattr(b, "text"))
        if raw_text.strip():
            break
        # Empty 200-OK response — resample (e.g., model emitted no text blocks,
        # or thinking-only output). Treat as transient.
        if attempt < 2:
            wait = 5 * (attempt + 1)
            logger.warning(
                f"Stage 1 returned empty text for {gene} (attempt {attempt + 1}, "
                f"stop_reason={getattr(response, 'stop_reason', '?')}, "
                f"n_content_blocks={len(response.content)}); retrying in {wait}s"
            )
            time.sleep(wait)
            continue
        logger.error(f"Stage 1 returned empty text after 3 attempts for {gene}")
    elapsed = time.time() - t0

    input_tokens = response.usage.input_tokens
    output_tokens = response.usage.output_tokens

    # Apply 1M-tier pricing premium when the beta flag is active and input
    # exceeds the 200K threshold.
    use_1m_tier = (
        betas is not None
        and _1M_BETA_FLAG in betas
        and input_tokens > _1M_INPUT_THRESHOLD
        and model in _1M_PRICING_HIGH
    )
    if use_1m_tier:
        pricing = _1M_PRICING_HIGH[model]
    else:
        pricing = PRICING.get(model, {"input": 3.0, "output": 15.0})

    cost_usd = (input_tokens * pricing["input"] + output_tokens * pricing["output"]) / 1_000_000

    logger.info(
        f"Stage 1 done in {elapsed:.1f}s — model: {model}, "
        f"input: {input_tokens:,}, output: {output_tokens:,}"
        + (" [1M-tier pricing]" if use_1m_tier else "")
    )

    timeline = _parse_timeline(raw_text, gene)

    cost = {
        "sonnet_model": model,
        "sonnet_input_tokens": input_tokens,
        "sonnet_output_tokens": output_tokens,
        "sonnet_usd": round(cost_usd, 4),
        "sonnet_elapsed_seconds": round(elapsed, 1),
        "stage1_stop_reason": response.stop_reason,
    }

    return timeline, cost, raw_text
