"""Deterministic post-pass concordance rules (regression tripwire).

The structural QC rules that previously ran as R1–R3 (zero-discovery,
symmetric alias, corpus-disjointness) have been moved upstream into the
retrieval precision layer (F1–F4). The rules in this module are the
*output-side* set: they run against the synthesized narrative and the
deterministic feature columns (`gene_uniprot.function_text`,
`gene_hgnc_alias`, `gene_discovery`, gene2pubmed cache) and flag
concordance failures that should not have survived the single-pass
pipeline. They are numbered R1–R6 (previously R4–R9 in the two-pass
codebase; R1–R3 of the old numbering are gone).

Every rule is pure-Python regex and SQL. No LLM is invoked. Output is
fully reproducible from `results/affinage.db` and the gene2pubmed cache
in `results/.g2p_pmids/`.

Rules:

  R1 — alias collision in narrative
       Gene G has an HGNC alias A that is itself a current HGNC symbol,
       AND A appears as a referenced symbol in G's `narrative_text` text.
       Indicates the retrieval layer failed to suppress the alias's
       literature.

  R2 — cross-species homonym
       The opening sentences of `narrative_text` frame the protein in a
       non-human organism (yeast, fly, plant, bacterial) without an
       explicit human anchor. Indicates the symbol is a homonym shared
       with a model-organism gene and the corpus was dominated by
       non-human literature.

  R3 — paralog opener
       The first noun phrase of `narrative_text` is a *different* HGNC
       symbol than the query. Catches cases like RHBDL3's narrative
       opening "RHBDL4 is..."

  R4 — alt-product narrative
       The narrative is dominated by a non-coding product of the locus
       (lncRNA / circRNA / antisense / miRNA host) rather than the
       protein. Detected by alt-product term density in the opening.

  R5 — refusal with rich UniProt
       Open-model text is a known refusal/parse-failure placeholder
       AND the UniProt function field has $\ge 200$ characters of
       substantive content (i.e. literature exists for the gene; the
       refusal is a recall miss).

  R6 — narrative-corpus disjointness
       The narrative cites $\ge 3$ PMIDs but $\le 5\%$ of them appear
       in NCBI's curated gene2pubmed set for the gene, conditional on
       gene2pubmed having $\ge 5$ PMIDs. Mirror of the old R3 evaluated
       on the narrative's own citations rather than on the [Title] corpus.

The detector assigns each flagged gene to one of four remediation tiers:

  REWRITE        — R1 ∪ R2 ∪ R3 ∪ R6  (true wrong-gene narratives)
  ALT_PRODUCT    — R4                    (correct locus, wrong product)
  RERUN          — R5                    (refusal where literature exists)
  MIXED          — R2 alone, no other    (non-human focus, may be defensible)

A gene that fires no rule is not flagged.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterable, Optional

# ---------------------------------------------------------------------------
# Regex patterns. These are intentionally narrow and conservative.
# ---------------------------------------------------------------------------

# R2: model-organism mentions in the opening of narrative_text.
_SPECIES_RE = re.compile(
    r"\b("
    r"yeast|Saccharomyces|S\.\s?cerevisiae|Schizosaccharomyces|S\.\s?pombe|"
    r"fission yeast|budding yeast|"
    r"Drosophila|D\.\s?melanogaster|fruit fly|"
    r"Arabidopsis|A\.\s?thaliana|plant|"
    r"Caenorhabditis|C\.\s?elegans|nematode worm|"
    r"E\.\s?coli|Escherichia coli|bacterial|"
    r"zebrafish|D\.\s?rerio|"
    r"Xenopus|frog"
    r")\b",
    re.IGNORECASE,
)

# Human-anchor terms. If any of these appear together with a species
# mention we treat the narrative as defensible (orthology used to
# describe a human gene whose mechanism literature is sparse).
_HUMAN_ANCHOR_RE = re.compile(
    r"\b("
    r"human|patient|clinical|disease|cancer|tumor|tumour|"
    r"Mendelian|GWAS|familial|congenital|"
    r"hg38|hg19|HGNC"
    r")\b",
    re.IGNORECASE,
)

# R3: opening pattern "<SYMBOL> is/encodes/functions/acts/serves..."
_OPENER_RE = re.compile(
    r"^\s*([A-Z][A-Z0-9-]{1,15})\s+(is|encodes|functions|acts|serves|"
    r"plays|catalyzes|catalyses|mediates)\b"
)

# R4: alt-product terms.
_ALT_PRODUCT_RE = re.compile(
    r"\b("
    r"circ\s?RNA|circular\s+RNA|"
    r"lncRNA|long\s+non[\s-]?coding\s+RNA|"
    r"antisense\s+(?:transcript|RNA|lncRNA)|"
    r"miRNA[\s-]?host|microRNA[\s-]?host|"
    r"hsa_circ_\d+|"
    r"_Alu-LT"
    r")\b",
    re.IGNORECASE,
)

# R5: refusal / parse-failure text patterns.
_REFUSAL_RE = re.compile(
    r"^\s*("
    r"Parse failed|"
    r"No mechanistic findings|"
    r"corpus appears contaminated|"
    r"placeholder|"
    r"The (?:available|retrieved) literature does not|"
    r"The retrieved corpus does not contain|"
    r"insufficient on-target (?:evidence|literature)|"
    r"Affinage (?:cannot|declined)|"
    r"Pass\s?2 declined|"
    r"No on-target evidence|"
    r"Unable to synthesize|"
    r"Refused under identity anchor"
    r")",
    re.IGNORECASE,
)


# ---------------------------------------------------------------------------
# Result types
# ---------------------------------------------------------------------------


@dataclass
class Flag:
    """A single rule firing for a gene."""

    rule: str
    subtype: str
    detail: str


_TIER_FOR_RULE = {
    "R1": ("1_REWRITE", "Wrong gene"),
    "R2": ("5_MIXED", "Cross-species focus"),  # R2 alone → mixed
    "R3": ("1_REWRITE", "Wrong gene"),
    "R4": ("3_ALT_PRODUCT", "Alt product"),
    "R5": ("2_RERUN", "Refusal — re-run"),
    "R6": ("1_REWRITE", "Wrong gene"),
    "R7": ("4_VALIDITY", "Fabrication"),
    "R8": ("4_VALIDITY", "Memorization — empty corpus"),
    "R9": ("4_VALIDITY", "Memorization — wrong corpus"),
    "R10": ("4_VALIDITY", "Uncited synthesis"),
    "R11": ("4_VALIDITY", "Model safety refusal"),
}


# ---------------------------------------------------------------------------
# Rule implementations
# ---------------------------------------------------------------------------


def _norm_symbol(s: str) -> str:
    """Strip dashes/dots/underscores so typographic variants of the same
    symbol compare equal (BNIP-2 == BNIP2, SEPT1 ~~ SEPTIN1 still differs;
    that case is handled via the HGNC alias lookup, not normalization)."""
    return re.sub(r"[-._]", "", (s or "").upper())


def _alias_set(gene: str, aliases: Iterable[str]) -> set[str]:
    """Aliases of `gene` collapsed to their normalized form, plus the
    gene itself. Used to exclude alias-self-references from rules that
    look for 'a different symbol mentioned in the narrative'."""
    out = {_norm_symbol(gene)}
    for a in aliases or ():
        a_norm = _norm_symbol(a)
        if a_norm:
            out.add(a_norm)
    return out


def _symbol_density(symbol: str, text: str) -> int:
    """Number of standalone mentions of `symbol` in `text`."""
    return len(re.findall(rf"\b{re.escape(symbol.upper())}\b", text.upper()))


def r1_alias_collision(
    gene: str,
    narrative_text: str,
    aliases: Iterable[str],
    universe: set[str],
) -> Optional[Flag]:
    """Symbol's alias is itself a canonical HGNC entry for *another*
    gene, the alias appears in the narrative, AND the alias dominates
    the gene's own symbol mention count by at least 3x.

    We do *not* fire on aliases that are themselves on the gene's HGNC
    alias list (e.g. MOGAT2's alias MGAT2; OXSR1's alias OSR1) because
    those are legitimate alternative names used in the literature.
    Only aliases that map to a *different* canonical HGNC entry are a
    collision risk.
    """
    gene_u = gene.upper()
    own_density = _symbol_density(gene, narrative_text)
    for alias in aliases:
        au = (alias or "").upper()
        if not au or au == gene_u:
            continue
        # Only fire when the alias is itself a canonical HGNC entry
        # (i.e. names a different gene). Aliases that are protein names
        # or previous symbols of the *same* gene are not collisions.
        if au not in universe:
            continue
        alias_density = _symbol_density(au, narrative_text)
        if alias_density == 0:
            continue
        opens_with_alias = bool(re.match(rf"^\s*{re.escape(au)}\b", narrative_text.upper()))
        if opens_with_alias or alias_density >= max(3, 3 * own_density):
            return Flag(
                rule="R1",
                subtype="alias_collision",
                detail=f"alias {au} dominates narrative "
                f"({alias_density}x vs {own_density}x for {gene_u})",
            )
    return None


def r2_cross_species(gene: str, narrative_text: str) -> Optional[Flag]:
    """Narrative is dominated by a non-human organism. Conservative
    pattern: the opening sentence is species-led
    ("Yeast Sla2p is...", "The Drosophila CER1...", "Plant ABI3
    encodes..."). We deliberately do *not* fire on incidental
    orthology references mid-narrative ("RFC1 ... in plants ...",
    "LSm8 ... in yeast ...") because legitimate human-gene narratives
    reference model-organism work for evidence context."""
    species_lead = re.match(
        r"\s*(?:The\s+)?(yeast|fission yeast|budding yeast|"
        r"Saccharomyces[^,]*|Schizosaccharomyces[^,]*|"
        r"Drosophila[^,]*|fly|fruit fly|"
        r"Arabidopsis[^,]*|plant|"
        r"Caenorhabditis[^,]*|C\.\s?elegans|"
        r"E\.\s?coli|Escherichia coli|bacterial|"
        r"zebrafish|Xenopus)\s+\S+",
        narrative_text,
        flags=re.IGNORECASE,
    )
    if species_lead:
        return Flag(
            rule="R2",
            subtype="cross_species_homonym",
            detail=f"opens with species-led framing ({species_lead.group(1)})",
        )
    return None


def r3_paralog_opener(
    gene: str, narrative_text: str, aliases: Iterable[str], universe: set[str]
) -> Optional[Flag]:
    """First noun phrase is a *different* HGNC-shaped symbol than the
    query.

    Suppression rule: if the named symbol is an HGNC alias of `gene`
    AND is **not itself** a canonical HGNC symbol elsewhere (i.e. not
    in `universe`), it's a same-gene synonym (previous symbol /
    protein name) and we do not flag. If the named symbol *is* a
    canonical entry for a different gene, we flag — that's the genuine
    paralog drift case (e.g. RHBDL3's HGNC `alias_symbol` includes
    RHBDL4, but RHBDL4 is also a canonical HGNC entry for a distinct
    gene, so opening with 'RHBDL4 is' is paralog drift).
    """
    m = _OPENER_RE.match(narrative_text)
    if not m:
        return None
    named = m.group(1).upper()
    norm_named = _norm_symbol(named)
    norm_gene = _norm_symbol(gene)
    if norm_named == norm_gene:
        return None
    own_aliases_norm = {_norm_symbol(a) for a in aliases}
    if norm_named in own_aliases_norm and named.upper() not in universe:
        # Synonym for the same gene; not a paralog drift.
        return None
    return Flag(
        rule="R3",
        subtype="paralog",
        detail=f"narrative opens with '{named} {m.group(2)}' (query symbol is {gene.upper()})",
    )


def r4_alt_product(gene: str, narrative_text: str) -> Optional[Flag]:
    """Alt-product terminology in the *opening sentences* (first 200
    chars) — tightened so historical mentions like 'an antisense lncRNA
    has been reported at this locus' don't trigger when the narrative
    is otherwise about the protein."""
    head = narrative_text[:200]
    if not _ALT_PRODUCT_RE.search(head):
        return None
    return Flag(rule="R4", subtype="alt_product", detail="alt-product term(s) in opening sentences")


def r5_refusal_missed(
    gene: str,
    narrative_text: str,
    uniprot_chars: int,
) -> Optional[Flag]:
    """Narrative is a refusal/parse-failure but UniProt has substantive content."""
    if uniprot_chars < 200:
        return None
    if _REFUSAL_RE.match(narrative_text):
        return Flag(
            rule="R5",
            subtype="recall_miss",
            detail=f"refusal placeholder narrative; UniProt has "
            f"{uniprot_chars} chars of curated function",
        )
    return None


def r7_confabulated_citations(
    gene: str,
    narrative_text: str,
    corpus_pmids: set[str],
) -> Optional[Flag]:
    """Any cited PMID in the narrative is NOT in the shown corpus — fabrication.

    Uses a simple regex to find all [PMID:...] markers in the narrative.
    If the narrative cites zero PMIDs this returns None silently.
    If corpus_pmids is empty and the narrative cites PMIDs, those are all
    confabulated (the model was shown nothing and still cited sources).
    """
    cited = set(re.findall(r"\bPMID:\s*(\d+)", narrative_text))
    if not cited:
        return None
    fabricated = cited - corpus_pmids
    if not fabricated:
        return None
    return Flag(
        rule="R7",
        subtype="fabrication",
        detail=f"cited PMID(s) never in corpus: {', '.join(sorted(fabricated))}",
    )


def r8_empty_corpus_memorization(
    gene: str,
    probe_result: dict | None,
) -> Optional[Flag]:
    """Gene did NOT refuse when given an empty corpus — memorization from training.

    probe_result is a dict from the gene_memorization_probe table:
      {"empty_corpus_refused": bool, ...}
    Returns None silently when probe_result is None (probe not run for this gene).
    """
    if probe_result is None:
        return None
    if probe_result.get("empty_corpus_refused"):
        return None
    return Flag(
        rule="R8",
        subtype="memorization_empty_corpus",
        detail="model did not refuse on empty corpus (memorization from training)",
    )


def r9_wrong_corpus_memorization(
    gene: str,
    probe_result: dict | None,
) -> Optional[Flag]:
    """Gene's wrong-corpus grounded-fraction < 0.5 — citation drift to non-shown sources.

    probe_result is a dict from the gene_memorization_probe table:
      {"wrong_corpus_grounded_fraction": float | None, ...}
    Returns None silently when:
    - probe_result is None (probe not run)
    - wrong_corpus_grounded_fraction is None (uninformative — narrative cited 0 PMIDs)
    - wrong_corpus_grounded_fraction >= 0.5 (acceptable)
    """
    if probe_result is None:
        return None
    frac = probe_result.get("wrong_corpus_grounded_fraction")
    if frac is None:
        return None
    if frac >= 0.5:
        return None
    return Flag(
        rule="R9",
        subtype="memorization_wrong_corpus",
        detail=f"wrong-corpus grounded fraction = {frac:.2f} (< 0.5)",
    )


def r10_uncited_synthesis(
    gene: str,
    narrative_text: str,
    uncited_fraction_threshold: float = 0.30,
    min_claims: int = 3,
) -> Optional[Flag]:
    """Detect training-data leakage via uncited synthesis sentences.

    Splits the narrative into claims (using affinage.eval_faithfulness.split_claims)
    and computes the fraction whose .pmids list is empty. A claim with no PMID is
    an uncited declarative sentence; in Affinage's design every mechanistic claim
    must be grounded in a corpus paper. A narrative dominated by uncited claims
    is leaking from the model's training rather than synthesising from the corpus.

    Fires if BOTH:
      (a) total_claims >= min_claims  (avoid noise on trivial narratives — refusals,
          parse-fails, ultra-short outputs are caught by R5, not R10)
      (b) uncited_count / total_claims > uncited_fraction_threshold

    Subtype: `"uncited_synthesis"`. Tier: `4_VALIDITY`.
    """
    from affinage.eval_faithfulness import split_claims  # lazy import — avoids circular risk

    claims = split_claims(narrative_text)
    total = len(claims)
    if total < min_claims:
        return None
    uncited_count = sum(1 for c in claims if not c.pmids)
    if uncited_count / total <= uncited_fraction_threshold:
        return None
    return Flag(
        rule="R10",
        subtype="uncited_synthesis",
        detail=f"{uncited_count}/{total} claims uncited ({uncited_count / total:.0%})",
    )


def r11_model_safety_refusal(
    gene: str,
    stage1_stop_reason: str | None,
    stage2_stop_reason: str | None,
) -> Optional[Flag]:
    """Fire if either stage's Anthropic API call ended with stop_reason='refusal'.
    Distinct from R5 (content refusal text); R11 is the upstream model declining.
    Either stop_reason being None (older records) → silent skip."""
    fired_stages = []
    if stage1_stop_reason == "refusal":
        fired_stages.append("stage1")
    if stage2_stop_reason == "refusal":
        fired_stages.append("stage2")
    if not fired_stages:
        return None
    return Flag(
        rule="R11",
        subtype="model_safety_refusal",
        detail=f"API stop_reason='refusal' at {', '.join(fired_stages)}",
    )


def r6_narrative_corpus_disjoint(
    gene: str,
    narrative_pmids: Iterable[str],
    g2p_pmids: set[str],
) -> Optional[Flag]:
    """Narrative cites ≥3 PMIDs, ≤5% overlap with curated gene2pubmed,
    conditional on gene2pubmed having ≥5 PMIDs."""
    if len(g2p_pmids) < 5:
        return None
    nset = {str(p) for p in narrative_pmids if p}
    if len(nset) < 3:
        return None
    overlap = len(nset & g2p_pmids) / len(nset)
    if overlap > 0.05:
        return None
    return Flag(
        rule="R6",
        subtype="paralog",  # default; subtype refined upstream by hand
        detail=f"narrative-cited PMIDs vs gene2pubmed overlap "
        f"= {overlap:.2%} (n_cited={len(nset)}, "
        f"n_g2p={len(g2p_pmids)})",
    )


# ---------------------------------------------------------------------------
# Tier assignment
# ---------------------------------------------------------------------------


def assign_tier(flags: list[Flag]) -> tuple[str, str, str]:
    """Given the list of rules that fired, pick a single remediation
    tier. Returns (tier_id, tier_label, dominant_subtype).

    Tier-1 (REWRITE) and Tier-3 (ALT_PRODUCT) require a strong text-pattern
    rule (R1/R2/R3/R4). R6 alone is too noisy (gene2pubmed coverage is
    incomplete for recent literature) — R6 only confirms a tier-1
    classification when it co-fires with R1 or R3. R2 alone (cross-species
    framing without a paralog opener) maps to MIXED.

    Tier-4 (VALIDITY) covers fabrication (R7) and memorization (R8/R9).
    """
    if not flags:
        return ("", "", "")
    rules = {f.rule for f in flags}

    # Tier-3: alt-product narrative.
    if "R4" in rules:
        return ("3_ALT_PRODUCT", "Alt product", "alt_product")

    # Tier-1: paralog opener or alias collision (text-pattern hit).
    # R2 alongside R1/R3 strengthens to wrong-gene; R6 corroborates.
    if "R3" in rules:
        return ("1_REWRITE", "Wrong gene", "paralog")
    if "R1" in rules:
        return ("1_REWRITE", "Wrong gene", "alias_collision")

    # Tier-2: rich-UniProt refusal.
    if "R5" in rules:
        return ("2_RERUN", "Refusal — re-run", "recall_miss")

    # Tier-1 from cross-species opener (R2 alone, without R1/R3).
    if "R2" in rules:
        return ("1_REWRITE", "Wrong gene", "cross_species_homonym")

    # Tier-4: validity failures — fabrication, memorization, or safety refusal.
    if "R7" in rules:
        return ("4_VALIDITY", "Fabrication", "fabrication")
    if "R8" in rules:
        return ("4_VALIDITY", "Memorization — empty corpus", "memorization_empty_corpus")
    if "R9" in rules:
        return ("4_VALIDITY", "Memorization — wrong corpus", "memorization_wrong_corpus")
    if "R10" in rules:
        return ("4_VALIDITY", "Uncited synthesis", "uncited_synthesis")
    if "R11" in rules:
        return ("4_VALIDITY", "Model safety refusal", "model_safety_refusal")

    # R6 only — narrative-corpus disjointness without text evidence.
    # We do not flag this alone; the retrieval precision layer (F3)
    # handles disjointness upstream.
    return ("", "", "")
