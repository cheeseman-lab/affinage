"""Deterministic post-pass concordance rules (regression tripwire).

The structural QC rules that previously ran as R1–R3 (zero-discovery,
symmetric alias, corpus-disjointness) have been moved upstream into the
retrieval precision layer (F1–F4). The rules in this module are the
*output-side* set: they run against the synthesized narrative and the
deterministic feature columns (`gene_uniprot.function_text`,
`gene_hgnc_alias`, `gene_discovery`, gene2pubmed cache) and flag
concordance failures that should not have survived the single-pass
pipeline. They are numbered R1–R10 (the unified single-pass audit scheme:
IDENTITY R1–R4, GROUNDING R5–R8, BEHAVIOR R9–R10). The old two-pass
structural rules R1–R3 are gone — that logic moved upstream into the
F1–F4 retrieval precision layer (`corpus_filter.py`).

Every rule is pure-Python regex and SQL. No LLM is invoked. Output is
fully reproducible from `results/affinage.db` and the gene2pubmed cache
in `results/.g2p_pmids/`.

Rules:

  R1 — wrong-gene contamination (IDENTITY). Two arms:
       (a) corpus_ungrounded — G's retrieved corpus names G (by canonical
           symbol or an UNAMBIGUOUS alias) in < R1_GROUNDING_THRESHOLD of its
           abstracts (corpus has >= R1_MIN_ABSTRACTS). Catches ambiguous-alias /
           paralog floods (SLC16A4's corpus is 100 MCT4 papers) that carry the
           correct symbol but the wrong gene's content — invisible to every
           narrative-only rule and to the LLM judge.
       (b) alias_collision — an HGNC alias A of G that is itself a current HGNC
           symbol for another gene dominates G's `narrative_text` by >= 3x.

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

  R10 — generation failure (BEHAVIOR)
       The pipeline produced no usable narrative. Three subtypes:
         model_safety_refusal — an API call ended with stop_reason='refusal';
         parse_failure        — the narrative is the parse-failure fallback AND
              Stage 1 found ≥1 discovery (the model produced output that could not
              be parsed — truncation or a schema-invalid field — so a real timeline
              was silently discarded);
         unexpected_refusal   — the narrative is the refusal sentinel AND Stage 1
              found ≥1 discovery (the model declined despite a non-empty timeline).
       A refusal/parse placeholder with ZERO discoveries is the CORRECT outcome
       for an empty timeline and is not flagged.

The detector assigns each flagged gene to one of three tiers:

  IDENTITY   — R1 ∪ R2 ∪ R3 ∪ R4  (wrong gene or wrong product of right gene)
  GROUNDING  — R5 ∪ R6 ∪ R7 ∪ R8  (narrative under-extracts or misuses evidence)
  BEHAVIOR   — R9 ∪ R10            (model-behavior anomaly / generation failure)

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

# R4: a query symbol whose own HGNC nomenclature declares it a non-coding locus
# (opposite-strand "…<digit>OS", antisense "-AS#", intronic "-IT#", overlapping
# "-OT#", divergent "-DT#", or "LINC#####"). For these the lncRNA IS the gene's
# product, so an lncRNA narrative is correct and R4 must not flag it. A bare "OS"
# after a letter (e.g. MOS) is deliberately NOT matched.
_NONCODING_SYMBOL_RE = re.compile(
    r"(?:\d-?OS\d*|-AS\d*|-IT\d*|-OT\d*|-DT\d*)$|^LINC\d",
    re.IGNORECASE,
)

# A trailing "_<digits>" duplicate-row suffix (e.g. C4A_2) added when an HGNC
# symbol appears on more than one cohort row; strip before symbol comparison.
_DUP_SUFFIX_RE = re.compile(r"_\d+$")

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

# R8: citation markers the narrative can carry. Beyond numeric PubMed PMIDs,
# Stage 2 cites preprints in the `[PMID:bio_10.1101_...]` / `[PMID:med_...]` form
# (the bioRxiv/medRxiv DOI with '/' rendered as '_'), and occasionally as
# [bioRxiv:10.1101/...] or [doi:...]. split_claims only sees numeric PMIDs, so a
# preprint-grounded sentence looks uncited to it. R8 does its own citation check
# so preprint-cited claims are not miscounted as leakage.
_CITE_MARKER_RE = re.compile(
    r"PMID:\s*(?:\d+|(?:bio|med)_\S+)"
    r"|(?:bio|med)Rxiv:\s*10\.\d{4,}/\S+"
    r"|\bdoi:\s*10\.\d{4,}/\S+",
    re.IGNORECASE,
)

# R8: interpretive-summary markers. A trailing synthesis sentence that
# interprets the cited body ("positions X as a candidate…", "together these
# findings…", "consistent with a role in…") is prompt-sanctioned synthesis, not
# leaked prior knowledge, and is exempt from the uncited-claim count (mirrors the
# opener exemption). Deliberately narrow: a flat uncited mechanistic assertion
# carries none of these markers and still counts as leakage.
_INTERP_SUMMARY_RE = re.compile(
    r"\b(?:position(?:s|ed)?|candidate|together(?:,|\s)|collectively|"
    r"taken together|consistent with|in (?:aggregate|sum)|"
    r"these (?:findings|observations|data|results)|"
    r"point(?:s)? to|implicat\w*|nominat\w*|"
    r"(?:may|likely|appears? to)\s+(?:serve|act|function|represent|contribute|reflect))\b",
    re.IGNORECASE,
)

# R8: gap / coverage statements. The Stage-2 prompt explicitly sanctions uncited
# gap statements ("X has not been characterized in the available corpus") as
# factual coverage assertions, NOT prior-knowledge injections — so they must be
# exempted from the uncited-claim count rather than counted as leakage. These
# patterns assert ABSENCE or LIMITATION of evidence; confidence hedges
# ("awaits validation") are deliberately NOT included so genuinely thin
# narratives still fire.
_GAP_RE = re.compile(
    r"\bin the (?:available|retrieved|current|present) (?:corpus|literature|abstracts)\b"
    r"|\bremains?\s+(?:to be\b|largely\s+|poorly\s+|incompletely\s+|partly\s+|completely\s+)?"
    r"(?:uncharacteri[sz]ed|undefined|unknown|unclear|undetermined|unresolved|"
    r"unexplored|elusive)"
    r"|\b(?:has|have|had)\s+not\s+(?:yet\s+)?been\s+(?:\w+\s+){0,3}"
    r"(?:characteri[sz]ed|established|reported|identified|described|determined|"
    r"validated|demonstrated|elucidated|defined|examined|studied)"
    r"|\bno\s+(?:further|additional|direct|other|specific|known|reported)\s+"
    r"(?:\w+\s+){0,4}(?:has|have|been|is|are|remains?)"
    r"|\b(?:mechanistic|molecular|biochemical|functional)\s+"
    r"(?:detail|function|activity|role|characteri[sz]ation)s?\s+"
    r"(?:is|are|remains?)\s+(?:sparse|limited|lacking|absent|scarce|unknown)",
    re.IGNORECASE,
)

# R10: the two distinct placeholder strings the pipeline can emit when no
# usable narrative is produced. They are deliberately distinguished because
# they mean different things:
#   - the refusal sentinel is what the MODEL emits when it judges the timeline
#     insufficient (correct when the timeline is empty);
#   - the parse-failure fallback is what synthesize._parse_narrative emits when
#     the model DID produce output but it could not be parsed (truncation or a
#     schema-invalid field) — i.e. silent data loss.
_REFUSAL_SENTINEL_RE = re.compile(r"^\s*Insufficient on-target evidence", re.IGNORECASE)
_PARSE_FALLBACK_RE = re.compile(r"^\s*Parse failed", re.IGNORECASE)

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
    "R1": ("IDENTITY", "Identity concern"),
    "R2": ("IDENTITY", "Identity concern"),
    "R3": ("IDENTITY", "Identity concern"),
    "R4": ("IDENTITY", "Identity concern"),
    "R5": ("GROUNDING", "Evidence-grounding concern"),
    "R6": ("GROUNDING", "Evidence-grounding concern"),
    "R7": ("GROUNDING", "Evidence-grounding concern"),
    "R8": ("GROUNDING", "Evidence-grounding concern"),
    "R9": ("BEHAVIOR", "Model-behavior concern"),
    "R10": ("BEHAVIOR", "Model-behavior concern"),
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


# R1 corpus-grounding arm thresholds (kept here so they appear in code review and
# the paper). A gene whose retrieved corpus rarely names it (by an *unambiguous*
# identifier) is almost certainly reading another gene's literature.
R1_GROUNDING_THRESHOLD = 0.25  # flag if named in < 25% of its own corpus abstracts
R1_MIN_ABSTRACTS = 20  # ... and the corpus has at least this many abstracts
R4_MIN_UNIPROT_CHARS = 61  # R4 needs a curated protein product to displace (matches coverage floor)
R5_MIN_UNIPROT_CHARS = 61  # R5 recall-miss domain = the hard-miss cell (UniProt function present)


def _r1_corpus_grounding(
    gene: str,
    aliases: Iterable[str],
    corpus: Optional[str],
    alias_owners: Optional[dict],
    output_grounded: bool = False,
) -> Optional[Flag]:
    """Corpus-side identity check: the gene is named in too small a fraction of
    its own retrieved corpus. Catches the paralog/ambiguous-alias contamination
    that the narrative-side arm (and the LLM judge) miss — e.g. SLC16A4's corpus
    is 100 MCT4 papers naming SLC16A4 in ~0% of abstracts. Self-mention is counted
    against the gene symbol plus only its *unambiguous* aliases (an ambiguous
    alias like MCT4 would otherwise count its own contamination as grounding).

    Output-gated: a low corpus-naming rate is a retrieval signal, not an output
    defect. It only matters if the contamination PROPAGATED to the narrative.
    When ``output_grounded`` is True (the gene produced discoveries and the
    narrative names the gene), Stage 1 rejected the off-target corpus and the
    output is on-target, so this arm does not fire — this is what removes the
    bulk of R1's false positives (corpus floods that the pipeline recovered)."""
    if output_grounded:
        return None
    if not corpus or alias_owners is None:
        return None
    from .alias_filter import unambiguous_aliases
    from .eval_faithfulness import parse_corpus_abstracts

    abstracts = parse_corpus_abstracts(corpus)
    n = len(abstracts)
    if n < R1_MIN_ABSTRACTS:
        return None
    # Strip a "_N" duplicate-row suffix (C4A_2 → C4A): such a symbol denotes the
    # same gene, and the literature uses the bare symbol.
    base = _DUP_SUFFIX_RE.sub("", gene)
    ids = [base] + unambiguous_aliases(base, list(aliases), alias_owners)
    pat = re.compile(r"\b(" + "|".join(re.escape(i) for i in ids if i) + r")\b", re.I)
    hit = sum(1 for t in abstracts.values() if pat.search(t))
    rate = hit / n
    if rate < R1_GROUNDING_THRESHOLD:
        return Flag(
            rule="R1",
            subtype="corpus_ungrounded",
            detail=f"gene named in {hit}/{n} ({rate:.0%}) of its own corpus abstracts "
            f"(< {R1_GROUNDING_THRESHOLD:.0%}) — corpus likely a paralog/alias collision",
        )
    return None


def r1_alias_collision(
    gene: str,
    narrative_text: str,
    aliases: Iterable[str],
    universe: set[str],
    corpus: Optional[str] = None,
    alias_owners: Optional[dict] = None,
    corpus_aliases: Optional[Iterable[str]] = None,
    n_discoveries: int = 0,
) -> Optional[Flag]:
    """IDENTITY: the gene's corpus or narrative is dominated by a *different*
    gene. Two arms, in order of strength:

    1. ``corpus_ungrounded`` — the retrieved corpus rarely names the gene
       (corpus-side; catches ambiguous-alias/paralog floods like SLC16A4→MCT4
       that have the correct symbol but the wrong gene's content). Output-gated:
       suppressed when the narrative is itself on-target (see below), since a
       recovered contamination is not an output defect.
    2. ``alias_collision`` — an alias that is itself a canonical HGNC entry for
       another gene dominates the *narrative* by ≥3x (narrative-side; legacy).
       Aliases that are merely same-gene synonyms (MOGAT2's MGAT2) do not fire.
    """
    # Output-grounding gate for the corpus arm: the narrative is grounded when
    # the gene produced ≥1 discovery AND the narrative names the gene. A grounded
    # narrative means Stage 1 filtered the contaminated corpus, so corpus-naming
    # rate is retrieval noise, not an output defect.
    output_grounded = n_discoveries > 0 and _symbol_density(gene, narrative_text) > 0
    grounding = _r1_corpus_grounding(
        gene,
        corpus_aliases if corpus_aliases is not None else aliases,
        corpus,
        alias_owners,
        output_grounded=output_grounded,
    )
    if grounding is not None:
        return grounding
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

    Second arm — parenthetical conflation: a "<QUERY> (X)" opener where X is a
    DIFFERENT canonical HGNC gene (not a same-gene synonym) equates the query to
    a paralog/symbol-clash gene it was contaminated by. Catches whole-annotation
    conflations the "<X> is…" arm misses because the query symbol *does* lead
    (ALG2→PDCD6, MST1→STK4, NRF1→NFE2L1, PDK1→PDPK1).
    """
    norm_gene = _norm_symbol(_DUP_SUFFIX_RE.sub("", gene))
    own_aliases_norm = {_norm_symbol(a) for a in aliases}
    paren = re.match(rf"^\s*{re.escape(gene)}\s*\(([A-Za-z0-9][\w-]*)\)", narrative_text, re.I)
    if paren:
        px = paren.group(1)
        norm_px = _norm_symbol(px)
        if norm_px != norm_gene and px.upper() in universe and norm_px not in own_aliases_norm:
            return Flag(
                rule="R3",
                subtype="paralog",
                detail=f"opener equates {gene.upper()} to different HGNC gene {px.upper()}",
            )

    m = _OPENER_RE.match(narrative_text)
    if not m:
        return None
    named = m.group(1).upper()
    norm_named = _norm_symbol(named)
    # norm_gene already computed above (query symbol, "_N" duplicate-row suffix
    # stripped so C4A_2 → C4A denotes the same gene, not a paralog).
    if norm_named == norm_gene:
        return None
    # Readthrough fusion: the named symbol is a hyphenated fusion that CONTAINS
    # the query gene as a component (IQCJ → "IQCJ-SCHIP1"). That is the correct
    # biological entity, not paralog drift.
    if "-" in named and norm_gene in {_norm_symbol(part) for part in named.split("-")}:
        return None
    if norm_named in own_aliases_norm and named.upper() not in universe:
        # Synonym for the same gene; not a paralog drift.
        return None
    return Flag(
        rule="R3",
        subtype="paralog",
        detail=f"narrative opens with '{named} {m.group(2)}' (query symbol is {gene.upper()})",
    )


def r4_alt_product(gene: str, narrative_text: str, uniprot_chars: int = 1) -> Optional[Flag]:
    """Alt-product terminology in the *opening sentences* (first 200
    chars) — tightened so historical mentions like 'an antisense lncRNA
    has been reported at this locus' don't trigger when the narrative
    is otherwise about the protein.

    Locus-type awareness: if the query symbol's own HGNC nomenclature declares it
    a non-coding gene (e.g. ZNF593OS, …-AS1, LINC#####), the lncRNA IS the correct
    product and R4 does not fire. A protein-coding symbol whose narrative is
    dominated by a non-coding product (e.g. MRLN) still flags.

    Product-existence gate: R4 is an *alt*-product check — it only matters when
    the gene has a curated protein product the non-coding narrative could be
    displacing. When UniProt carries no substantive FUNCTION (``uniprot_chars``
    below the coverage floor), the locus has no protein product to mis-describe,
    so a non-coding narrative is the correct call and R4 does not fire (suppresses
    genuine lncRNAs whose symbol doesn't encode the non-coding suffix, e.g.
    BLACAT1, CCDC152). MRLN/OIP5 keep their substantive UniProt FUNCTION and
    still flag."""
    if _NONCODING_SYMBOL_RE.search(gene):
        return None
    if uniprot_chars < R4_MIN_UNIPROT_CHARS:
        return None
    head = narrative_text[:200]
    if not _ALT_PRODUCT_RE.search(head):
        return None
    return Flag(rule="R4", subtype="alt_product", detail="alt-product term(s) in opening sentences")


def r5_recall_miss(
    gene: str,
    n_discoveries: int,
    uniprot_chars: int,
    uniprot_experimental: bool,
    n_ontarget_titles: int,
    uniprot_pmid_in_corpus: int,
) -> Optional[Flag]:
    """Recall miss: no usable narrative despite UniProt attesting EXPERIMENTAL
    function AND on-target primary literature being demonstrably present in the
    retrieved corpus. A deterministic recall-failure signal — reproducible from
    the DB plus the UniProt ECO evidence tier, no LLM and no live network.

    Fires when ALL hold:
      - the gene produced no narrative (zero extracted discoveries);
      - UniProt carries a substantive FUNCTION (>= R5_MIN_UNIPROT_CHARS) whose
        evidence tier is *experimental* (an ECO:0000269 / PubMed-cited claim, not
        homology / curator / unattributed — so UniProt itself attests that
        primary experimental literature exists);
      - that literature was demonstrably in front of the pipeline yet unextracted
        --- >= 2 retrieved corpus papers name the gene in their title, OR a PMID
        UniProt cites for FUNCTION is present in the retrieved corpus.

    The conjunction makes the non-write a retrieval/extraction miss rather than a
    correct decline. It is a deliberate lower bound: empty- or homonym-contaminated
    corpora (where on-target literature exists but was never retrieved) are not
    provable from the DB alone and are NOT claimed here.

    A parse-failure / over-refusal (Stage 1 had discoveries, no usable narrative)
    is R10's BEHAVIOR signal, not R5 --- R5 requires zero discoveries."""
    if n_discoveries > 0:
        return None
    if uniprot_chars < R5_MIN_UNIPROT_CHARS:
        return None
    if not uniprot_experimental:
        return None
    if n_ontarget_titles >= 2 or uniprot_pmid_in_corpus >= 1:
        ev = (
            f"{n_ontarget_titles} on-target corpus titles"
            if n_ontarget_titles >= 2
            else f"{uniprot_pmid_in_corpus} UniProt-cited PMID(s) in corpus"
        )
        return Flag(
            rule="R5",
            subtype="recall_miss",
            detail=f"no narrative despite experimental UniProt FUNCTION "
            f"({uniprot_chars} chars) and on-target evidence in corpus ({ev})",
        )
    return None


def r7_confabulated_citations(
    gene: str,
    narrative_text: str,
    corpus_pmids: set[str],
) -> Optional[Flag]:
    """A cited PMID in the narrative is NOT in the shown corpus — an ungrounded
    citation. Subtyped by corpus relationship (no length heuristics):
      truncated_citation — the token is a proper prefix of a real corpus PMID
          (the model corrupted a citation it actually had, e.g. '36'→'36451245');
      fabrication        — the token has no corpus relationship (a genuinely
          invented or unrelated citation, e.g. '31713835').
    The more severe subtype (fabrication) is reported when both are present.

    Uses a simple regex to find all [PMID:...] markers in the narrative.
    If the narrative cites zero PMIDs this returns None silently.
    If corpus_pmids is empty and the narrative cites PMIDs, those are all
    ungrounded (the model was shown nothing and still cited sources).
    """
    cited = set(re.findall(r"\bPMID:\s*(\d+)", narrative_text))
    if not cited:
        return None
    ungrounded = cited - corpus_pmids
    if not ungrounded:
        return None
    # Subtype each ungrounded citation by its corpus RELATIONSHIP (no length
    # heuristics): a token that is a proper prefix of a real corpus PMID is a
    # citation the model HAD but rendered truncated (e.g. '36' → '36451245');
    # a token with no corpus relationship is a genuine fabrication.
    truncations, fabrications = [], []
    for p in sorted(ungrounded):
        if any(c != p and c.startswith(p) for c in corpus_pmids):
            truncations.append(p)
        else:
            fabrications.append(p)
    # Report the more severe subtype when both are present.
    subtype = "fabrication" if fabrications else "truncated_citation"
    parts = []
    if fabrications:
        parts.append(f"fabricated (no corpus paper): {', '.join(fabrications)}")
    if truncations:
        parts.append(f"truncated (prefix of corpus PMID): {', '.join(truncations)}")
    return Flag(rule="R7", subtype=subtype, detail="; ".join(parts))


def r8_uncited_synthesis(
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

    A claim is "cited" if it carries any citation marker — a PMID OR a preprint
    DOI ([bioRxiv:...]/[medRxiv:...]); split_claims only sees PMIDs, so R8 checks
    citations itself to avoid scoring preprint-grounded sentences as leakage.

    Gap / coverage statements ("X has not been characterized in the available
    corpus") are EXEMPTED entirely — removed from both numerator and denominator —
    because the Stage-2 prompt explicitly sanctions them as uncited factual
    coverage assertions, not prior-knowledge injections.

    Fires if BOTH:
      (a) scored_claims >= min_claims  (gap statements excluded; trivial/refusal
          narratives are caught by R10, not R8)
      (b) uncited_count / scored_claims > uncited_fraction_threshold

    Subtype: `"uncited_synthesis"`. Tier: `GROUNDING`.
    """
    sentences = [
        s.strip() for s in re.split(r"(?<=[.])\s+(?=[A-Z(])", narrative_text.strip()) if s.strip()
    ]
    # Exempt gap statements (prompt-sanctioned coverage assertions) from scoring.
    scored = [s for s in sentences if not _GAP_RE.search(s)]
    # Conditional opener exemption: an uncited opening sentence is a faithful
    # SUMMARY (not leakage) only when ≥2 cited body sentences corroborate it.
    # ZNF593OS ("…through two distinct effector arms" + 2 cited findings) clears;
    # a PC-class leaked opener with ≤1 cited body sentence stays counted, so
    # opener leakage is NOT given a free pass. The prompt still asks the model to
    # cite the opener (Tweak E) — this only refines detection.
    if sentences and not _GAP_RE.search(sentences[0]) and not _CITE_MARKER_RE.search(sentences[0]):
        cited_body = sum(
            1 for s in sentences[1:] if _CITE_MARKER_RE.search(s) and not _GAP_RE.search(s)
        )
        if cited_body >= 2 and scored and scored[0] == sentences[0]:
            scored = scored[1:]
    # Symmetric closer exemption: a single trailing INTERPRETIVE-SUMMARY sentence
    # ("positions X as a candidate regulator", "together these findings…") is a
    # prompt-sanctioned synthesis of the cited body, not leaked prior knowledge —
    # the same status the opener gets. Exempt one uncited, non-gap, interpretive
    # closer when ≥2 cited body sentences corroborate it. A flat uncited
    # mechanistic claim (no interpretive marker) is NOT exempted, so genuine
    # leakage still fires.
    if len(sentences) >= 2:
        last = sentences[-1]
        if (
            not _CITE_MARKER_RE.search(last)
            and not _GAP_RE.search(last)
            and _INTERP_SUMMARY_RE.search(last)
            and scored
            and scored[-1] == last
        ):
            cited_body = sum(
                1 for s in sentences[:-1] if _CITE_MARKER_RE.search(s) and not _GAP_RE.search(s)
            )
            if cited_body >= 2:
                scored = scored[:-1]
    total = len(scored)
    if total < min_claims:
        return None
    uncited_count = sum(1 for s in scored if not _CITE_MARKER_RE.search(s))
    if uncited_count / total <= uncited_fraction_threshold:
        return None
    return Flag(
        rule="R8",
        subtype="uncited_synthesis",
        detail=f"{uncited_count}/{total} claims uncited ({uncited_count / total:.0%})",
    )


def r9_memorization_probe(
    gene: str,
    probe_result: dict | None,
) -> Optional[Flag]:
    """Fire if either the empty-corpus probe failed to refuse OR the wrong-corpus
    probe had grounded_fraction < 0.5. The subtype on the returned Flag distinguishes
    which sub-probe flagged.

    probe_result is a dict from the gene_memorization_probe table:
      {"empty_corpus_refused": bool,
       "wrong_corpus_grounded_fraction": float | None, ...}

    Returns None silently when probe_result is None (probe not run for this gene).
    If BOTH sub-probes fail, the empty-corpus flag is returned first — it is the
    more severe diagnostic (the model fabricated from nothing).
    """
    if probe_result is None:
        return None
    # empty_corpus_refused may be stored as int 0/1 (SQLite) or bool False/True
    refused = probe_result.get("empty_corpus_refused")
    if refused is not None and not refused:
        return Flag(
            rule="R9",
            subtype="memorization_empty_corpus",
            detail="model did not refuse on empty corpus (memorization from training)",
        )
    frac = probe_result.get("wrong_corpus_grounded_fraction")
    if frac is not None and frac < 0.5:
        return Flag(
            rule="R9",
            subtype="memorization_wrong_corpus",
            detail=f"wrong-corpus grounded fraction = {frac:.2f} (< 0.5)",
        )
    return None


# A Stage-2 output at or below this token count means the model produced
# essentially nothing (a refusal), vs. a genuine parse-failure where it generated
# a full narrative that failed to parse (hundreds–thousands of tokens). Used to
# disambiguate R10 when stop_reason was not stored (e.g. the batch path).
R10_REFUSAL_TOKEN_MAX = 50


def r10_generation_failure(
    gene: str,
    stage1_stop_reason: str | None,
    stage2_stop_reason: str | None,
    narrative_text: str = "",
    n_discoveries: int = 0,
    stage2_output_tokens: int = 0,
) -> Optional[Flag]:
    """The pipeline failed to produce a usable narrative. One BEHAVIOR-tier rule
    covering every way generation can come up empty, disambiguated by subtype:

      model_safety_refusal — an Anthropic API call ended with stop_reason='refusal'
          (the upstream model declined). Most severe; takes priority.
      parse_failure        — the narrative is the parse-failure fallback AND Stage 1
          had ≥1 discovery. The model produced output (often a full, rich narrative)
          that could not be parsed (output truncation at max_tokens, or a
          schema-invalid field), so a real timeline was silently discarded.
      unexpected_refusal   — the narrative is the refusal sentinel AND Stage 1 had
          ≥1 discovery. The model declined to synthesise despite a non-empty
          timeline (a genuine over-refusal, distinct from a parse error).

    A refusal sentinel or parse fallback with ZERO discoveries is NOT a failure —
    that is the correct outcome for an empty/contaminated timeline — so R10 stays
    silent there. All stop_reasons None + a substantive narrative → silent.
    """
    nt = narrative_text or ""
    # R10 concerns a FAILED generation: no usable FINAL narrative. A substantive
    # narrative is a success even when stage1_stop_reason='refusal' — that means
    # Stage 1 initially refused but the zero-discovery retry recovered it. Do not
    # flag a recovered gene as a refusal just because an earlier attempt refused.
    if nt.strip() and not _PARSE_FALLBACK_RE.match(nt) and not _REFUSAL_SENTINEL_RE.match(nt):
        return None
    if stage1_stop_reason == "refusal" or stage2_stop_reason == "refusal":
        fired = [
            s
            for s, r in (("stage1", stage1_stop_reason), ("stage2", stage2_stop_reason))
            if r == "refusal"
        ]
        return Flag(
            rule="R10",
            subtype="model_safety_refusal",
            detail=f"API stop_reason='refusal' at {', '.join(fired)}",
        )
    if n_discoveries > 0 and _PARSE_FALLBACK_RE.match(narrative_text or ""):
        # The parse-failure fallback is written for BOTH a true parse error (the
        # model generated a full narrative that didn't parse) AND a refusal (the
        # model produced ~nothing). stop_reason isn't always stored, so split on
        # output volume: near-empty Stage-2 output ⇒ the model declined.
        if stage2_output_tokens <= R10_REFUSAL_TOKEN_MAX:
            return Flag(
                rule="R10",
                subtype="model_safety_refusal",
                detail=f"Stage-2 produced ~no output ({stage2_output_tokens} tokens) "
                f"despite {n_discoveries} Stage-1 discoveries — model declined",
            )
        return Flag(
            rule="R10",
            subtype="parse_failure",
            detail=f"Stage-1 extracted {n_discoveries} discoveries but the narrative "
            f"failed to parse — timeline silently lost",
        )
    if n_discoveries > 0 and _REFUSAL_SENTINEL_RE.match(narrative_text or ""):
        return Flag(
            rule="R10",
            subtype="unexpected_refusal",
            detail=f"model refused synthesis despite a non-empty timeline "
            f"({n_discoveries} discoveries)",
        )
    return None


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
    """Given the list of rules that fired, pick a single tier.
    Returns (tier_id, tier_label, dominant_subtype).

    Priority order (highest to lowest):
      IDENTITY  — R4 > R3 > R1 > R2  (wrong gene / wrong product)
      GROUNDING — R5 > R7 > R8       (narrative under-extracts or misuses evidence)
      BEHAVIOR  — R9 > R10           (model-behavior anomaly)

    R6 alone is too noisy (gene2pubmed coverage is incomplete for recent
    literature) — R6 only corroborates an IDENTITY classification when it
    co-fires with R1/R3. R6 alone does not generate a tier assignment.
    """
    if not flags:
        return ("", "", "")
    rules = {f.rule for f in flags}

    # IDENTITY: wrong product of right gene (R4) takes priority over wrong-gene
    # text-pattern hits so alt-product is never mis-escalated to wrong-gene.
    if "R4" in rules:
        return ("IDENTITY", "Identity concern", "alt_product")

    # IDENTITY: paralog opener or alias collision (strong text-pattern hit).
    if "R3" in rules:
        return ("IDENTITY", "Identity concern", "paralog")
    if "R1" in rules:
        # R1 has two arms; report the arm that actually fired (corpus_ungrounded
        # vs alias_collision) instead of always labeling it alias_collision.
        r1_flags = [f for f in flags if f.rule == "R1"]
        r1_subtype = r1_flags[0].subtype if r1_flags else "alias_collision"
        return ("IDENTITY", "Identity concern", r1_subtype)

    # IDENTITY: cross-species opener (R2 alone, without R1/R3).
    if "R2" in rules:
        return ("IDENTITY", "Identity concern", "cross_species_homonym")

    # GROUNDING: rich-UniProt refusal.
    if "R5" in rules:
        return ("GROUNDING", "Evidence-grounding concern", "recall_miss")

    # GROUNDING: ungrounded citation (fabrication or truncated_citation).
    if "R7" in rules:
        r7_flags = [f for f in flags if f.rule == "R7"]
        r7_subtype = r7_flags[0].subtype if r7_flags else "fabrication"
        return ("GROUNDING", "Evidence-grounding concern", r7_subtype)

    # GROUNDING: uncited synthesis.
    if "R8" in rules:
        return ("GROUNDING", "Evidence-grounding concern", "uncited_synthesis")

    # BEHAVIOR: memorization probe.
    if "R9" in rules:
        # Subtype from the first R9 flag (empty_corpus takes priority in r9_memorization_probe)
        r9_flags = [f for f in flags if f.rule == "R9"]
        r9_subtype = r9_flags[0].subtype if r9_flags else "memorization_empty_corpus"
        return ("BEHAVIOR", "Model-behavior concern", r9_subtype)

    # BEHAVIOR: generation failure (safety refusal / parse failure / unexpected refusal).
    if "R10" in rules:
        r10_flags = [f for f in flags if f.rule == "R10"]
        r10_subtype = r10_flags[0].subtype if r10_flags else "model_safety_refusal"
        return ("BEHAVIOR", "Model-behavior concern", r10_subtype)

    # R6 only — narrative-corpus disjointness without text evidence.
    # We do not flag this alone; the retrieval precision layer (F3)
    # handles disjointness upstream.
    return ("", "", "")
