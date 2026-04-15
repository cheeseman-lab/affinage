# Affinage — Prompt Reference

Two-stage LLM pipeline for mechanistic gene annotation. Papers are pre-fetched by Paperclip (free) and ranked by citation count; Claude reads and synthesizes.

## Pipeline Overview

```
Stage 0: Paperclip + Citations + Prefetch (free, ~10s/gene)
  ├── paperclip search "{gene}" → papers per search term
  ├── paperclip search "{alias}" → parallel for each alias
  ├── (short genes ≤4 chars: also search "{gene} protein" + UniProt full name)
  ├── PubMed elink → citation counts for all PMIDs
  ├── Rank: peer-reviewed first, then by citation count descending
  ├── UniProt REST → accession, name, length, mass, function, localization
  ├── HGNC REST → gene aliases and previous symbols
  ├── DepMap 24Q2 → dependency classification + cell line counts
  ├── OpenCell → localization + top interactors (IP-MS)
  ├── HPA → subcellular localization
  └── OMIM via NCBI → disease entries
  All external data disk-cached in .cache/ — download once, reuse.

Stage 1: Sonnet 4.6 reads corpus → Timeline ($0.04/gene)
  Input:  ~20-80 paper abstracts (ranked by citations) + all prefetch metadata
  Output: JSON with discoveries + one-sentence current_model
  Retry:  If 0 discoveries from >5 papers, retry once with relaxed prompt

Stage 2: Opus 4.6 synthesizes → Narrative ($0.12-0.26/gene)
  Input:  Timeline + prefetch data (structured)
  Output: JSON with open_model (consensus) + teleology (causal story)
```

---

## Stage 0 — Paper Retrieval & Ranking

No LLM calls. Pure data fetching. Runs before any Claude API call.

### Search strategy

For each gene, we run parallel `paperclip search` calls — one per search term:

```
Terms: [GENE_SYMBOL] + [up to 3 HGNC aliases]
       + (if gene ≤4 chars: "{gene} protein" + UniProt full_name)

Example for CDCA3:
  paperclip search "CDCA3" -n 25 --source biorxiv,pmc
  paperclip search "TOME-1" -n 25 --source biorxiv,pmc
  paperclip search "GRCC8"  -n 25 --source biorxiv,pmc

Example for PML (short name, ambiguous):
  paperclip search "PML" -n 25 --source biorxiv,pmc
  paperclip search "PML protein" -n 25 --source biorxiv,pmc
  paperclip search "Promyelocytic leukemia protein" -n 25 --source biorxiv,pmc
```

Results are deduplicated by paper ID across all search terms.

**Source filter:** `--source biorxiv,pmc` excludes medRxiv (clinical trials, epidemiology) to reduce noise.

**Why aliases?** Genes are frequently renamed. CDCA3 was originally published as TOME-1 (2003). Without alias search, founding mechanistic papers would be missed.

### Citation count ranking

After fetching papers, we query PubMed E-utilities (`elink` with `pubmed_pubmed_citedin`) to get citation counts for all PMIDs. Papers are then sorted:

1. Peer-reviewed papers first (have PMIDs)
2. Within each group, sorted by citation count descending

This ensures foundational papers (often 100+ citations) appear at the top of the corpus. Preprints (no PMID) sort to the bottom.

### Corpus formatting

Papers are formatted as numbered entries with citation info:

```
RETRIEVED PAPERS FOR CDCA3 (PubMed Central + bioRxiv):
Total: 60 papers

[1] Cell Division Cycle Associated Protein 3... (2003) — 312 citations
    Authors: Ayad NG...
    Source: pmc | PMID:12345678
    Abstract: ...

[15] Novel role of CDCA3 in... (2024) — PREPRINT (0 citations)
    Authors: ...
    Source: biorxiv | ID:bio_4f78753a6feb
    Abstract: ...
```

### Zero-discovery retry

If Stage 1 returns 0 discoveries from a corpus with >5 papers, the pipeline automatically retries once with a relaxed prompt addendum asking the model to include findings even if mechanistic detail is limited. This catches cases where the strict mechanistic filter was too aggressive (e.g., MARS1).

### Typical yields

| Gene type | Papers retrieved | Mechanistic (Stage 1 output) |
|-----------|-----------------|------------------------------|
| Well-studied (RHOA, CDC20) | 50-80 | 14-16 discoveries |
| Moderately studied (KCTD10, TRIM11) | 40-60 | 6-7 discoveries |
| Poorly characterized (GPATCH8) | 20-60 | 0 discoveries |

---

## Stage 1 Prompt — Sonnet (Literature → Timeline)

**Role:** Extract mechanistic discoveries from a corpus of paper abstracts.

**System prompt:**

```
You are extracting a timeline of mechanistic discoveries from a corpus of papers about a gene.

You will receive:
  1. Pre-fetched metadata (UniProt, DepMap, OpenCell, etc.) — treat as ground truth.
  2. A corpus of paper abstracts retrieved for this gene.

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

Many papers in the corpus will be irrelevant — skip them silently.

IMPORTANT RULES:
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

  confidence_rationale: one phrase. E.g. "Tier 1 — reconstituted in vitro, replicated"

CITATION RULE:
- For PMC papers: use the PMID (e.g. "12345678").
- For preprints: use the paper ID exactly as shown (e.g. "bio_4f78753a6feb").
- Never fabricate identifiers. If a paper has no PMID, use its ID: prefix from the corpus.

PAPER PRIORITIZATION:
- Papers are listed peer-reviewed first, then by citation count.
- Highly-cited papers (>100 citations) are likely foundational — pay special attention
  to these as they often describe the original discovery of a gene's function.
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
```

---

## Stage 2 Prompt — Opus (Timeline → Narrative)

**Role:** Synthesize a discovery timeline into a mechanistic narrative with epistemic gaps.

**System prompt:**

```
You are a molecular biology reviewer synthesizing a mechanistic narrative for a gene.

You will receive:
  1. A discovery timeline (already filtered to direct experimental evidence).
  2. Pre-fetched database context (UniProt, DepMap, OpenCell, HPA, OMIM).

Produce two outputs.

--- OUTPUT 1: open_model ---
2–3 sentences stating what is mechanistically established RIGHT NOW.
Rules:
- Every claim must cite the PMID(s) that establish it inline, e.g. "[PMID:12345678]".
- Frame as: "this is what it does and this is how we know." State what IS established,
  grounded in the strongest available evidence.
- Do NOT list weak or disputed claims in order to dismiss them. If evidence is weak,
  simply omit it from open_model. The teleology section handles evidence grading.
- Include cellular processes and functional roles, not just molecular interactions.
- If the mechanism is largely uncharacterized, say so directly and briefly.
- Do NOT pad with associations, clinical significance, or expression patterns.
- Tone: authoritative, concise, like a textbook entry written by someone who knows
  the field. No hedging language about individual studies.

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
```

---

## Pre-fetched Data Sources (Stage 0)

All fetched before any LLM call. Never LLM-generated. Disk-cached in `.cache/`.

| Source | Data | Cache | Auth |
|--------|------|-------|------|
| **Paperclip** | Paper abstracts from PMC + bioRxiv (8M+ papers) | per-run | Free, OAuth |
| **PubMed elink** | Citation counts per PMID | per-run | Free, no key |
| **UniProt** (Swiss-Prot) | Accession, name, length, mass, function, localization | `.cache/genes/{GENE}.json` | Free |
| **HGNC** | Current aliases, previous gene symbols | `.cache/genes/{GENE}.json` | Free |
| **DepMap** (latest via portal API) | Chronos scores, dependency classification, cell line counts | `.cache/depmap_gene_summary.csv` | Free |
| **OpenCell** (Cho 2022) | Subcellular localization (1,310 proteins), IP-MS interactors | `.cache/opencell_*.csv` | Free |
| **HPA** (v23) | Subcellular localization (13,141 genes) | `.cache/hpa_subcellular.tsv.zip` | Free |
| **OMIM** via NCBI | Disease entries (MIM IDs + titles) | `.cache/genes/{GENE}.json` | Free (3 req/s) |

### DepMap setup

Run the one-time summary builder to download and classify genes:

```bash
python scripts/build_depmap_summary.py                                # latest release
python scripts/build_depmap_summary.py --release "DepMap Public 26Q1" # specific release
python scripts/build_depmap_summary.py --skip-selective               # CE only (fast)
```

Downloads three files from depmap.org via the portal API (~800MB total):
- CRISPRGeneEffect.csv (Chronos scores)
- CRISPRGeneDependency.csv (probability of dependency)
- CRISPRInferredCommonEssentials.csv (official common essential list)

Produces `.cache/depmap_gene_summary.csv` with columns: `gene, mean_chronos, median_chronos, std_chronos, n_cell_lines, n_dependent, dependency_fraction, common_essential, strongly_selective, classification`. Common Essential uses the official DepMap list; Strongly Selective uses a skew-normal likelihood ratio test (>=100x more likely than normal).

---

## Design Decisions

**Why Paperclip instead of PubMed MCP?**
The original pipeline used Anthropic's MCP proxy to call PubMed from within the Claude API call. This was unreliable (504 errors above ~15 tool calls) and expensive ($1+/gene due to tool call token overhead). Paperclip fetches papers for free outside the API call, then Claude reads the pre-fetched corpus — no tool calls, no 504s, $0.04/gene.

**Why citation ranking?**
Paperclip's keyword search returns papers by relevance (BM25 + vector), which biases toward recent work. Citation counts from PubMed elink surface foundational papers (often 100+ citations) that would otherwise be buried. Peer-reviewed papers sort before preprints.

**Why two stages instead of one?**
Stage 1 (Sonnet) extracts structured data from a large corpus — a reading task. Stage 2 (Opus) synthesizes a narrative with epistemic judgments — a reasoning task. Splitting them keeps each prompt focused and allows different models optimized for each task.

**Why positive framing in open_model?**
Early versions listed weak claims in order to dismiss them ("The claim that X regulates Y rests on a single knockdown and should not be treated as established"). PI feedback: this is distracting, adds credence to weak claims by naming them, and risks angering authors. The current approach: open_model states what IS known; weak evidence is simply omitted. The teleology section handles evidence grading with concrete gap statements.

**Why "preponderance of evidence" instead of paper counting?**
The original system used binary replication (Strong: ≥2 labs; Weak: 1 lab). PI feedback: a single rigorous Cell paper with reconstitution + mutagenesis + structure is more compelling than three papers copying a weak Co-IP. The current system evaluates evidence quality, not quantity.

**Why promote KD/KO to Tier 2?**
The original tier system placed KD/OE phenotypes in Tier 4 (weakest). PI feedback: a clean knockout with a defined cellular phenotype is often the most important functional evidence. KD/KO with defined phenotype is now Tier 2; KD/OE without pathway placement remains Tier 3.

**Why disk caching?**
The original pipeline re-downloaded DepMap, OpenCell, and HPA data on every run. These datasets update quarterly at most. All bulk downloads are now cached to `.cache/` on first download and reused on subsequent runs. Per-gene API calls (UniProt, OMIM, HGNC) are cached to `.cache/genes/{GENE}.json`.

---

## Known Limitations

1. **Paperclip PMC coverage:** Paperclip indexes 8M+ papers from PMC + bioRxiv, but coverage is incomplete for some older papers. Some pre-2010 papers are indexed, others are not (e.g., HJURP founding papers from 2009 are missing despite being in PMC). Citation ranking helps surface older papers that are present, but cannot find papers absent from the index.

2. **Paperclip export cap:** `paperclip results --save` exports a maximum of 20 papers per search, regardless of the `-n` parameter. With 4 search terms, this yields up to ~80 deduplicated papers. Paperclip SQL (`paperclip export`) can retrieve up to 1,000 rows but is not yet integrated into the pipeline.

3. **Abstract-only extraction:** Stage 1 reads abstracts, not full text. Some mechanistic details are only in results/methods sections.

4. **Well-studied genes:** Genes like RHOA (16 discoveries) and CDC20 (14) produce long timelines. Stage 2 consolidates >10 discoveries into fewer teleology steps.

5. **Uncharacterized genes:** Genes with no mechanistic literature (e.g. GPATCH8) correctly return 0 discoveries after retry and "mechanism remains uncharacterized."

---

## Cost

| Stage | Model | Typical cost/gene |
|-------|-------|------------------|
| 0 (Paperclip + citations + prefetch) | — | Free |
| 1 (Sonnet 4.6) | claude-sonnet-4-6 | $0.02–0.08 |
| 2 (Opus 4.6) | claude-opus-4-6 | $0.08–0.29 |
| **Total** | — | **$0.12–0.35/gene** |

18-gene full run: ~$4.00 (batch API: ~$2.00 at 50% discount).
