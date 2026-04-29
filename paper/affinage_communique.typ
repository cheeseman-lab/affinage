#set page(
  paper: "us-letter",
  margin: (x: 0.85in, y: 0.85in),
  numbering: "1",
  number-align: center,
)
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true, leading: 0.58em)
#show heading.where(level: 1): set text(size: 11pt, weight: "bold")
#show heading.where(level: 2): set text(size: 10pt, weight: "bold")
#show heading: it => block(above: 0.95em, below: 0.4em, it)
#show figure.caption: it => text(size: 8.5pt, it)
#show raw: set text(font: "DejaVu Sans Mono", size: 8.8pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[Affinage: a genome-scale, mechanism-grounded gene annotator]
  #v(0.3em)
  #text(size: 10pt)[Matteo Di Bernardo]
  #v(0.05em)
  #text(size: 9pt, style: "italic")[Whitehead Institute for Biomedical Research / Massachusetts Institute of Technology]
  #v(0.1em)
  #text(size: 9pt)[#link("mailto:matteo.dibernardo@gmail.com")[matteo.dibernardo\@gmail.com]]
  #v(0.1em)
  #line(length: 30%, stroke: 0.4pt)
  #v(-0.2em)
]

// Wide figure spans both columns at the top of the page.
#[
  #place(
    top + center,
    scope: "parent",
    float: true,
    figure(
      image("fig1_length.png", width: 100%),
      caption: [*Affinage extends per-gene description coverage relative to UniProt.*
      (A) Marginal distributions of UniProt curated function-field length and Affinage `open_model` length, one observation per gene; both axes log-scaled.
      (B) Per-gene comparison; each point is one of 19,291 annotated genes (subsampled for clarity), dashed line is $y = x$. The shaded region (5,255 genes, 27 % of the genome) marks the coverage gap where UniProt has fewer than 200 characters of curated function and Affinage produces ≥ 500 characters of synthesized narrative.],
    ),
  )
]

#show: rest => columns(2, gutter: 0.5cm, rest)

== Abstract

Reference protein-function databases such as UniProt are slow to integrate
mechanism papers and frequently lag the literature by years. Affinage is
an LLM-driven annotator that produces, for any human protein-coding gene,
a PMID-anchored discovery timeline, a synthesized mechanistic narrative,
and a structured mechanism profile (molecular activity, localization,
pathway, named partners). The system reads only literature surfaced by
title-restricted PubMed search plus bioRxiv preprints, and never sees
UniProt or other reference function text during synthesis. Applied to
the full HGNC protein-coding universe (19,296 genes) on 2026-04-28/29
with Claude Sonnet 4.6 (Stage 1) and Claude Opus 4.6 (Stage 2) at
Anthropic batch rates, Affinage produced 259,165 discoveries, 173,901
teleology statements, and 17,320 structured mechanism profiles at a
total cost of \$3,887 (\$0.20 per gene) in ~19 hours. For 27 % of the
genome (5,255 genes), Affinage produces a substantive narrative where
UniProt's curated function field is empty or under 200 characters. We
illustrate the resource with one extreme case (INF2, an 80-character
UniProt entry vs. a 1,479-character mechanistic narrative), one
recently deorphaned scaffold (VIRMA, formerly KIAA1429), and a
population view across five genes whose foundational papers span
both top-tier journals and high-citation venues outside that tier.

== Introduction

Genome-scale interpretation of functional-genomics screens, GWAS
loci, and drug-target candidates depends on a current,
mechanism-rich account of every gene. UniProt remains the
field-standard reference but is constrained by manual curation:
well-studied proteins receive multi-year review cycles, while recently
deorphaned genes and proteins whose mechanisms have been overturned by
recent structural or loss-of-function studies often retain stale or
minimal entries. The same limitation applies to OMIM, where disease
links accumulate faster than mechanism descriptions are updated, and
to GO, whose abstraction layer cannot capture the substrate,
structural, or post-translational detail needed to reason about a
particular gene.

Large language models offer a path to bridge this gap, provided two
problems are addressed: hallucination, and provenance. Affinage is
designed around both. The system reads only literature surfaced from
PubMed and bioRxiv, extracts mechanism in a PMID-anchored discovery
schema, and only then synthesizes a narrative that consumes the
timeline and nothing else — never UniProt, OMIM, or any external
function description. The resulting `open_model` is a pure function
of the published literature, with citations preserved per clause, and
a parallel `teleology` layer makes the _why_ of each finding and the
unresolved questions at the time of publication explicit.

== Methods

For each gene, Affinage runs a four-step pipeline. _Stage 0 (corpus
assembly)_ uses PubMed E-utilities title-restricted search across the
canonical symbol plus HGNC aliases (previous and current),
augmented with bioRxiv/medRxiv preprints via Europe PMC; abstracts
are ranked peer-reviewed-first and then by NIH iCite citation count.
_Stage 1 (extraction)_ feeds the ranked corpus to Claude Sonnet 4.6,
which emits a strictly typed JSON timeline of discoveries — each with
year, finding, method, journal, two-axis confidence (method tier ×
evidence preponderance), and supporting PMIDs. Genes returning zero
discoveries from a non-empty corpus are re-run synchronously with a
relaxed prompt that admits loss-of-function phenotypes alongside
biochemical proof. _Stage 2 (synthesis)_ feeds the timeline _alone_
to Claude Opus 4.6, which emits three artifacts: a declarative
`open_model` paragraph, a per-decision `teleology` block with explicit
gaps, and a structured `mechanism_profile` mapping the gene onto
controlled vocabularies for molecular activity, localization, pathway,
named complexes, and named partners. A separate `prefetch_data` bundle
(UniProt, DepMap, OpenCell, HPA tissue specificity, HGNC, AlphaFold)
is attached to each record for the viewer but is _never_ shown to the
LLM, so the narrative cannot paraphrase upstream databases.

For genome-scale execution we chunk `genes.txt` into batches of
≤ 2,000 genes — Anthropic's batch payload limit at ~256 MB constrains
chunk size at the observed mean of ~80 KB/gene of formatted prompt.
Chunks run sequentially through prefetch → Stage 1 batch → sync
retry → Stage 2 batch → SQLite upsert → viewer rebuild. Prefetched
corpora are disk-cached so partial reruns do not re-hit PubMed.
Failures (NCBI 5xx, Stage 2 parse error) are logged per gene and the
run continues. Costs reported here are at Anthropic's batch rate
(50 % of on-demand).

== Results

Affinage processed 19,291 of 19,296 HGNC protein-coding genes
(99.97 %) in ~19 h wall time at \$0.2015 per gene mean (median
\$0.186, p95 \$0.41). Five genes failed: three protocadherin cluster
sentinels (`PCDHA@`, `PCDHB@`, `PCDHG@`) violating Anthropic's
`custom_id` regex, and two transient NCBI 5xx prefetch errors. The
output database contains 259,165 mechanism discoveries (median 10
per gene, mean 13.4, max 67), 173,901 teleology statements, and
17,320 mechanism profiles (89.8 % of annotated genes). Of all
discoveries, 79,212 (31 %) cite literature from 2020 or later
(Figure 2), indicating that the system is surfacing — not just
rehashing — recent biology.

Of the annotated genes, 2,631 (13.6 %) have an empty UniProt function
field and 5,047 (26.2 %) have fewer than 200 characters; for 5,255
genes (27.2 % of the genome) Affinage produces a substantive
`open_model` of ≥ 500 characters where UniProt has under 200 (Figure
1). The distribution of discoveries per gene is long-tailed:
24 % of genes accumulate ≥ 20 discoveries each — the well-studied
core — while 16 % return fewer than five, where Stage 2 emits a
literature-faithful "limited mechanism evidence" narrative rather
than fabricating detail.

#figure(
  image("fig2_recency.png", width: 100%),
  caption: [*Discovery year distribution.* All 259,165 mechanism
  discoveries by publication year. Bars from 2020 onward (red) account
  for 31 % of the timeline; the system is surfacing recent biology
  rather than only foundational work.],
) <fig:recency>

== Case 1: INF2

UniProt's reviewed function for INF2 is 80 characters: _"Severs actin
filaments and accelerates their polymerization and depolymerization."_
The Affinage `open_model` is 1,479 characters and synthesizes 41
PMID-anchored discoveries spanning 2009–2026. The narrative resolves
INF2 as a multi-functional formin with two isoforms — an ER-anchored
CAAX form that drives Drp1-dependent mitochondrial fission at
ER–mitochondria contact sites, and a non-CAAX form required for Golgi
integrity — activated by Ca²⁺/calmodulin binding to its N-terminal
helix and held autoinhibited by both monomeric-actin buffering through
profilin/thymosin and a CAP/lysine-acetylated-actin complex engaging
the DID. INF2 cross-inhibits the mDia formins through direct DID–DAD
contact, coupling its activation state to MRTF–SRF transcription, and
stabilizes detyrosinated microtubules via IQGAP1 scaffolding. The
autosomal-dominant FSGS and Charcot-Marie-Tooth mutations clustered
in the DID act through gain-of-function: they release autoinhibition,
producing uncontrolled actin polymerization, MRTF-SRF reprogramming,
and nephrin mistrafficking. None of this layered mechanism is present
in the UniProt entry.

Beyond the narrative, the teleology layer flags the question that
each historical step was meant to answer and the questions that
remained open. The 2009 FSGS-linkage discovery, for example, is
annotated with the gap _"Functional proof that DID mutations cause
gain-of-function (vs. loss-of-function) was not yet provided"_ — a
gap that subsequent 2024–2025 entries explicitly resolve. UniProt
provides neither this temporal structure nor the cell-type-specific
mechanism detail.

== Case 2: VIRMA / KIAA1429

VIRMA, formerly KIAA1429, is a textbook recently mechanistically
resolved gene. Of its 46 Affinage discoveries, 41 cite papers from
2020 or later, reflecting the post-2020 expansion of m6A-mRNA
biology. UniProt's 682-character function entry correctly identifies
VIRMA as a WMM complex component that recruits METTL3/METTL14 and
biases m6A deposition to 3'UTRs near stop codons, but stops there.
The Affinage `open_model` adds the coupling between
VIRMA-directed m6A deposition and alternative polyadenylation through
direct association with CPSF5/CPSF6, the reader-interpretation layer
in which YTHDF1/2, YTHDC1, IGF2BP2/3, HuR, and HNRNPC each impose
distinct downstream fates on VIRMA-installed marks, a
catalytic-independent RNA-stabilization activity of VIRMA itself, and
three regulatory post-translational modifications — BRAF-mediated
phosphorylation triggering cytoplasmic relocalization, TIP60-mediated
acetylation, and AARS2-mediated lactylation at K1713 — none of which
are mentioned in the current UniProt entry. The recurring pattern is
that *UniProt captures the validated core function as of its last
curation*, while Affinage layers on the regulatory,
substrate-specificity, partner, and PTM detail accumulated in
mechanism papers since.

== Case 3: a population view of recently deorphaned genes

The discovery timeline, journal annotation, and citation counts that
Affinage assembles per gene make it possible to surface deorphan
stories at scale. Two patterns recur. The first is a recent
_Cell_/_Nature_/_Science_ paper that names a previously
placeholder-symbol gene as the molecular driver of a major pathway.
The second — harder to surface from any single ranking — is an older
or lower-impact-journal paper whose citation trajectory makes it
foundational despite the venue. Because Affinage prioritizes by NIH
iCite citation count rather than by journal name, both patterns
appear in the discovery layer of the same database.

The Nature 2019 paper that deorphaned _AMID_ (now _AIFM2_) as a CoQ
oxidoreductase and the parallel-to-GPX4 ferroptosis suppressor at
plasma-membrane and lipid-droplet sites accumulated 2,919 iCite
citations and ranks first in AIFM2's discovery corpus; UniProt has
since caught up here, but the temporally ordered timeline still
situates the modern FSP1 mechanism against the earlier
"AMID/Apoptosis-inducing factor homolog" framing in a way the static
function field cannot. The Nature 2018 papers describing the
_shieldin_ complex (≥ 500 citations each) co-deorphaned _C20orf196_
(now _SHLD1_) and _FAM35A_ (now _SHLD2_) as the 53BP1-downstream
end-protection complex that drives non-homologous end-joining over
homologous recombination; UniProt's SHLD1 entry is 405 characters,
Affinage's 1,209 characters and includes the immunoglobulin
class-switch role and BRCA1-context synthetic lethality. The Nature
2020 paper on the OMA1–DELE1–HRI pathway (504 citations) renamed
_KIAA0141_ to _DELE1_ and assigned it the role of mitochondrial-stress
relay activating the cytosolic integrated stress response.

For the second pattern, the foundational paper for _DGCR8_ (formerly
_C22orf12_) is the Genes & Development 2004 paper on the
Drosha–DGCR8 microprocessor (1,645 citations) — not a journal that a
journal-name filter would surface, but landmark for microRNA biogenesis.
Affinage's citation-ranked corpus places it ahead of more recent
reviews and propagates the dimeric heme-binding mechanism through 33
discoveries spanning 2004–2025. Similarly, the foundational paper for
_EGLN1_ (formerly _C1orf12_, now also known as _PHD2_) is in JBC 2004
(901 citations) on differential PHD1/2/3 function, and Affinage's
narrative centers the cellular-oxygen-sensor role in its first
sentence — where a UniProt entry that opens at "Egl nine homolog 1"
can hide it.

== Three readable layers: narrative, teleology, mechanism profile

Each gene record exposes three layers a reader can navigate. The
`open_model` paragraph is the dense, declarative synthesis described
above — the closest analog to a UniProt function field, but with
per-clause PMIDs and the recent biology integrated. The `teleology`
block is a per-decision record of what each discovery established
and what remained unresolved (`gaps`). For INF2, the 2009 entry
establishing ER localization explicitly notes that "How autoinhibition
is relieved by upstream signals was unknown"; a 2024 entry then
closes that gap with the Ca²⁺/calmodulin activation mechanism. In
effect, the teleology layer is a structured study guide for each
gene — a sequence of resolved and open questions with the papers
attached — and we expect it to be useful both for graduate training
and for prioritization of mechanistic experiments.

The third layer, `mechanism_profile`, places each gene on
controlled vocabularies. 17,320 of 19,291 genes (89.8 %) carry at
least one molecular-activity term; the median gene has five named
partners and at least one localization term. The top-12 molecular
activity assignments across the genome (Figure 3) are dominated by
broad regulators — _molecular function regulator_ (5,707 genes),
_molecular adaptor_ (3,079), _transcription regulator_ (2,518) — with
_catalytic activity acting on a protein_ (2,247), _DNA binding_
(1,733), and _structural molecule_ (1,703) following. The vocabulary
is GO-derived where appropriate but admits free-text where GO is too
coarse, e.g. for specific kinase or E3-ligase activities. Genome-scale
exploration of this layer — clustering deorphans by partner-set
overlap, asking which mechanism terms are over-represented in a
screen-hit set — is the natural next analysis.

#figure(
  image("fig3_activities.png", width: 100%),
  caption: [*Top molecular-activity assignments.* Counts of genes
  receiving each top-12 GO-derived term across the 17,320 genes
  with a structured mechanism profile.],
) <fig:activity>

== Concordance with UniProt

A direct cross-tabulation of the 19,291 annotated genes against UniProt's curated function field (Figure 4) lets us bound the resource's behavior against the field-standard reference. UniProt empty (0 ch), sparse (\<200 ch), and rich (≥200 ch) entries are crossed with three Affinage outcomes: no Stage 1 discoveries, Stage 2 parse failure, and a substantive narrative. Five cells carry the interpretation. Joint coverage — both resources describe the gene — accounts for 11,347 genes (58.8 % of the genome). Pure Affinage wins, where UniProt has nothing and Affinage produces a narrative, account for 1,666 genes (8.6 %). Affinage upgrades over a sparse UniProt entry add another 4,305 (22.3 %). Concordant orphans, where both agree the literature is thin, account for 961 genes (5.0 %). The cell that warrants direct examination is UniProt-rich and Affinage no-discovery — 247 genes, 1.3 % of the genome.

#figure(
  image("fig4_concordance.png", width: 100%),
  caption: [*Concordance with UniProt curated function.* Rows: UniProt
  function-field length buckets. Columns: Affinage outcomes. Green border
  marks the "pure Affinage win" cell (UniProt empty, Affinage produced a
  narrative). Red border marks the "Affinage no-discovery despite UniProt
  rich" cell — 247 genes, 1.3 % of the genome — examined in the
  Limitations section.],
) <fig:concordance>

We examined those 247 misses by inspecting Stage 1's raw output and the corresponding UniProt evidence basis. The dominant failure mode is upstream of the LLM: gene-symbol collision in PubMed title-search. CASP4 carries the alias `TX` and its 100-paper corpus filled with "TX-TL E. coli toolbox" papers; ATP5IF1 carries the alias `IF1` and pulled in IP-10/IF receptor papers; ACOT8's previous symbol `PTE1` cross-talks with NAP-1 chemokine and C-Nap1 centrosomal literature. In each case Stage 1's raw output explicitly says _"none of the 100 retrieved papers are about [gene]"_ and correctly returns no discoveries — Affinage's discipline is intact, but Stage 0 retrieval handed it a wrong corpus. At least 15 % of the 247 misses are textually self-confirmed corpus-collision cases; 22 % carry an alias of four characters or fewer that is collision-susceptible. Of the remaining misses, 25 (10 %) correspond to UniProt entries flagged "By similarity" only — the UniProt claim is itself an orthology prediction with no human evidence, and Affinage's silence is consistent with that. Eight more (3 %) are flagged "Probable" or "May" speculation. The defensible hard-miss floor — UniProt cites PubMed mechanism evidence and Affinage failed to capture it — is 44 genes (0.23 % of the genome). The fix in Stage 0 for v2 is straightforward: drop aliases shorter than five characters from the `[Title]` query, or post-filter retrieved papers by checking that the canonical symbol appears in the abstract.

== Operating cost and incremental maintenance

The 2026-04-29 run used Claude Sonnet 4.6 in Stage 1 (1.4 B input
plus 195 M output tokens, \$1,146) and Claude Opus 4.6 in Stage 2
(1.0 B input plus 123 M output tokens, \$2,741) at Anthropic batch
rates (50 % of on-demand). Stage 2 dominates spend (~70 %); per-gene
cost scales with corpus richness, with the p95 gene at \$0.41
corresponding to the long tail of well-studied genes carrying ≥ 50
ranked abstracts.

For ongoing maintenance, the pipeline supports an `--incremental`
mode. On a rerun, `compute_diff` reads the prior record's PMID set,
re-fetches the current PubMed corpus, and decides per gene whether to
re-run: if no new PMIDs have appeared, the prior annotation is copied
forward at zero LLM cost; if new PMIDs are present, the gene
re-enters Stage 1 and Stage 2 with the full updated corpus. The
expected steady-state cost of a quarterly rerun is therefore
dominated by the small fraction of genes with genuinely new mechanism
literature — empirically a fraction of the full-genome cost. This is
the path to keeping the resource current at low ongoing spend, and
is where the prefetch disk cache and chunked orchestrator most
directly pay off.

== Limitations

The single largest limitation is that Affinage reads PubMed and Europe PMC abstracts, not full text. Mechanistic detail that lives only in the methods, results, or supplement of a paper — biochemical constants, specific mutant constructs, structural-model parameters — is not directly visible to Stage 1, and Stage 2 cannot synthesize what Stage 1 did not extract. Adding a full-text path through PMC OAI-PMH or a paywalled-text service is the most impactful direction for v2.

A summary of the system's known failure modes, as quantified on the 2026-04-29 run, follows.

#figure(
  table(
    columns: (auto, auto, 1fr),
    stroke: (x: none, y: 0.4pt),
    align: (left, right, left),
    inset: (x: 5pt, y: 4pt),
    table.header(
      [*Failure mode*],
      [*Genes (% of genome)*],
      [*Cause / fix in v2*],
    ),
    [Alias-collision retrieval (Stage 0)],
    [≥ 37 (≥ 0.19 %)],
    [Short HGNC aliases (`TX`, `IF1`, `PTE1`) match unrelated papers in `[Title]` search. Drop ≤ 4-ch aliases or post-filter by symbol-in-abstract.],

    [Alias-collision susceptible],
    [54 (0.28 %)],
    [Genes carrying any ≤ 4-ch alias; superset of the above.],

    [Hard miss vs. PubMed-cited UniProt],
    [44 (0.23 %)],
    [UniProt cites PubMed mechanism evidence; Affinage Stage 1 returned 0 discoveries. Floor estimate after collision diagnosis.],

    [Title-restricted recall],
    [unknown, gene-dependent],
    [Mechanism papers without the symbol in title are missed; mitigated by title-or-abstract fallback at low hit-counts.],

    [Stage 2 parse failure],
    [27 (0.14 %)],
    [Opus emitted malformed JSON; timeline and mechanism profile still saved. Add structured-output schema enforcement.],

    [Cluster-sentinel exclusion],
    [3 (0.02 %)],
    [`PCDHA@`, `PCDHB@`, `PCDHG@` violate Anthropic's `custom_id` regex. Not real annotation targets.],

    [No external benchmark],
    [—],
    [No formal recall/precision against expert-curated set yet; companion evaluation paper planned.],
  ),
  caption: [*Quantified failure modes.* "Hard miss" is the floor estimate after subtracting alias-collision cases and UniProt orthology-only entries from the 247 cells where UniProt is rich and Affinage returned no discoveries (Figure 4).],
) <tab:limits>

== Resource highlights and outlook

Beyond the per-gene narratives, three genome-scale derivatives fall out of the run that we expect to be independently useful. The mechanism profile contains roughly 96,000 named partner mentions across 15,510 genes (median five partners per gene), constituting a large LLM-extracted interactome view that — being PMID-anchored — is auditable in a way that string-matched co-mention networks are not. The teleology layer's `gaps` field, expressed across all 173,901 entries, forms a structured "what is unknown" corpus per gene; ranking genes by gap count, gap recency, or gap subject (substrate? structure? KO phenotype?) yields a per-gene experiment-prioritization signal that is not available from any static database. The discovery year distribution and per-paper journal annotation make it possible to surface, at scale, the two deorphan patterns described in Case 3 — top-tier-journal recent breakthroughs and high-citation foundational papers in lower-tier venues — using citation count rather than journal name as the ranking key.

For ongoing applications, Affinage outputs are already in flight as a uniform per-gene context for functional-genomics screen interpretation, replacing per-gene UniProt paraphrasing in downstream LLM pipelines, and as a deorphan-gene prioritization layer for screens that surface mechanistically active but reference-absent candidates. Both consume the SQLite store directly. The combined fixed-corpus + chunked + idempotent architecture is the substrate that makes both applications cheap to keep current: model versions, run date, and chunk lists are recorded with every record, and the `--incremental` mode discussed above means that maintaining the resource against the moving target of PubMed amounts to spending only on the genes whose literature has actually changed.

== Data and code availability

All 19,291 gene records are in `results/affinage.db` (SQLite). A
single-file HTML viewer (`viewer.html`) renders the full database.
Source code, the genome-scale orchestrator, and reproducible chunk
lists are in the project repository. Run executed 2026-04-28/29 and
reproducible with `python scripts/run_genome_wide.py` against the
same `genes.txt` (HGNC 2026-04 snapshot).
