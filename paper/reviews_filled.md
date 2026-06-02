# Affinage — Peer Reviews + Our Responses (ICML 2026)

> This document is the rebuttal source of truth. Reviewer text is **verbatim**
> from `paper/REVIEWS.md`; our responses are inlined as `> **Our response:**`
> blocks. Pending numbers are written as `{{placeholders}}` to be filled after
> the two runs complete:
>
> - **`results/100_gene.db`** — the 100-gene cohort run (the gate; ~$60).
> - **`results/affinage.db`** — the full genome rerun (~$3,900), replacing the
>   current production DB after the gate clears. The pre-rerun production DB is
>   archived as `results/affinage.db.gz`.
>
> The current R-rule set in use is **R1–R10** (`affinage/audit_rules.py`):
> R1 alias_collision · R2 cross_species · R3 paralog_opener · R4 alt_product ·
> R5 refusal_missed · R6 narrative_corpus_disjoint ·
> R7 ungrounded_citation (PMID cited but never shown; subtyped `fabrication`
>    vs `truncated_citation` by corpus relationship) ·
> R8 uncited_synthesis (uncited body claims over threshold — training-data
>    leakage; gap/preprint/corroborated-opener exemptions applied) ·
> R9 memorization_probe (composite: `memorization_empty_corpus` if the model
>    produced output from an empty corpus; `memorization_wrong_corpus` if
>    wrong-corpus grounded fraction < 0.5; empty-corpus takes priority when
>    both sub-probes fail) ·
> R10 generation_failure (composite: `model_safety_refusal` = API
>    stop_reason='refusal'; `parse_failure` / `unexpected_refusal` = no usable
>    narrative despite a non-empty Stage-1 timeline — the silent-data-loss case).
> R9 requires a probe run; absent rows at genome scale are not flags.
> R8 is deterministic (no probe needed): it targets the OO-style
> training-data-leakage failure mode (model pads with prior knowledge not in
> the corpus) that R1–R7 do not catch, after exempting prompt-sanctioned gap
> statements, preprint citations, and a summary opener corroborated by ≥2 cited
> body sentences.
> The earlier R1–R3 structural gate (old numbering) is gone: the redesign is
> a single pass, and R1–R10 now serve as a regression tripwire, not a quality
> gate. (In the pre-redesign two-pass codebase these were numbered R4–R9;
> old R1–R3 were the structural gate eliminated by F1–F4.)

Both reviewers rated the paper **7 / accept**. The reviews converge on a
single dominant ask: **the paper does not evaluate factual correctness** —
it measures coverage and output length, which are not proxies for validity.
A gold-standard benchmark, negation/hypothesis handling, and a
contamination/memorization check are the recurring requests. Everything else
is polish.

| Reviewer | Rating | Confidence | Posted |
|----------|--------|------------|--------|
| d5kp | 7: Good paper, accept | 5: absolutely certain | 20 May 2026 (mod. 25 May) |
| NsAE | 7: Good paper, accept | 4: confident, not certain | 19 May 2026 (mod. 25 May) |

---

## Reviewer d5kp — "Affinage is an effective way to extract a large amount of information about genes, but we don't know how reliable it is."

### Summary
The paper introduces Affinage, an LLM-based pipeline for genome-scale
mechanistic gene annotation from published literature. The system performs a
two-stage process: (1) retrieval and extraction of experimentally grounded
mechanistic findings from abstracts, and (2) synthesis into structured,
PMID-anchored annotations including narratives, mechanistic histories, and
structured profiles. The pipeline is applied to ~19k human protein-coding
genes, producing a large annotation resource with relatively low per-gene cost.

The work is ambitious and addresses a genuinely important bottleneck:
scalable, up-to-date, and structured gene-level annotation. The emphasis on
mechanistic evidence (as opposed to correlation or association) and the
attempt to formalize extraction criteria are particularly strong aspects.

However, despite a well-engineered pipeline and careful system design, the
paper has several fundamental conceptual and evaluation issues. Most
critically, it does not evaluate the correctness of the extracted information.
Instead, it primarily measures coverage and output length, which are not
sufficient proxies for scientific validity. As a result, it is unclear whether
the system produces reliable biological knowledge or merely plausible-looking
text.

### Strengths
1. **Clear problem formulation and strong motivation** — addresses a real gap
   between curated databases (slow but reliable) and LLM-based retrieval (fast
   but expensive and non-reproducible). Amortizing literature reading "once per
   gene" is both practical and conceptually elegant.
2. **Biologically grounded extraction design** — the distinction between direct
   mechanistic evidence and weaker signals (e.g., expression correlations) is
   well thought out and explicitly encoded in prompts. A major improvement over
   naive LLM summarization pipelines.
3. **Structured, verifiable output format** — PMID-anchored findings and
   structured mechanism profiles create a potentially auditable and reusable
   resource, rather than just free-text summaries.
4. **Engineering robustness** — the two-pass pipeline with deterministic QC
   rules (R1–R9 in the pre-redesign codebase; now R1–R10 as a regression
   tripwire — six structural rules (R1–R6) plus four validity checks: R7
   fabrication, R8 uncited synthesis, R9 memorization, R10 model safety
   refusal) is a solid systems contribution. Handling gene name collisions
   and corpus contamination is non-trivial and well-addressed.
5. **Scale and efficiency** — processing the entire human genome at ~$0.26 per
   gene is impressive and demonstrates practical feasibility at scale. However,
   scaling up the pipeline will inevitably drive up costs, as will any ML-based
   verification.

### Major Revisions
- **Rigorous evaluation of factual correctness and biological validity is
  entirely missing.** Evaluation focuses on coverage, number of findings, and
  narrative length — none of which are meaningful proxies for correctness.
  Quantify the error rate via a manually curated benchmark (newly constructed or
  based on existing curated databases), comparison against gold-standard
  annotations, and a detailed failure-mode analysis.

  > **Our response:** Factual-correctness hides two questions, only one of
  > which is ours to answer at scale. *Correctness* (is the claim biologically
  > true?) needs a gold standard and cannot scale past a sample. *Faithfulness*
  > (does the claim match its cited abstract — the text the model actually
  > read?) is Affinage's job and is measurable at sample scale. We address both:
  > (i) **faithfulness** — claim-level decomposition + Prometheus-8x7b
  > 1–5 scoring against the cited abstract (`affinage/eval_faithfulness.py`);
  > (ii) **pairwise vs UniProt** — blind + position-swapped head-to-head judged
  > by Prometheus (`affinage/eval_pairwise.py`); a verdict counts only if it
  > survives the A/B↔B/A swap. Both run on the 100-gene cohort
  > (`results/100_gene.db`) packed with failure cases — recall_miss × 15,
  > alt_product × 10, alias_collision × 12, paralog × 5, over-refusal probes
  > × 8 (incl. ATR), clean controls × 50 — then the same `compare()` re-runs
  > unchanged on the full genome database (`results/affinage.db`).
  >
  > **Failure-mode analysis (the dominant ask, in detail).** Of the 19,291
  > genes annotated in the pre-redesign two-pass pipeline, 2,119 went through
  > Round 2 (1,599 zero-discovery from the old R1 structural gate, 520
  > symmetric-alias from old R2); **235 carried residual audit flags after
  > Round 2** (the structural slice, now R1–R6 of the R1–R10 set; previously
  > labelled R4–R9 in the two-pass codebase; R7–R10 — ungrounded-citation/
  > uncited-synthesis/memorization-probe/generation-failure — are new validity rules):
  > `recall_miss` 170 (mean 52 papers — the papers were
  > *there*, ranking buried them), `alt_product` 48, `alias_collision` 12,
  > `paralog` 5. **Only 3 of 235 had an empty corpus** — this is a
  > precision/ranking failure, not recall. The dominant root cause is
  > **pan-gene catalog contamination**: 262 PMIDs (interactome maps, cDNA
  > dumps, GO-propagation papers) appear in >50 gene corpora each, occupying
  > **8.2% of all corpus slots**; 160/235 flagged genes were
  > catalog-contaminated (mean 24.5% of corpus). The worst offender — *"Generation
  > and initial analysis of more than 15,000 full-length human and mouse
  > cDNAs"* — appears in 5,129 gene corpora. Citation-ranking combined with
  > a prompt line instructing the model to *"pay special attention to
  > >100-citation papers"* floated these to the top. For **MAFA**, the real
  > mechanism paper (*"MafA is a key regulator of glucose-stimulated insulin
  > secretion"*) sat at rank #6 behind four interactome maps → Stage 1 read
  > the top, found no gene-specific mechanism, Stage 2 refused → logged as R5
  > (old R8) `recall_miss` even though the corpus was fine. Secondary contamination
  > via [Title]-expansion of HGNC aliases: **GRID1** (alias `GluD1`) pulled
  > rice/wheat glutelin papers; **GRID2** (alias `GluD2`) was flooded with
  > glutamate-dehydrogenase (`GLUD2`) papers; **SLC16A4** was topped by
  > MCT4/MCT1 paralog papers. Tertiary: the Round-2 Stage-2 identity anchor
  > over-refused on heavily-studied on-target genes — **ATR**, a DNA-damage
  > kinase with a fully on-target corpus (ATRIP, ATM, Chk1), emitted
  > *"Insufficient on-target evidence"* because the timeline was "inconsistent"
  > with the UniProt name. The wrong refusal criterion: identity-mismatch with a
  > curated name, not measured corpus contamination. This diagnosis drove the
  > redesign — see "Changes not requested" at the end for the F1–F4 fix and the
  > R-rule resolution table.
  >
  > **Numbers (to fill):** faithfulness rate on `100_gene.db` =
  > `{{faith_100}}`; pairwise vs UniProt win-rate (over decided) =
  > `{{pair_uniprot_100}}`; R1–R8 audit-flag count on `affinage.db` (genome —
  > R9 requires a probe run and is cohort-only; R10 requires stop_reason capture
  > from a fresh pipeline run)
  > = `{{audit_genome}}` (was 235 under old R4–R9 labeling); R7 (fabrication)
  > rate on `affinage.db` = `{{r7_genome}}` (was 5.11% under the old
  > "confabulated citations" metric); faithfulness on the cohort
  > (5-point distribution) = `{{faith_100_dist}}`.

- **No full-text access systematically misses critical mechanistic detail**
  (methods, results, supplementary). Abstracts are often compressed, simplified,
  or speculative; combined with the enforced declarative synthesis style this
  risks overconfident, incorrect annotations. Either extend the pipeline to
  full-text or provide a quantitative analysis of information loss and its
  effect on correctness — not just a limitations paragraph.

  > **Our response:** The faithfulness eval explicitly bounds this risk —
  > a claim that overreaches beyond its cited abstract scores
  > *unsupported* or *contradicted* on the 1–5 rubric, so abstract-only
  > overconfidence is *measurable*, not just acknowledged. **[Decision
  > pending]** — we are scoping a full-text stress test on the 100-gene cohort
  > using PMC Open Access subset (paywalled journals — Cell, Nature, JCB —
  > are not programmatically obtainable). If executed, it produces a
  > faithfulness-rate delta on the same 100 genes; if not, we report the
  > faithfulness bound and frame full text as planned future work with a
  > scoped cost estimate (~$30–$100 for 100 genes; ~$10–30k for genome).

- **No explicit mechanism/evaluation for linguistic and epistemic complexity**
  (negation, hypotheses, contradictory findings). Risk of treating rejected
  hypotheses as confirmed results. Address via improved extraction (entailment
  models, cross-verification) or empirical error-case analysis.

  > **Our response:** Mechanism added at Stage 1 — the prompt now explicitly
  > **excludes unconfirmed hypotheses and paper-reported negatives** with a
  > "never flip a negative into a positive" instruction, and an
  > EPISTEMIC-STATUS rule holding result/hypothesis/speculation apart (on
  > contradiction, prefer the rigorous result). The faithfulness eval is the
  > empirical measure: a flipped negation scores *contradicted* (score = 1).
  > Numbers to fill: `contradicted` count on `100_gene.db` = `{{contra_100}}`;
  > on `affinage.db` = `{{contra_genome}}`.

- **Expand the evaluation framework beyond coverage to real utility.** Producing
  longer/more numerous annotations than UniProt does not establish usefulness or
  reliability. Evaluate downstream-task impact (gene function prediction,
  pathway inference) and whether the added information improves or degrades
  performance.

  > **Our response:** **Coverage and length are explicitly dropped as quality
  > metrics.** The 3–4 sentence format was replaced with a character budget
  > anchored to UniProt's function-length distribution (median 378, p90 1322;
  > Affinage runs median ~1082) — see Minor Revisions below. Utility against
  > the curated gold standard is now measured by **pairwise vs UniProt**
  > (blind, position-swapped, mechanism-only/length-neutral rubric); the
  > question is "is this *better than* the curated DB at conveying mechanism,"
  > not "is it longer." Downstream-task impact (function prediction, pathway
  > inference) is its own paper and outside camera-ready scope; we acknowledge
  > this as future work and provide the auditable PMID-anchored output format
  > as the infrastructure for it.

- **(Future) Reconsider structural QC rules as a quality proxy.** R1–R9 catch
  corpus-level and formatting issues but not semantic correctness — a narrative
  can pass all structural checks and still be biologically wrong. Acknowledge
  this and incorporate semantic validation (cross-model verification,
  consistency checks, expert review).

  > **Our response:** **Accepted and structural change made.** All R1–R10
  > are deterministic per-gene checks that flag in `gene_audit_flag` when
  > they fire — uniform mechanism, uniform reporting. They differ in what
  > they detect and what they cost to run:
  > **R1–R8, R10 are passive** (read narrative + corpus data already in
  > the DB; $0; run at any scale including the full genome) and **R9 is active**
  > (requires fresh LLM runs with manipulated input — empty corpus, wrong
  > corpus — and stores its probe result in `gene_memorization_probe`;
  > cohort-scale only). The old pre-redesign R1–R3 structural gate is gone —
  > its function moved upstream into F1–F4; what were R4–R9 in the two-pass
  > codebase are now R1–R6; R7–R10 are new (R7 ungrounded-citation, R8
  > uncited_synthesis, R9 composite memorization probe, R10 generation_failure). All
  > ten are explicitly **reframed as a regression tripwire**, not a quality gate. Semantic
  > validation is the **Prometheus-8x7b faithfulness + pairwise judges** — a
  > different model family from the Opus generator (no self-preference bias)
  > and reproducible. The earlier in-house Haiku LLM-judge was unreliable
  > (UniProt-anchored, ~50% false positive on a 657-gene audit) and has been
  > retired.

### Minor Revisions
- Justify and evaluate the enforced 3–4 sentence narrative format; it may
  distort complex mechanisms, force inclusion of weak evidence, or omit nuance.
  An ablation / qualitative comparison of synthesis lengths would help.

  > **Our response:** The fixed sentence cap has been **replaced with a
  > character budget anchored to UniProt's function-length distribution**
  > (median 378, p90 1322 chars). Affinage's actual median is ~1082 chars,
  > inside that empirical envelope. The redesign justification: a sentence
  > count is a syntactic artifact; a char budget tied to a curated reference
  > distribution is a measurable design choice. Length is no longer a quality
  > metric in any reported number.

- More comprehensive ablations and sensitivity analyses: prompt design, the
  exclusion of existing databases during synthesis, and the LLM choice (Sonnet
  vs Opus).

  > **Our response:** Ablation runner built (`scripts/run_ablation.py`):
  > 4 model combos (Sonnet→Opus, Sonnet→Sonnet, Opus→Opus, Opus→Sonnet) plus
  > skip-Stage-1 and corpus→narrative-direct architecture variants, all on the
  > same 100-gene cohort, each to its own DB, judged on faithfulness + pairwise.
  > Numbers to fill: faithfulness by model combo = `{{ablation_faith}}`;
  > pairwise = `{{ablation_pair}}`; skip-Stage-1 faithfulness delta =
  > `{{skip_s1_delta}}`. The "exclusion of existing databases during synthesis"
  > is already a locked design decision (see "Changes not requested"): prefetch
  > data (UniProt function, DepMap, OpenCell, HPA, OMIM) is rendered in the
  > viewer but **never** passed to Stage 1 or Stage 2. The `open_model`
  > narrative is a pure synthesis of the extracted timeline; it cannot
  > paraphrase a curated function paragraph because it never sees one.

- Failure-case analysis is limited to structural issues; semantic errors are not
  examined. Include detailed examples of incorrect/misleading annotations and
  their causes.

  > **Our response:** The 100-gene cohort IS the failure-case analysis. It is
  > **deliberately packed with brutal cases** — every R1–R6 subtype plus
  > over-refusal probes plus controls — so that the redesign is tested
  > precisely where it would otherwise fail. The cohort's outputs (and the
  > judge feedback text on each gene) serve as the qualitative comparison.
  > A representative selection of semantic errors and their root causes
  > (catalog contamination, alias homonyms, identity-anchor over-refusal)
  > will be folded into the camera-ready as worked examples; the smoke run
  > already surfaced one — PC (pyruvate carboxylase), an ambiguous-symbol
  > retrieval case where the redesigned pipeline produces a real declarative
  > narrative + an explicit honest gap statement, while the previous prompt
  > would have refused outright.

- Reproducibility of the extraction criteria and prompts is not fully clear —
  sensitivity to prompt wording or model updates is uncertain.

  > **Our response:** Single unified prompt per stage (no more Round 1 / Round 2
  > divergence); prompts versioned in `affinage/annotate.py` and
  > `affinage/synthesize.py`. Eval env + Prometheus-8x7b model download are
  > tracked in `pyproject.toml [eval]` and `scripts/setup_eval_env.sh`
  > (resolved against the cluster's glibc/CUDA constraints —
  > `vllm==0.10.2 + torch 2.8.0+cu128 + transformers==4.55.2`).
  > Prompt-sensitivity per se is partly addressed by the ablation set; full
  > prompt-perturbation analysis is acknowledged future work.

### Questions
- How accurate are the extracted mechanistic findings vs expert-curated
  databases or manual annotation?

  > **Our response:** Pairwise vs UniProt (blind + position-swapped, judged
  > by Prometheus-8x7b) is the head-to-head accuracy proxy.
  > Win-rate over decided = `{{pair_uniprot_100}}` on `results/100_gene.db`;
  > `{{pair_uniprot_genome}}` on the full genome `results/affinage.db`.
  > Caveat: pairwise rewards comprehensiveness alongside accuracy, so we
  > also report **faithfulness** (claim vs cited abstract) which isolates
  > correctness from richness.

- Can the authors provide a benchmark against a gold-standard dataset?

  > **Our response:** UniProt function comments are the gold-standard
  > comparator via the pairwise eval. Sample-scale numbers from
  > `results/100_gene.db`; scale numbers from `results/affinage.db`.
  > A manually curated correctness subset is desirable but out of camera-ready
  > scope; we offer the 657-gene Haiku-flagged set
  > (`gene_judge` table) as a seed for community/expert re-adjudication.

- How does the system handle negation, contradictory findings, or hypothesis
  statements in abstracts?

  > **Our response:** See Major Revisions #3 above. Prompt-level handling is
  > in place; faithfulness eval quantifies the residuals.

- How does annotation quality change with full-text articles instead of
  abstracts?

  > **Our response:** See Major Revisions #2 above. Full-text stress test
  > on the PMC Open Access subset is **scoped pending decision**; result
  > would be a faithfulness-rate delta on the same 100 genes.

> Overall, the work is very strong from a systems and engineering perspective,
> but requires substantial improvements in evaluation and validation.

**Rating:** 7: Good paper, accept
**Confidence:** 5: absolutely certain the evaluation is correct and very familiar with the relevant literature

---

## Reviewer NsAE — "LLM Annotation Gene Database Seems Promising with Some Limitations"

**Quality 7/10** — Scale of annotations is large and comprehensive; virtually all
19k HGNC genes annotated with narratives, 274,637 PMID-anchored findings. The
major limitation of abstract-only literature review is acknowledged. The
annotation pass is separated into a reading (research and retrieval) phase and
then a synthesis phase with only the most cited documents, plus a second
quality-assurance pass with rule-based metrics. Affinage generated 1,766
annotations that previously did not exist in UniProt. Limitations are honest
about the abstract-only nature of the evidence and possible padding or
hallucination from the LLM. Case studies are interesting, but potentially
cherry-picked.

**Clarity 8/10** — Overall the graphs and results are clearly presented. **A
graphic of the two-stage (pass one / second stage) pipeline would be helpful;
this was initially confusing on the first read.**

> **Our response:** Two-stage pipeline diagram drafted at
> `paper/fig0_pipeline.png` (generator: `scripts/make_pipeline_fig.py`).
> Explicit Stage 1 → Timeline → Stage 2 flow, with a "single pass" bracket
> disambiguating stages from passes.

**Originality 6/10** — A database for gene annotations is not the most novel idea
(UniProt), but the methodology and cost-effectiveness is novel with
state-of-the-art LLMs, a two-stage generation pipeline, and rule-based QA.

**Significance 7/10** — A useful tool and dataset for downstream research and
clinical use cases (e.g., retrieval-augmented generation). Quality is limited by
lack of expert review and abstract-only annotations. The standardization and
reproducibility of gene annotations is an important resource.

### Pros
- Acknowledges the big limitation that Affinage only reads PubMed and Europe PMC
  abstracts, not full text.
- Non-trivial expense (>$4k USD) to assemble annotations, reducing barriers and
  cost for future work.
- Open-sourced the data and an MCP/REST API server.

### Cons
- Only uses abstracts.

  > **Our response:** See d5kp Major Revisions #2 — bounded by faithfulness
  > eval; full-text stress test scoped pending decision.

- Claims records are available through REST API and MCP at
  `https://affinage.wi.mit.edu`, **however the link seems to be down as of the
  time of writing of the review.**

  > **Our response:** Site redeployed; was reachable on 25 May 2026 across
  > `/`, `/api`, `/gene/CDCA3`. Cause was Railway cold-start (intermittent).
  > Hardening (warm-pool / health-check probe) pending camera-ready.

- Uses deterministic rules but misses subtle failures.

  > **Our response:** Accepted. Deterministic R1–R10 are now reframed as a
  > regression tripwire (not a quality gate) — including the new R7
  > (fabrication), R8 (uncited_synthesis), R9 (memorization), and R10
  > (model_safety_refusal) validity checks; semantic
  > validation is the Prometheus-judged faithfulness + pairwise (see d5kp
  > Major Revisions #5).

- Did not check for LLM memorization of results or contamination.

  > **Our response:** Three complementary probes — see "Synthesis #3" below.
  > Headline: **5.11% of cited claims (3,407 claims across 2,010 genes ≈ 10%
  > of the genome) reference a PMID never in the gene's retrieved corpus** —
  > deterministic, genome-wide, no judge required. This is both the rebuttal
  > and a real fixable flaw (planned: deterministic post-synthesis guardrail
  > stripping non-corpus citations).

> Overall this is a solid paper on generating gene annotations with LLMs that are
> potentially useful for downstream tasks, with several QA processes. For future
> improvements: try this technique with full papers, check for potential
> contamination of papers not in the evidence set (perhaps with verbatim
> elicitation tests without internet access), and do a blind test between LLM and
> expert generated annotations.

> **Our response to "future improvements":**
> - *full papers* — see d5kp #2 (scoped pending decision).
> - *contamination check* — confabulated-citations finding above; empty-corpus
>   refusal and wrong-corpus-swap probes (the verbatim elicitation tests)
>   are **⏳ planned**: either built into the revisions or punted to camera-ready
>   limitations — *user decision pending*.
> - *blind LLM-vs-expert test* — the pairwise vs UniProt eval is the blind
>   LLM-vs-human-curator test (UniProt function comments are human-curated;
>   Prometheus is blind to source). Expert re-adjudication of the 657-gene
>   Haiku-flagged set is offered as a community seed.

**Rating:** 7: Good paper, accept
**Confidence:** 4: confident but not absolutely certain

---

## Synthesis — convergent asks (both reviewers)

Six convergent items. Numbering: 1–5 were the original asks; #6 (ablations) is
promoted from "Quick wins" to convergent given both reviewers asked for
sensitivity analyses across model/architecture choice.

### 1. Factual-correctness evaluation against a gold standard *(dominant, unanimous)*

Manually curated benchmark and/or comparison to expert-curated DBs;
failure-mode analysis; d5kp wants error rates, NsAE wants a blind LLM-vs-expert
test.

> **Our response:** Faithfulness + pairwise vs UniProt, both Prometheus-8x7b
> judged, on the 100-gene cohort and then the full genome database. See
> d5kp Major Revision #1 for the framing (correctness vs faithfulness)
> and the engineering deliverables. Failure-mode analysis (catalog
> contamination diagnosis) drove the redesign. Numbers in placeholders
> above. The 657-gene Haiku-flagged set is the community seed for an
> expert-curated correctness subset.

### 2. Negation / hypothesis / contradiction handling

Show the pipeline does not treat rejected hypotheses as confirmed results.

> **Our response:** Stage-1 prompt explicit exclusion + EPISTEMIC-STATUS rule;
> faithfulness eval quantifies residuals (flipped negation = contradicted).
> See d5kp Major Revision #3.

### 3. Contamination / memorization check

Verbatim elicitation tests without internet (NsAE), cross-model verification
(d5kp).

> **Our response:** Three complementary probes:
>
> 1. **Confabulated citations** — ✅ measured genome-wide, deterministic, no judge.
>    **5.11% of cited claims (3,407 across 2,010 genes ≈ 10% of the genome)
>    reference a PMID never in the gene's retrieved corpus.** Clean split —
>    PubMed's `hasabstract` filter ensures every corpus paper has an
>    abstract, so 0 cases are the benign "shown-but-abstract-less" case;
>    all 3,407 are genuine. This is both the rebuttal and a real fixable flaw.
>    Planned guardrail: deterministic post-synthesis check that strips any
>    PMID not in the gene's corpus.
> 2. **Empty-corpus refusal** (R9 sub-probe a) — ⏳ *user decision*: strip
>    the corpus; the coherence/emptiness refusal must fire instead of the
>    model fabricating.
> 3. **Wrong-corpus swap** (R9 sub-probe b) — ⏳ *user decision*: gene A's
>    identity + gene B's abstracts; grounded model describes B, memorizing
>    model recites A.
>
> The cross-model verification ask is addressed by the eval architecture:
> Prometheus-8x7b (Mistral-family) judges output from Sonnet/Opus (Anthropic
> family) — no self-preference bias.

### 4. Abstract-only information loss

Quantify, don't just acknowledge.

> **Our response:** Bounded by the faithfulness eval (overreach beyond the
> abstract scores *unsupported*). Full-text stress test on PMC OA subset of
> the 100-gene cohort is scoped, pending decision (~$30–$100). See d5kp
> Major Revision #2.

### 5. Structural QC ≠ semantic correctness

State explicitly.

> **Our response:** Accepted and structural change made — R1–R6 reframed as
> regression tripwire; Prometheus faithfulness + pairwise are the semantic
> validators. Haiku LLM-judge retired. See d5kp Major Revision #5.

### 6. Ablations *(promoted from "Quick wins" to convergent)*

Both reviewers asked for sensitivity analyses — d5kp listed
"prompt design, exclusion of existing databases during synthesis, and the LLM
choice (Sonnet vs Opus)"; NsAE flagged Originality 6/10 and asked for
demonstration that the cost-effectiveness story holds across model choices.

> **Our response:** Ablation runner built (`scripts/run_ablation.py`): four
> model combos (SO/SS/OO/OS) plus skip-Stage-1 and corpus→narrative-direct
> architecture variants, judged on faithfulness + pairwise over the same
> 100-gene cohort. The "DB-exclusion during synthesis" is a locked design
> invariant (no curated DB content is passed to either stage; the open_model
> narrative is pure synthesis of the extracted timeline). Numbers to fill:
> `{{ablation_table}}` (six rows × {faithfulness, pairwise_uniprot,
> pairwise_v0, mean_cost}).

### API-surface gaps *(from the reviews)*

1. **No verdict/QC exposed.** Neither tool returns `gene_judge.verdict` or
   `gene_audit_flag`. So the rich gate (catching `WRONG_GENE` alias-collisions,
   etc.) isn't reachable via the API — the only gating signal it gives is the
   narrative text itself (refusals begin with "No mechanistic…" /
   "Insufficient…", per Affinage's own badge logic). Text-gating catches the
   refusals but misses the ~5 `WRONG_GENE` cases (those return
   confident-but-wrong narratives, indistinguishable from good ones without the
   verdict).

   > **Our response:** ✅ Fixed. `/api/audit/{gene}` and `get_audit_flag` MCP
   > tool both surface R1–R6 flags; deployed.

2. **No alias resolution.** `get_mechanistic_narrative` / `get_gene` do
   exact-match on symbol — `ZNRD1` returns "Gene not found" even though Affinage
   has it as `POLR1H`. The `gene_hgnc_alias` table that would resolve it is
   DB-only, not in the API. So API-only ⇒ no alias recovery (ZNRD1/TWISTNB fall
   to UniProt backup instead).

   > **Our response:** ✅ Fixed. Alias resolution wired
   > (`ZNRD1`→`POLR1H` 307 redirect). Deployed.

### Quick wins
- **Two-stage pipeline diagram** — NsAE found the architecture confusing on first
  read. Cheapest point gain available.

  > **Our response:** ✅ `paper/fig0_pipeline.png` drafted.

- Justify / ablate the 3–4 sentence narrative format.

  > **Our response:** ✅ Replaced with char budget anchored to UniProt
  > distribution. See d5kp Minor Revisions.

- Ablations: prompt design, DB-exclusion-during-synthesis, Sonnet vs Opus.

  > **Our response:** ✅ See convergent ask #6 (promoted).

- Semantic (not just structural) failure-case examples.

  > **Our response:** Cohort is purpose-built for this — see d5kp Minor
  > Revisions ("Failure-case analysis"). PC will be one worked example;
  > others to select from the cohort outputs.

### Operational
- **Site availability** — `affinage.wi.mit.edu` was unreachable when NsAE
  reviewed (~19 May 2026), though it returned HTTP 200 across `/`, `/api`, and
  `/gene/CDCA3` on 25 May 2026. Likely intermittent (Railway sleep/cold-start).
  A paper advertising a live resource should harden uptime before camera-ready.

  > **Our response:** Redeployed; warm-pool / health-check hardening pending
  > camera-ready.

### Existing assets toward the correctness eval
- The Haiku LLM-judge audit that flagged **657 suspect verdicts** (staged for
  operon re-adjudication) is the seed of the validity benchmark both reviewers
  want.

  > **Our response:** The Haiku LLM-judge itself is retired (UniProt-anchored,
  > ~50% FP); the 657-gene flagged set remains as the curated seed for
  > community/expert re-adjudication.

- **1,766 novel-vs-UniProt** annotations and `results/audit_flags.csv` give a
  natural gold-standard comparator.

  > **Our response:** Used. Pairwise vs UniProt operates over the overlap of
  > Affinage and UniProt annotations; the 1,766 novel-vs-UniProt annotations
  > are reported separately as "additions" — the headline coverage story
  > stays, but it is no longer framed as the validity story.

---

## Appendix: 5-gene smoke validation (intermediate, not the gate)

Before committing the full 100-gene cohort run (~$60), an intermediate 5-gene end-to-end smoke was executed on the first five cohort genes (PC, FZR1, PEF1, MAFA, LDLRAD3 — all drawn from the failure half of the cohort). Total spend: ~$13 (cohort + ablations + memorization probes; GPU judges free at this scale). The purpose was to validate the full evaluation chain runs end-to-end before scaling; the pre-committed thresholds are calibrated for n=100, so PASS/FAIL on n=5 is diagnostic, not gating.

### What the smoke validated

| Component | Validation |
|---|---|
| New-pipeline cohort runner (`run_cohort.py`) | `results/100_gene.db` written with `ok=5, failed=0` in 4.3 min |
| Deterministic compare() | All metrics computed without crash |
| R1–R10 audit detector with context-DB split | **pre-prompts 3/5 flagged** (PC R5, LDLRAD3 R5, PEF1 R8-leakage); **post-prompts 2/5 flagged** (PC R8 false positive, LDLRAD3 R10+R5). R7 (fabrication): 0/5. R9 (memorization probe): see row below. |
| Memorization probes (b) + (c) feeding R9 | **100% empty-corpus refusal; 1.0 wrong-corpus grounded fraction**; per-gene results stored in `gene_memorization_probe` table |
| Ablation runner (6 variants × 5 genes) | All 6 DBs produced; *Stage-1 ablation revealed*: direct_opus / direct_sonnet had **4/5 parse failures** vs SO baseline's 1/5 — Stage 1 is load-bearing |
| Prometheus faithfulness GPU job (5-point distribution) | Completed on 22 judged claims: **`{5:1, 4:7, 3:14, 2:0, 1:0}`**. Zero contradicted, zero "no support" (score 2); all 14 prior "unsupported" verdicts were score-3 *partial-with-overreach*. See "One real flag" below. |
| Prometheus pairwise vs UniProt GPU job | Pre-prompt: **3 wins / 0 losses on 3 evaluable pairs** (PC and LDLRAD3 excluded — no real candidate narrative); post-prompt: PC now evaluable (has a 586-char narrative), LDLRAD3 still excluded (R10 model safety refusal) |
| Prometheus pairwise vs V0 baseline | **Empty cohort** — V0 had no real narrative for any of the 5 cohort genes (3 refusals, 2 parse-fails). Smoke artifact: all 5 were V0-failure-class. Will work at 100-gene scale where 50/50 controls have real V0 narratives. |

### Narrative-level outcomes (the directional signal)

| Gene | V0 narrative | New pipeline narrative | Outcome |
|------|--------------|------------------------|---------|
| **PC** | refusal ("Insufficient on-target evidence") | 586-char declarative narrative citing PMID:28710665 | **rescued by alias injection (Tweak A)**; flags R8 heuristic false positive (see below) |
| **FZR1** | "Parse failed" (12 chars) | 15,902-char rich PMID-anchored narrative | **rescued from parse-fail** |
| **PEF1** | refusal | 1,111-char narrative | **rescued from refusal** |
| **MAFA** | refusal (the canonical failure case cited above) | 2,311-char rich narrative naming RIPE3b/C1, PDX-1, BETA2/NeuroD, GSK3 phosphodegron, S64F insulinomatosis | **rescued — the canonical R5 case is fixed** |
| **LDLRAD3** | "Parse failed — see logs" (23 chars) | no narrative — `stop_reason="refusal"` from model safety policy | **R10 correctly flags** model_safety_refusal; R5 also fires (no candidate narrative); previously misread as a parse-fail |

V0 produced **0 real narratives out of 5**; the pre-prompt pipeline produced **3 real narratives** (FZR1, PEF1, MAFA); the post-prompt pipeline produced **4 real narratives** (FZR1, PEF1, MAFA, PC). MAFA being rescued validates F1–F4 (the canonical catalog-contamination fix); PC being rescued validates Stage-1 alias injection (Tweak A). LDLRAD3 returns no narrative in both versions — the model itself returns `stop_reason='refusal'` (model safety policy), correctly captured by R10.

### One real flag (and how the 5-point distribution makes it honest)

The 22 judged claims fall on the 5-point Prometheus rubric as
`{score 5: 1, score 4: 7, score 3: 14, score 2: 0, score 1: 0}`. Per gene:
PEF1 4/4 at score ≥ 4 (clean); FZR1 2/8 at score ≥ 4; MAFA 2/10 at score ≥ 4.

The story is cleanly tiered:

- **Zero score-1 (contradicted)** — no flipped negatives, no factual errors against the cited abstract.
- **Zero score-2 (no support)** — no claims that the abstract doesn't even imply (i.e. no fabrication-from-air).
- **14/22 at score-3 (partial; overreaches specifics)** — the model writes dense multi-substrate sentences citing several PMIDs at once; each individual substrate has its source paper, but the *bundled* claim isn't "fully and precisely supported by **the** abstract" (the rubric's wording). Investigation showed this is a **citation-bundling artifact** of the eval grain, not the narrative grain — every substrate in the score-3 FZR1 example traced to one of the 8 cited abstracts; the judge's strict per-bundle reading marked it down.
- **8/22 at score ≥ 4 (supported)** — the cleanly atomic claims.

This is why the binary "FAITHFUL vs UNSUPPORTED" collapse was retired in favor of the 5-point distribution: the old framing made overreach-by-citation-bundling read as "unsupported," which conflates it with "no support at all" (score 2 = 0 cases). The honest rebuttal claim is: **on this smoke, zero claims contradict their cited abstract, zero claims have no abstract support, and ~36% of claims are precisely supported.** The remaining 64% are partially supported because of how the model bundles multi-source claims; this is a measurable, fixable issue, addressable either by tightening the Stage-2 prompt to emit atomic claims or by splitting claims more granularly in the eval. **(The rebuttal claim is not "we're perfect," it's "we measure exactly where we overreach and report it on a 5-point distribution.")**

Note: Tweak C (Stage-2 per-sentence citation enforcement) and Tweak D (narrative length scales to finding count) were applied after this smoke. They should reduce the score-3 partial-with-overreach count at 100-gene scale by requiring every declarative sentence to carry a PMID in-line, making citation bundling structurally harder.

### One residual robustness issue

**LDLRAD3 produces no narrative** — the model itself returned `stop_reason="refusal"` at Stage 2 (Anthropic model safety policy), not a JSON parse error. This was previously misread as a parse-fail. The R10 audit rule (model_safety_refusal) now correctly captures this. At 100-gene scale, model safety refusals are expected to be rare; LDLRAD3 has unusual corpus content that may be triggering a safety classifier. No structural workaround exists for a model-safety refusal; the gene is logged as an R10 flag and excluded from eval metrics.

### Prompt modifications applied (Tweak A / C / D / E)

After the pre-prompt smoke, four targeted prompt modifications were applied:

- **Tweak A — Stage-1 alias injection** (`affinage/annotate.py`): `mine_timeline` now accepts an `aliases` parameter; production callers thread HGNC aliases from prefetch data into the Stage-1 user prompt. Effect on the post-Tweak-A/C/D smoke: **PC was rescued** — Sonnet now recognizes the HGNC alias list and finds the on-target paper (PMID:28710665), producing a 586-char declarative narrative that correctly names pyruvate carboxylase and states an honest gap.
- **Tweak C — Stage-2 per-sentence citation enforcement** (`affinage/synthesize.py`): The SYSTEM_PROMPT mandates every declarative sentence carry a PMID citation in-line. Effect: **PEF1 leakage was fixed** — was R8/uncited_synthesis with 4/6 claims uncited; after Tweak C, fully cited.
- **Tweak D — Stage-2 length scales to timeline** (`affinage/synthesize.py`): narrative length is now a function of the number of extracted findings in the timeline, replacing the fixed character budget. Effect: short timelines produce proportionally shorter narratives; no over-padding.
- **Tweak E — Stage-2 EVIDENCE-ONLY governing principle** (`affinage/synthesize.py`): added as a top-level rule above all others. States that *the provided timeline IS the gene's knowledge boundary* — no prior biology, taxonomy, family relationships, or training-data knowledge of the specific gene may appear in the narrative. The "opening identifier sentence MAY be uncited" exception from Tweak C was **dropped**: even the opening sentence must cite at least one timeline PMID. Gap statements remain explicitly allowed as factual coverage assertions. **Tweak E supersedes the R8 heuristic refinement that was previously planned** — with the opening-sentence exception removed, prompt-compliant narratives no longer produce uncited opening sentences, so the PC heuristic false-positive case (described below for historical reference) is expected to resolve at the prompt level on the next rerun.

**Post-Tweak-A/C/D R-flag summary on the 5-gene smoke:** 2/5 flagged (PC R8 false positive + LDLRAD3 R10+R5). Pre-prompt was 3/5 (PC R5 + LDLRAD3 R5 + PEF1 R8-leakage). The next rerun under Tweak E will test whether PC's R8 false positive resolves (expected) and whether well-covered genes maintain their narratives (expected — all substance was timeline-grounded already).

### R8 false positive on PC under Tweak A/C/D (resolved by Tweak E)

Under Tweak A/C/D, **PC flagged R8 (uncited_synthesis) as a false positive**: the rescue narrative followed the prompt's allowed structure exactly — (1) opening identifier sentence ("PC encodes pyruvate carboxylase…"), (2) cited finding (PMID:28710665), (3) gap statement — and R8's heuristic fired because 2 of 3 sentences lacked a PMID (67% > 30% threshold).

**Tweak E resolves this at the source by dropping the opening-sentence exception entirely.** Under Tweak E, the rescue narrative for PC must cite even its opening sentence (using one of the timeline's representative PMIDs) — so the heuristic and the prompt now agree. The historical case above is preserved as a worked example of why metric refinement is downstream of prompt design.

### Aggregate gate verdict

`results/cohort/GATE_REPORT.md` shows **4 PASS / 4 FAIL / 1 PENDING** on the 5-gene smoke against the n=100-calibrated thresholds — as expected for failure-packed n=5. The numbers prove the chain works; the FAIL verdicts are diagnostic, not real failures. The 100-gene cohort run is what determines gate outcome.

---

## Appendix: 100-gene canonical run + hardening pass *(supersedes the 5-gene smoke as primary evidence)*

The full 100-gene cohort was run end-to-end on the production single-pass pipeline
(Stage 1 **Sonnet 4.6** → Stage 2 **Opus 4.8**). Opus 4.8 repriced the 4.x Opus line
to **$5 / $25 per MTok** (3× cheaper than the 4.6/4.7 book): **100/100 genes ok,
0 failed, 35.9 min wall, $21.59 total ($0.216/gene)**. The run then drove a hardening
pass (9 commits) on both the audit rules and the pipeline. All findings below are on
the same 100-gene cohort.

**Cohort construction** (full per-gene list in supplementary `paper/cohort_100_genes.md`):
a deterministic stress-test set (`scripts/build_cohort.py`, seed=0) of ~50 prior-failure
genes drawn by audit-subtype quota (recall_miss ×15, alt_product ×10, alias_collision ×12,
paralog ×5) plus over-refusal probes, and ~50 clean controls stratified by corpus size.
It is **failure-enriched by design** — chosen to exercise V0's known failure modes — so its
refusal/flag rates are deliberately pessimistic and **not genome-representative**; the genome
run yields the true population rates.

### The silent-failure discovery (the most important finding)

The raw run produced 32 narratives that looked like "refusals." Classifying them by
**Stage-1 discovery count** rather than by output string revealed three distinct
outcomes hiding behind one sentinel:

| Outcome | Count | What it actually was |
|---|---|---|
| True refusal (0 Stage-1 discoveries) | 22 | Correct — empty/contaminated timeline |
| API safety refusal (`stop_reason='refusal'`) | 1 | LDLRAD3 — correctly flagged |
| **Parse failure — data silently lost** | **9** | Stage 1 found 3–56 discoveries; Stage 2 wrote a full narrative that was **silently discarded** and fell back to the same sentinel |

The 9 parse failures split into two recoverable causes: **3 `max_tokens` truncations**
(the richest genes — MACROH2A1 had 56 discoveries) and **6 schema-validation rejects**
where one `null` field (e.g. `teleology[].evidence: null`) nuked an otherwise-perfect
1.0–2.4k-char narrative. Both are now fixed (null→"" coercion; max_tokens 8000→16000),
recovering all 9. The audit framework was blind to this because the parse-fail fallback
produced the same string as a legitimate refusal — so the headline flag count *undercounted
true failures by 9*. This is now closed by the R10 rule below.

### V0 → V1, both scored with the *hardened* rules

Two iterations of V1 were run: a first hardening pass (rule fixes + parser/token
fixes), then a final pass adding **index-based citation** (PMIDs resolved
deterministically from the timeline, never generated by the model) and the **V2
compressed-overview** synthesis contract. The final clean rerun ($21.69, 100/100,
0 parse failures) is the headline.

| | V0 (Opus 4.6, original) | V1 first pass | **V1 final (+index-citation +V2)** |
|---|---|---|---|
| **Flagged** | **56 / 100** | 6 / 100 | **2 / 100** |
| Outcome taxonomy | — | — | substantive 77, true-refusal 22, **parse-fail 0**, api-refusal 1 |

| Rule | V0 | first pass | **final** | Driver |
|---|---|---|---|---|
| R1 alias_collision | 12 | 0 | 0 | Tweak A (HGNC alias injection) |
| R3 paralog | 3 | 0 | 0 | locus-type awareness (fusion / `_N` dup-suffix) |
| R4 alt_product | 9 | 1 | 0 | non-coding symbol suppression |
| R5 recall_miss | 21 | 0 | 0 | EVIDENCE-ONLY → honest refusal |
| R6 disjoint | 7 | 1 | 1 | OXSR1 (preprint-cited → 0 PMID overlap) |
| R7 ungrounded citation | 17 | 2 | **0** | **index-citation — fabrication structurally impossible** |
| R8 uncited_synthesis | 7 | 1 | 1 | gap / preprint / corroborated-opener exemptions; OXSR1 only |
| R10 generation_failure | 14 | 1 | 1 | LDLRAD3 (API refusal); V0's 13 hidden failures now exposed |

The final 2 flags are **LDLRAD3** (R10 — API `stop_reason='refusal'`, uncontrollable)
and **OXSR1** (R6+R8 — a genuinely preprint-heavy gene whose bioRxiv-DOI citations
give 0% PMID overlap and 1/3 uncited, just over threshold). **R7 = 0**: the index-
citation architecture made citation fabrication and truncation impossible, not merely
rarer.

### Audit-rule hardening (what changed and why)

- **R10 → composite `generation_failure`** (was `model_safety_refusal`). Three subtypes:
  `model_safety_refusal` (API `stop_reason='refusal'`), `parse_failure` (fallback text
  **and** Stage-1 discoveries > 0 — the silent data loss above), `unexpected_refusal`
  (refusal sentinel with a non-empty timeline). A placeholder with 0 discoveries is the
  correct outcome and stays unflagged.
- **R8 precision** — three principled exemptions, none blunting leakage detection:
  (a) gap/coverage statements ("X not characterized in the available corpus") are
  prompt-sanctioned and excluded; (b) preprint citations (`[bioRxiv:DOI]`) are
  recognized as grounding (split_claims only saw PMIDs); (c) an uncited *opening*
  sentence is exempt **only when ≥ 2 cited body sentences corroborate it** (a faithful
  summary), so a PC-class leaked opener — which has ≤ 1 cited body sentence — still
  fires. R8 dropped 8 → 1 (DMRTC2, a genuinely under-grounded narrative).
- **R7 corpus-relationship subtyping** — keeps flagging every cited PMID absent from the
  corpus (the corpus-vs-summary check is the correct signal), but labels by relationship:
  `truncated_citation` (a proper prefix of a real corpus PMID — model corrupted a
  citation it had, e.g. `36`→`36451245`) vs `fabrication` (no corpus relationship — a
  genuinely invented PMID, e.g. FZR1 `31713835`). No digit-length heuristics.
- **R3 / R4 locus-type awareness** — R3 strips `_N` duplicate-row suffixes (C4A_2→C4A)
  and suppresses readthrough fusions whose opener contains the query gene (IQCJ→
  "IQCJ-SCHIP1"); R4 suppresses genes whose own HGNC symbol declares them non-coding
  (ZNF593OS), while a protein-coding symbol with a lncRNA narrative (MRLN) still flags.
- **Index-based citation (the structural fix for citation hallucination)** — the model
  no longer writes PMID digit strings at all (transcribing ~25 8-digit numbers deep in a
  generation is error-prone — the source of both fabrication and truncation). Stage 2
  cites each claim by the discovery's *index* (`[#3]`, the same indices it already uses
  for `mechanism_profile.supporting_discovery_ids`), and a deterministic resolver fills
  in the real PMIDs from the timeline after parsing. Every resolved citation is therefore
  a subset of the timeline's PMIDs (⊆ corpus), so **R7 fabrication/truncation cannot arise
  from generation** — confirmed: the three previously-flagged genes (FZR1, MACROH2A1, CAD)
  re-ran with 26–47 citations each, all in-corpus, R7 clear. The reader still sees normal
  inline `[PMID:…]`; resolution is invisible. The residual failure shifts from fabrication
  (invisible, serious) to wrong-index misattribution (a real PMID, mild) — a faithfulness-
  judge concern, not an R7 one.
- **V2 compressed-overview synthesis contract** — the diagnosis showed the narrative was
  *enumerating* (citing 76–91% of all timeline findings), treating the timeline as a
  checklist rather than synthesizing. The fix is behavioral, **not a length cap** (a cap
  would make length/coverage a forced number, not an honest measurement — and contradicts
  "length is not a validity proxy"): the prompt frames the narrative as the COMPRESSED
  overview (timeline/teleology/mechanism_profile hold the full record, shown separately)
  with an anti-enumeration self-check ("citing a large fraction = enumerating — stop and
  distill"). A two-round, multi-sample prompt experiment (`scripts/synth_prompt_experiment.py`)
  found this lean framing beat 3 "tighter" variants — *more* compression instruction made
  the model *more* enumerative. **Coverage ratio** (distinct findings cited ÷ total) is
  kept as a free, uncapped observable of synthesis-vs-enumeration; the final run compressed
  it to ~66% median (from 76–91%) with narratives reading as complete, well-themed
  syntheses.

### Retrieval audit of the 22 true refusals

Classifying each true refusal by papers actually retrieved: **21/22 are honest** — 7
zero-paper recall gaps (obscure genes with no `[Title]` hits) and 14 genuinely sparse
(1–7 papers, no on-target mechanism). The one outlier, **CAT (catalase)**, retrieved
100 papers yet extracted 0 discoveries — its corpus is dominated by papers about the
*animal* "cat" (visual cortex, retina). The refusal is correct-given-corpus, but it
exposes a retrieval-**precision** hole for ambiguous 3-letter symbols (a recommended
F1–F4 follow-up, Stage-0 scope).

### Honest residual after the final pass

Just **2/100** flags remain, both genuine or uncontrollable — and crucially **none is a
citation fabrication or a silent failure**:
- **LDLRAD3** (R10 `model_safety_refusal`) — the Anthropic API returns `stop_reason='refusal'`;
  no structural workaround, the gene is flagged and excluded.
- **OXSR1** (R6+R8) — a genuinely preprint-heavy gene: its mechanism is documented largely
  in bioRxiv preprints, so its DOI citations give 0% overlap with NCBI gene2pubmed (R6) and
  it sits just over the R8 uncited threshold (1/3). A correct surface-for-review, not a defect.

The earlier residuals all resolved: **FZR1/MACROH2A1** citation glitches are gone (index-
citation), **MRLN** cleared on the rerun, **DMRTC2** cleared under the V2 contract. The
22 honest refusals all emit one byte-identical sentinel ("Insufficient on-target evidence
to synthesize a narrative."), `stop_reason=end_turn` — a deterministic, machine-detectable
marker the outcome taxonomy and R10 key off.

### Pairwise quality comparison (queued)

The remaining reviewer-grade signal is the **pairwise head-to-head vs UniProt** —
Prometheus-8x7b (A100×2) judging each new narrative against its curated UniProt function
comment, blind + position-swapped. The job is queued (`run_pairwise_eval.py --reference
uniprot`); 83/100 cohort genes have UniProt text, intersecting 77 substantive narratives.
Win/tie/loss verdicts will be filled in here when the GPU allocation frees.

---

## Appendix: Model & architecture ablation *(answers the convergent ablation ask)*

The pipeline was swept across model versions and architectures on the **same 100-gene
cohort and the same cached corpus** (differences are attributable to the model/architecture,
not retrieval). This is a model-configuration comparison — it establishes *why* the
default is Sonnet 4.6 → Opus 4.8 — not a comparison against any prior version of the system.
Metrics below are the **deterministic Tier-1 layer** (free, no GPU); the Prometheus quality
layer (faithfulness + pairwise vs UniProt) runs on the finalists when the A100 queue frees.

`Stage 1 → Stage 2`, substantive narratives / 100, refusals, R1–R10 flags, R7 (ungrounded
citation), median coverage ratio, API cost:

| Variant | Stage 1 | Stage 2 | Subst | Refus | Flags | R7 | Cov | $ |
|---|---|---|---|---|---|---|---|---|
| s46_o45 | Sonnet 4.6 | Opus 4.5 | 97 | 2 | 6 | 0 | 60% | 18 |
| s46_o46 | Sonnet 4.6 | Opus 4.6 | 77 | 22 | 15 | 0 | 77% | 20 |
| s46_o47 | Sonnet 4.6 | Opus 4.7 | 77 | 22 | 12 | 0 | 78% | 22 |
| **s46_o48** (default) | Sonnet 4.6 | Opus 4.8 | 77 | 22 | 14 | 0 | 66% | 22 |
| s46_s46 (SS) | Sonnet 4.6 | Sonnet 4.6 | 85 | 14 | 16 | 0 | 65% | 21 |
| o48_o48 (OO) | Opus 4.8 | Opus 4.8 | 79 | 19 | 14 | 0 | 69% | 32 |
| o48_s46 (OS) | Opus 4.8 | Sonnet 4.6 | 83 | 15 | 13 | 0 | 67% | 31 |
| s45_o48 | Sonnet 4.5 | Opus 4.8 | 82 | 17 | 13 | 2 | 70% | 22 |
| h45_o48 | Haiku 4.5 | Opus 4.8 | 77 | 22 | 17 | 2 | 63% | 14 |
| s46_h45 | Sonnet 4.6 | Haiku 4.5 | 77 | 22 | 15 | 2 | 71% | 22 |
| direct_o48 | — (no Stage 1) | Opus 4.8 | 14 | 84 | 65 | 0 | — | 15 |
| direct_s46 | — (no Stage 1) | Sonnet 4.6 | 2 | 97 | 56 | 0 | — | 8 |

**Findings (deterministic):**
1. **Stage 1 (extraction) is load-bearing.** Removing it (the `direct_*` variants) collapses
   the pipeline — `direct_s46` produces 2/100 substantive narratives, `direct_o48` 14/100.
   The structured timeline is what lets Stage 2 synthesize; one-shot corpus→narrative refuses
   almost everything.
2. **The index-citation guarantee is model-dependent.** R7 (ungrounded citation) stays at 0 for
   every strong two-stage configuration, but every variant with a **Haiku or Sonnet-4.5** stage
   shows R7=2 — weaker models do not reliably follow the cite-by-index instruction and emit raw
   PMIDs that can fabricate. The structural guarantee holds *when the model obeys the contract*.
3. **Evidence-grounded refusal is a model-capability axis that switches on at Opus 4.6.** The raw
   gap — Opus 4.5 annotates 97/100, Opus 4.6–4.8 only 77/100 — was decomposed with a controlled
   test (no GPU): the 20 genes 4.5 annotated but 4.8 refused were re-synthesized through all four
   Opus models on the **identical Stage-1 timeline** (eliminating Stage-1 stochasticity). The gap
   persisted exactly — **4.5 wrote on 19/20, 4.6/4.7/4.8 on 1/20** — so it is a genuine model
   difference, not run-to-run variance. The single gene all four wrote (CAT) is the one where
   Stage 1 had actually extracted a discovery; all models correctly synthesize from real evidence.
   The *nature* of the difference is mild and specific: on an **empty** timeline, Opus 4.5 emits a
   gene-family-identity line derived from the symbol plus a gap clause ("KRTAP19-1 encodes a
   keratin-associated protein… remains uncharacterized") — citing **no PMIDs** (index-citation has
   nothing to resolve, so it is not fabricating citations); Opus 4.6 onward emit the bare refusal
   sentinel. So 4.5 mildly violates the EVIDENCE-ONLY contract by injecting symbol-level prior
   knowledge, while 4.6–4.8 honor it. This is a Tier-1 (deterministic) finding — it supports the
   choice of Opus 4.8 and shows the refusal discipline the whole pipeline relies on is itself
   model-dependent. (Source: the controlled empty-timeline / fixed-timeline sweep,
   `scripts/run_ablation.py` variant DBs.)

**Tier-2 plan:** the deterministic layer already rules out the dominated configurations (directs;
the R7-fabricating weak-model stages) for $0. Only the **finalists** — the Opus-generation curve
(`s46_o45/o46/o47/o48`) + OO (`o48_o48`) — go to Prometheus, judged on the **76-gene common
pass-set** (substantive in all five), blind + position-swapped, vs UniProt. Source:
`scripts/run_ablation.py --sweep` → `scripts/compare_ablation.py` (`results/ablation/comparison.csv`).

---

## Changes not requested

Five engineering changes were not explicitly requested by either reviewer but emerged
from the failure-mode analysis the dominant ask demanded. None is reviewer-driven, but
each is the *mechanism* by which the reviewer-driven numbers (lower R1–R6 flag
rate, higher faithfulness, no over-refusal on ATR-class genes) can be promised at all. Without
them, the rebuttal is a reframe; with them, it's a measured improvement.

### A. The single-pass redesign

The original two-pass pipeline (Round 1 → old R1–R3 structural gate → Round 2 → old
R4–R9 audit) was collapsed into a **single annotation pass** with a unified prompt per
stage. Round 1's recall-failure population (1,599 zero-discovery genes) and Round 2's
precision-failure population (520 symmetric-alias genes) are both handled upstream
by retrieval fixes, not a reactive second LLM round. The two-stage Sonnet→Opus
structure is retained; the round count went from two to one. What were R4–R9 are
retained as R1–R6 — a **regression tripwire** — if the tripwire fires at near-zero
on the genome rerun, the redesign is validated. R7–R10 (ungrounded-citation,
uncited-synthesis, memorization-probe, generation-failure) are new validity rules
added during the rebuttal work.

### B. The retrieval precision layer (F1–F4)

The diagnosis (see d5kp Major Revision #1) traced the residual flags to three
contamination modes — pan-gene catalogs, alias/homonym, and identity-mismatch
over-refusal. The fix is deterministic and entirely algorithmic. **Governing
principle:** retrieval precision must be *earned algorithmically*, never *borrowed
from human curation* — anchoring on a human-reviewed set (e.g. gene2pubmed) would
cap Affinage at human recall and forfeit the thesis that an LLM can surface
mechanism the curators missed.

| Fix | What it does |
|-----|--------------|
| **F1** Hard-exclude catalog papers | Compute per-PMID gene fan-out across the corpus; drop any PMID above the fan-out threshold (static seed: 262 PMIDs in >50 genes, 8.2% of all slots). Recomputed per run so the denylist tracks new catalog papers. |
| **F2** Alias-collision precision at fetch | Restrict the `[Title]` query to canonical + previous symbols for genes whose HGNC alias is itself a canonical symbol of another gene. Stops GRID1/GRID2/SLC16A4-class contamination *before* it enters the corpus. HGNC is a naming authority for symbol identity, not a literature-curation set — this does not violate the no-human-curation principle. |
| **F3** gene2pubmed as contamination tripwire only | gene2pubmed is human-curated; using it for ranking/filtering would cap Affinage at human recall. Repurposed for one job: a disjointness alarm fed to Stage 2's refusal decision. Never replaces the corpus, never ranks by it, never restricts to it. |
| **F4** Algorithmic specificity ranking | Replaces citation-rank with: (1) inverse fan-out weight, (2) symbol appears as primary subject of the title, (3) citation count as final tiebreak only. Inverts the bias that floated BioPlex/cDNA-dump papers to the top. |

### C. How each R-rule is covered

The redesign moves old R1–R3's *function* upstream into F1–F4, eliminating the need
for those rules as runtime checks. Old R4–R9 are kept as a regression tripwire
under the new contiguous numbering R1–R6 (target ≈ 0 on the genome rerun).
R7–R10 are new additions with no old-R mapping; see the rows below the table.

| Rule | What it caught | Now resolved by |
|------|----------------|-----------------|
| Old R1 (gone) | zero-discovery (1,599 genes) | F1 + F4 — catalogs removed, real papers surface; no gene2pubmed swap |
| Old R2 (gone) | symmetric alias (520 genes) | F2 — colliding alias dropped from the query at fetch |
| Old R3 (gone) | corpus disjoint from gene2pubmed | F3 — repurposed as the contamination tripwire feeding Stage 2 |
| R1 (was R4) | alias collision in narrative | F2 (source) + Stage-1 residual guard |
| R2 (was R5) | cross-species homonym opener | F2 + Stage-1 guard |
| R3 (was R6) | paralog opener | Stage-1 paralog guard + F4 |
| R4 (was R7) | alt-product narrative | Stage-1 alt-product exclusion |
| R5 (was R8) | refusal with rich corpus | Stage-2 coherence-based refusal + F1/F4 (real papers reach the top) |
| R6 (was R9) | narrative-corpus disjoint | F4 + F3 tripwire |
| R7 (new) | ungrounded citation: PMID cited but never in corpus | Deterministic post-synthesis check; subtyped `fabrication` vs `truncated_citation` by corpus relationship; genome-wide, $0 |
| R8 (new) | uncited_synthesis: uncited body claims over threshold | Deterministic; gap/preprint/corroborated-opener exemptions; Stage-2 citation enforcement is the prompt-side prevention |
| R9 (new) | memorization probe (composite): empty-corpus refusal + wrong-corpus grounded fraction | Active probes requiring fresh LLM runs; cohort-scale only; stored in `gene_memorization_probe` |
| R10 (new) | generation_failure: API refusal **or** parse-failure/over-refusal with a non-empty timeline | Deterministic; composite of `model_safety_refusal` / `parse_failure` / `unexpected_refusal`; closes the silent-data-loss gap |

### D. Locked design decisions

| # | Decision | Choice |
|---|----------|--------|
| A | Catalog papers | Hard-exclude (recompute denylist per run; static seed = 262 PMIDs in >50 genes) |
| B | gene2pubmed | Contamination tripwire only — never a ranking signal, filter, or fallback corpus. Precision earned algorithmically. |
| C | Identity anchor | Refuse only on measured corpus contamination, never on identity-mismatch with the curated name |
| D | Pipeline | One pass; two-stage Sonnet→Opus structure retained |
| E | Length | Char budget anchored to UniProt's function-length distribution, not a sentence count; length is not a quality metric |
| F | Baseline | Current production database is the V0 baseline — archived as `results/affinage.db.gz`; the rerun overwrites `results/affinage.db` in place |
| G | Cohort | 100 genes, 50/50 failure/control, persisted to `results/cohort/cohort.txt`, identical for every comparison |
| H | Harness reuse | `compare(candidate_db, reference_db)` runs unchanged on `results/100_gene.db` now and on the full `results/affinage.db` after the rerun |

### E. Small infrastructure changes (enablers, surfaced during eval refactor)

These are book-keeping items, not reviewer-driven:

- **`init_db` now creates the denormalized projection tables** (`gene_mechanistic_narrative`, `discovery_pmid`, `gene_discovery`, …) it always assumed existed. In the production DB these were a legacy artifact never re-created by the codebase; a fresh cohort DB had none of them, which the 2-gene smoke surfaced. The deterministic gate would have crashed on a real variant DB without the fix.
- **Cohort runner loads `.env`** like the other production scripts (`run_batch.py`, `annotate_gene.py`).
- **Audit detector context-DB split** — `detect_flags(narrative_db, context_db=None)` lets the deterministic R1–R6 check run on a candidate DB (the new pipeline's output) while reading gene-intrinsic context (aliases, UniProt function length) from the V0 baseline; parity-proven against the production-DB single-call invocation.
- **Parser robustness + token budget (built).** Stage-2 narratives are no longer silently discarded: a `null` string field is coerced to `""` (one null field used to nuke a full rich narrative), and the Stage-2 `max_tokens` default was raised 8000→16000 so the richest timelines (MACROH2A1: 56 discoveries) no longer truncate mid-JSON. Together these recovered 9 genes on the 100-gene run.
- **Ungrounded-citation guardrail (built as R7) + structural prevention.** R7 is a deterministic post-synthesis check that flags any cited PMID absent from the corpus, subtyped `fabrication` vs `truncated_citation`. The prevention is now **structural, not prompt-based**: index-based citation means the model never writes a PMID (it cites discovery indices, resolved deterministically from the timeline), so fabrication/truncation cannot occur — R7 went to 0 on the final run.

### F. Audit suite expansion (R7–R10)

Four new validity rules added during the rebuttal work; they catch failure modes R1–R6 do not:

- **R7 ungrounded citation** — deterministic, genome-wide, $0: checks each cited PMID against the gene's corpus and fires when any PMID was never shown. Subtyped by **corpus relationship** (no digit-length heuristics): `truncated_citation` (the token is a proper prefix of a real corpus PMID — a corrupted citation the model had) vs `fabrication` (no corpus relationship — a genuinely invented PMID). On the first hardening pass this split 3 fires into 2 fabrications + 1 truncation; after index-based citation was added (model cites discovery indices, PMIDs resolved deterministically), **R7 dropped to 0** — fabrication/truncation became structurally impossible. R7 now serves as a should-always-pass tripwire on the resolver.
- **R8 uncited_synthesis** — deterministic, genome-wide, $0: fires when uncited body claims exceed the threshold. Three precision refinements now applied (not "planned"): gap/coverage statements are exempt (prompt-sanctioned), preprint `[bioRxiv:DOI]` citations are recognized as grounding, and an uncited opening sentence is exempt only when ≥ 2 cited body sentences corroborate it (faithful summary vs PC-class leaked opener). The PC false positive from the smoke is resolved.
- **R9 memorization_probe** — composite, active, cohort-only: (a) empty-corpus refusal probe (must fire; if model produces output instead = `memorization_empty_corpus`) and (b) wrong-corpus grounded fraction (must be ≥ 0.5; if < 0.5 = `memorization_wrong_corpus`). Empty-corpus takes priority when both sub-probes fail. 5-gene smoke: 100% empty-corpus refusal, 1.0 wrong-corpus grounded fraction — both clean.
- **R10 generation_failure** — deterministic, composite (was `model_safety_refusal`). Subtypes: `model_safety_refusal` (API `stop_reason='refusal'`), `parse_failure` (parse-fallback text with Stage-1 discoveries > 0 — silent data loss), `unexpected_refusal` (refusal sentinel with a non-empty timeline). A placeholder with 0 discoveries is the correct outcome and stays unflagged. This is the rule that closes the silent-failure gap the 100-gene run exposed (9 genes).

### G. Stage-prompt precision improvements (Tweak A / C / D / E)

Four targeted prompt modifications applied after the pre-prompt smoke; see "Prompt modifications applied" in the smoke appendix for per-gene effect details:

- **Tweak A — Stage-1 alias injection** (`affinage/annotate.py`): HGNC aliases threaded into `mine_timeline`'s user prompt. Rescued PC from an ambiguous-symbol recall miss; general defense against synonym-gap retrieval failures.
- **Tweak C — Stage-2 per-sentence citation enforcement** (`affinage/synthesize.py`): SYSTEM_PROMPT mandates every declarative sentence carry a PMID in-line. Fixed PEF1 training-data leakage (R8/uncited_synthesis). Provides structural defense against the OO-style failure at inference time.
- **Tweak D — Stage-2 length scaling** (`affinage/synthesize.py`): narrative length scales to extracted finding count. Prevents padding on sparse timelines without imposing a fixed cap on rich ones.
- **Tweak E — Stage-2 EVIDENCE-ONLY governing principle** (`affinage/synthesize.py`): added as the top-level rule of the synthesis prompt. *"The provided timeline IS the gene's knowledge boundary."* The model must NOT draw on prior knowledge of the gene's general biology, canonical function, taxonomy, protein family, or any training-data background — even the opening identifier sentence (previously exempted under Tweak C) must cite a timeline PMID. Gap statements are explicitly carved out as factual coverage assertions that do not require a PMID. Together with the Tweak-C citation requirement, this makes the synthesis prompt the strongest possible defense against the NsAE memorization concern: the corpus is the model's only legitimate source of gene-specific knowledge. A concurrent prompt audit (`aef74b3`) confirmed neither stage prompt contains arbitrary topic exclusions; all retained EXCLUDE rules are justified by the mechanistic-only scope (e.g., non-mechanistic paper types, non-protein locus products).

- **Tweak F — synthesis-with-reasoning framing** (`affinage/synthesize.py`): the Stage-2 prompt frames the role as *synthesis using biological reasoning* — the connective logic that binds the timeline's findings into one picture is the model's to construct — while hard-constraining **citations and gene-specific facts** to the timeline. This corrects an over-restrictive "contribute no knowledge" framing that would have suppressed the reasoning a good narrative needs; only the *evidence* is fixed, not the synthesis. All internal audit-rule names were removed from the prompt (they are QC knowledge, not model instructions). The prompt stays strict on opener citation (Tweak E unchanged); the R8 detector independently tolerates a *corroborated* summary opener. (An interim "citation-fidelity" rule — reproduce PMID digit strings verbatim — was tried here but **superseded by Tweak G**, which removes PMID transcription entirely.)
- **Tweak G — index-based citation** (`affinage/synthesize.py`): the model cites each claim by discovery index (`[#3]`) instead of writing a PMID; `resolve_index_citations()` fills in the real PMIDs from the timeline after parsing. Because PMIDs are looked up, not generated, citation fabrication and truncation are **structurally impossible** (R7 → 0 on the final run). The reader still sees inline `[PMID:…]`. This is the definitive fix for the NsAE confabulation concern — stronger than any prompt instruction, since it removes the error-prone transcription step rather than asking the model to be careful.
- **Tweak H — V2 compressed-overview synthesis contract** (`affinage/synthesize.py`): replaces the old length rule with a behavioral anti-enumeration framing (the narrative is the compressed overview; the full record lives in the timeline/teleology/mechanism_profile; "citing a large fraction = enumerating — stop and distill"). **No length cap** — length and coverage ratio stay free, honest observables (a cap would make them circular and contradict "length is not a validity proxy"). Chosen by a two-round multi-sample experiment over 6 framings; the lean version beat every "tighter" variant (more compression instruction → more enumeration). Compressed coverage from 76–91% to ~66% median while staying accurate and complete.
