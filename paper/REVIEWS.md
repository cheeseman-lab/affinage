# Affinage — Peer Reviews (ICML 2026)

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
   rules (R1–R9) is a solid systems contribution. Handling gene name collisions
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
- **No full-text access systematically misses critical mechanistic detail**
  (methods, results, supplementary). Abstracts are often compressed, simplified,
  or speculative; combined with the enforced declarative synthesis style this
  risks overconfident, incorrect annotations. Either extend the pipeline to
  full-text or provide a quantitative analysis of information loss and its
  effect on correctness — not just a limitations paragraph.
- **No explicit mechanism/evaluation for linguistic and epistemic complexity**
  (negation, hypotheses, contradictory findings). Risk of treating rejected
  hypotheses as confirmed results. Address via improved extraction (entailment
  models, cross-verification) or empirical error-case analysis.
- **Expand the evaluation framework beyond coverage to real utility.** Producing
  longer/more numerous annotations than UniProt does not establish usefulness or
  reliability. Evaluate downstream-task impact (gene function prediction,
  pathway inference) and whether the added information improves or degrades
  performance.
- **(Future) Reconsider structural QC rules as a quality proxy.** R1–R9 catch
  corpus-level and formatting issues but not semantic correctness — a narrative
  can pass all structural checks and still be biologically wrong. Acknowledge
  this and incorporate semantic validation (cross-model verification,
  consistency checks, expert review).

### Minor Revisions
- Justify and evaluate the enforced 3–4 sentence narrative format; it may
  distort complex mechanisms, force inclusion of weak evidence, or omit nuance.
  An ablation / qualitative comparison of synthesis lengths would help.
- More comprehensive ablations and sensitivity analyses: prompt design, the
  exclusion of existing databases during synthesis, and the LLM choice (Sonnet
  vs Opus).
- Failure-case analysis is limited to structural issues; semantic errors are not
  examined. Include detailed examples of incorrect/misleading annotations and
  their causes.
- Reproducibility of the extraction criteria and prompts is not fully clear —
  sensitivity to prompt wording or model updates is uncertain.

### Questions
- How accurate are the extracted mechanistic findings vs expert-curated
  databases or manual annotation?
- Can the authors provide a benchmark against a gold-standard dataset?
- How does the system handle negation, contradictory findings, or hypothesis
  statements in abstracts?
- How does annotation quality change with full-text articles instead of
  abstracts?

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
- Claims records are available through REST API and MCP at
  `https://affinage.wi.mit.edu`, **however the link seems to be down as of the
  time of writing of the review.**
- Uses deterministic rules but misses subtle failures.
- Did not check for LLM memorization of results or contamination.

> Overall this is a solid paper on generating gene annotations with LLMs that are
> potentially useful for downstream tasks, with several QA processes. For future
> improvements: try this technique with full papers, check for potential
> contamination of papers not in the evidence set (perhaps with verbatim
> elicitation tests without internet access), and do a blind test between LLM and
> expert generated annotations.

**Rating:** 7: Good paper, accept
**Confidence:** 4: confident but not absolutely certain

---

## Synthesis — convergent asks (both reviewers)

1. **Factual-correctness evaluation against a gold standard** *(the dominant,
   unanimous ask)* — manually curated benchmark and/or comparison to
   expert-curated DBs; failure-mode analysis; d5kp wants error rates, NsAE wants
   a blind LLM-vs-expert test.
2. **Negation / hypothesis / contradiction handling** — show the pipeline does
   not treat rejected hypotheses as confirmed results.
3. **Contamination / memorization check** — verbatim elicitation tests without
   internet (NsAE), cross-model verification (d5kp).
4. **Abstract-only information loss** — quantify, don't just acknowledge.
5. **Structural QC ≠ semantic correctness** — state explicitly.

### API-surface gaps

1. **No verdict/QC exposed.** Neither tool returns `gene_judge.verdict` or
   `gene_audit_flag`. So the rich gate (catching `WRONG_GENE` alias-collisions,
   etc.) isn't reachable via the API — the only gating signal it gives is the
   narrative text itself (refusals begin with "No mechanistic…" /
   "Insufficient…", per Affinage's own badge logic). Text-gating catches the
   refusals but misses the ~5 `WRONG_GENE` cases (those return
   confident-but-wrong narratives, indistinguishable from good ones without the
   verdict).
2. **No alias resolution.** `get_mechanistic_narrative` / `get_gene` do
   exact-match on symbol — `ZNRD1` returns "Gene not found" even though Affinage
   has it as `POLR1H`. The `gene_hgnc_alias` table that would resolve it is
   DB-only, not in the API. So API-only ⇒ no alias recovery (ZNRD1/TWISTNB fall
   to UniProt backup instead).

### Quick wins
- **Two-stage pipeline diagram** — NsAE found the architecture confusing on first
  read. Cheapest point gain available.
- Justify / ablate the 3–4 sentence narrative format.
- Ablations: prompt design, DB-exclusion-during-synthesis, Sonnet vs Opus.
- Semantic (not just structural) failure-case examples.

### Operational
- **Site availability** — `affinage.wi.mit.edu` was unreachable when NsAE
  reviewed (~19 May 2026), though it returned HTTP 200 across `/`, `/api`, and
  `/gene/CDCA3` on 25 May 2026. Likely intermittent (Railway sleep/cold-start).
  A paper advertising a live resource should harden uptime before camera-ready.

### Existing assets toward the correctness eval
- The Haiku LLM-judge audit that flagged **657 suspect verdicts** (staged for
  operon re-adjudication) is the seed of the validity benchmark both reviewers
  want.
- **1,766 novel-vs-UniProt** annotations and `results/audit_flags.csv` give a
  natural gold-standard comparator.
