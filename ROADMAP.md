# Affinage — Roadmap & Status

Last updated: 2026-05-07.

**ICML GenBio 2026 short-paper submission deadline: 2026-05-08 AoE
(tomorrow).** Pipeline, data, and paper draft are done; the remaining
pre-submission work is a UI tonal pass, a paper writing pass
(workshop-fit reshaping — see below), and the manual submission
ceremony.

---

## Pre-submission punch list — ordered

1. **UI tonal redesign** — IN PROGRESS in a parallel session. Current
   state reads as half-finished (the previous iteration was
   over-decorated, this one over-corrected into bare). Target: cleaner,
   scientifically grounded, no editorial affectations. Driven by the
   approved spec at `web/UI_REDESIGN.md`; `/frontend-design:frontend-design`
   consumes that spec and produces the UI implementation.

2. **Paper read-through** — split into two halves.
   - **(a) Numbers pass — DONE 2026-05-07.** Every quantitative claim
     re-verified against `results/affinage.db` (post-Pass-2 state) and
     the regenerated `paper/fig*.png`; ~21 fixes applied to
     `paper/icml2026/affinage.tex` (model versions, Stage 1/2 token
     totals, fig-1 tan-region count, 1..4-discovery bucket, the entire
     §Concordance binning, App.wins lede, R9 documentation, audit-flag
     tier table, schema-fail count, partner-mention exact total).
   - **(b) Writing pass — TODO, Operon.** Hand-off via the
     Workshop-fit reshaping section below. Numbers are now stable; the
     writing pass should not touch quantitative claims.

3. **Submission ceremony** (manual, user-driven, ~30 min total):
   - **Zenodo DOI on `results/affinage.db`** → paste into paper, rebuild PDF.
   - **GitHub release tag** `v1.0-icml` on `cheeseman-lab/affinage`.
   - **ICML GenBio portal upload** — anonymization + page-count check
     (currently 12 PDF pages, body ends mid-page-3, well under 4-page
     short-paper budget; submission-mode `\usepackage{icml2026}` already
     anonymizes the cover to `Anonymous Authors`).

### Descoped / deferred to post-submission

- **Flagged-gene index page.** Per `web/UI_REDESIGN.md` §4.3, flagged
  genes surface only via the per-gene chip + banner; no separate
  `/flagged` route.
- **Literature-graph viewer polish.** Per `web/UI_REDESIGN.md` §4.4,
  out of scope for this UI pass; only the cose-bilkent → built-in cose
  layout-extension fix is folded in.

---

## Workshop-fit reshaping (open decision before edit pass)

The ICML 2026 GenBio workshop (submission deadline 2026-05-08 AoE) is
framed around **two paradigms — Generative AI and Agentic AI — and
explicitly asks how they relate**. The current draft never uses the
words "agent" or "agentic"; it reads as a static-pipeline resource
paper. Affinage is in fact an agentic system (multi-stage tool-using
LLM workflow with a deterministic self-correction gate and an
LLM-judge-free evaluation layer), but that framing is not surfaced.
The numbers, methods, case study, and concordance analysis do not need
to change.

**Listed workshop topics that map cleanly onto Affinage as already
built:**

- *Agent-based systems for hypothesis generation, experimental
  planning, and closed-loop wet-lab integration* — Stage 0 corpus
  assembly + Stage 1 keep/exclude classifier + Stage 2 identity-anchored
  synthesis + R1∪R2∪R3-gated Pass 2 retry is a closed-loop agentic
  workflow on the literature side, with the live MCP server already
  exposing per-gene narratives to downstream agents.
- *Benchmarks and evaluation frameworks for autonomous scientific
  systems* — R1–R3 (structural QC) and R4–R8 (output-side concordance)
  are an LLM-judge-free, fully reproducible evaluation framework for
  an LLM scientific agent. This is the strongest topic-fit and is
  currently buried as "audit rules."
- *Human-AI collaboration paradigms in biological research* — the
  audit-flag banner on the live viewer is a concrete human-AI
  collaboration affordance: the agent surfaces its own flagged outputs
  to the human reader rather than silently dropping them.

**Workshop framing questions the paper could answer in a sentence
each, currently doesn't:**

- *In what biological problems is agentic AI necessary?* — Pass 2 is
  the answer: agent corpus assembly is fragile under symbol collisions
  (CDPF1 / p21); the agent + deterministic gate + augmented retry is
  what closes the 247 → 118 hard-miss gap.
- *How should we evaluate AI agents that participate in biological
  discovery?* — R1–R8: deterministic, regex+SQL, zero LLM in the
  evidentiary chain, reproducible from `affinage.db`.
- *What is the role of human scientists in an era of AI-driven
  hypothesis generation?* — the audit-flag banner answer above.

**Edit scope to add this framing without breaking the read-through
or the page budget** (estimate +200–300 words, removable from existing
descriptive text):

- **Title:** add an agentic angle (working option:
  *"Affinage: An Agentic LLM Pipeline for Genome-Scale, Mechanism-Grounded
  Gene Annotation with a Deterministic Evaluation Layer"*).
- **Abstract:** one sentence framing the system as agentic and one
  sentence framing R1–R8 as the evaluation layer.
- **Introduction:** one paragraph positioning against agentic AI for
  scientific discovery; cite the workshop framing questions in
  passing.
- **§Pass 2 (Methods):** one sentence reframing the structural gate
  as an agentic self-correction loop.
- **§Limitations:** rename / reframe the R4–R8 paragraph as an
  *evaluation framework* contribution rather than an audit afterthought.
- **§Conclusion (new, ~3 sentences):** answer the three workshop
  framing questions explicitly.

What we explicitly will *not* do in this pass: rewrite methods,
re-run any data, change figures, or expand beyond 4 body pages.

---

## Spend ledger

| Pass | Cost | Notes |
|---|---:|---|
| v1 genome run (Stage 1 + Stage 2) | $3,886.71 | 19,291 narratives, 2026-04-29 |
| Round 1 zero-discovery retry (sunk into v1) | $63 | Already counted above |
| Pass 2 (R1∪R2∪R3 retry, 6,049 genes) | $1,047.27 | Augmented corpus + identity-checked prompts |
| **Total LLM spend** | **$4,933.98** | Within original $5,000 budget |

The output-side R4–R9 detector adds **\$0** (regex + SQL only).

---

## Architecture as shipped

| Layer | Status | Notes |
|---|---|---|
| Single-pass annotation pipeline | DONE | Stage 1 → Stage 2; structural R1–R3 superseded by the F1–F4 retrieval precision layer (`corpus_filter.py`) |
| Output-side concordance rules (R1–R10) | DONE | `affinage/audit_rules.py`; reproducible from `affinage.db` (legacy two-pass `qc_rules.py`/`run_round2.py` removed) |
| Deterministic detector script | DONE | `scripts/detect_audit_flags.py` → `results/audit_flags.csv` |
| UniProt prefetch fix | DONE | Primary `geneName.value` match in `affinage/prefetch.py`; cache refreshed via one-shot now committed |
| Live web service (FastAPI + MCP) | DONE | https://affinage.wi.mit.edu |
| Per-gene literature-graph viewer | DONE | `/graph/{symbol}` cytoscape.js |
| Audit-flag banner on flagged genes | DONE | Reads `results/audit_flags.csv` |
| Paper draft (ICML GenBio short paper) | DONE | `paper/icml2026/affinage.tex`, builds clean, body 4 pages |
| Codebase cleanup pass | DONE | 17 → 11 scripts, 12 GB → 5.4 GB results dir |

---

## Post-submission queue

### Higher priority

1. **TMEM107-class refusal-text leakage** — when Round 2 declines, the
   placeholder string ("Parse failed", refusal-corpus message) lands in
   `gene_mechanistic_narrative.mechanistic_narrative` for ~134 genes (caught as Tier 2 by R8).
   v2 fix: write a NULL or a structured refusal sentinel rather than
   the raw placeholder, so the viewer renders cleanly and downstream
   consumers don't ingest the error string as content.

2. **Tier-1 rewrite list (17 genes)** — paralog-opener and
   alias-collision narratives the deterministic detector flagged.
   Rewrite candidates need either (a) a manual narrative edit, or
   (b) a Pass-3 retry under a stricter Stage-1 classifier prompt.

3. **Full-text retrieval (PMC OAI-PMH)** — paper-section limitation
   #1. Methods/results/supplement-only mechanism doesn't reach
   abstract-only Stage 1. Adding a full-text path likely closes most
   of the residual hard-miss cell (118 genes, 0.61%).

4. **Cross-species symbol filter** — narratives like ABI3 (plant
   ortholog) and SLA2 (yeast Sla2p) escape R5 because the opening is
   grammatically clean. Either an HGNC-orthologue cross-check at
   Stage 0 or a stricter species-mention regex would catch them.

### Section 2 — meta-analyses (lower priority, post-submission)

5. **Mechanism-profile clustering** — cluster the 17,065 profiled
   genes by (activity, localization, partners, complexes) vectors;
   surface under-annotated functional partners and "lonely"
   mechanism terms that are likely hallucinations.

6. **Deorphan story surfacing at scale** — programmatic ranking of
   genes whose mechanism corpus is dominated by post-2020
   high-citation papers. Output: a top-100 deorphan-acceleration
   list. Live `/graph/{symbol}` is the exploration path; the
   ranking is the next layer.

7. **Teleology gap analysis** — 178,710 `teleology.gaps` entries form
   a structured "what is unknown" corpus. Two analyses: per-gene
   experiment-prioritization rank, and field-level gap clustering
   ("the field has N genes with no identified substrate").

8. **Partner-graph audit** — compare the 82,684 partner mentions
   against STRING/BioGRID for recall. Output: a per-edge confidence
   score and a release-quality interactome subset.

### Operational maintenance

9. Quarterly `build_depmap_summary.py` refresh (DepMap release cycle).
10. Periodic `build_gene_universe.py` refresh (HGNC drift).
11. Incremental rerun mode (`run_batch.py --incremental` already
    exists; codify a quarterly cadence).

---

## What we explicitly decided NOT to do

- **No LLM-judge audit in the paper.** Haiku 4.5 over-flagged thin-UniProt
  cases as wrong-gene; we replaced the audit with the deterministic
  R4–R9 detector. Numbers in the paper are reproducible from
  `affinage.db` alone, with no LLM in the evidentiary chain.
- **No public deorphan ranking page.** The original `/deorphans` route
  was pulled because the score was unvalidated. The literature
  partner-graph viewer at `/graph/{symbol}` is the exploration
  surface; it does not make a ranked claim.
- **No static HTML viewer.** The 965-MB single-file viewer was deleted;
  the live FastAPI/MCP service supersedes it.

---

## Pipeline state at a glance

```
Pass 1  (genome-wide)
   └─ Stage 0 → Stage 1 → Stage 2 → DB upsert (auto-reindexes)

R1 ∪ R2 ∪ R3 (computed from DB; no LLM)
   └─ Pass 2 retry on 6,049 flagged genes
       └─ Stage 1 ROUND2 → Stage 2 ROUND2 → DB upsert

R4 – R9 (computed from DB; no LLM, no API)
   └─ scripts/detect_audit_flags.py → results/audit_flags.csv
   └─ flagged narratives carry a banner on the live viewer
```

DB: 2.0 GB SQLite, 19,291 records, served read-only by the live
FastAPI service and the MCP server. One pre-Round-2 backup retained
for reproducibility.
