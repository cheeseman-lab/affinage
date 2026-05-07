# Affinage — Roadmap & Status

Last updated: 2026-05-07.

The pipeline, the data, and the paper draft are done. Before
submission we have one more pass on the public surface (UI tonal
redesign + surface the flagged-gene list + polish the graph viewer),
then a paper read-through, then the manual submission ceremony.

---

## Pre-submission punch list — ordered

1. **UI tonal redesign** — current state reads as half-finished
   (the previous iteration was over-decorated, this one over-corrected
   into bare). Target: cleaner, scientifically grounded, no editorial
   affectations. Pass driven by:
   - A standalone spec at `web/UI_REDESIGN.md` (next step) that
     describes the intended look + per-page behaviour without
     prescribing CSS tokens.
   - The `/frontend-design:frontend-design` tool consumes that spec
     and produces the UI implementation.

2. **Flagged-gene index page** — the deterministic R4–R9 detector
   flags 199 narratives; right now they only surface as a banner on
   the per-gene page. Add an indexed view (sortable by tier / rule /
   UniProt-band) so a reader can browse the full flagged set rather
   than discovering it gene-by-gene.

3. **Literature-graph viewer polish** — `/graph/{symbol}` works but
   feels rough: layout twitches between cose-bilkent and concentric;
   2-hop view easily produces a hairball; node labels overlap at
   small zoom. Pass: better default layout for typical neighbourhood
   sizes, label collision avoidance, smaller-default 1-hop.

4. **Paper read-through end to end** — once the live viewer reads
   well, do a final read of `paper/icml2026/affinage.tex` to catch
   stale numbers and tonal residue from earlier iterations.

5. **Submission ceremony** (manual, user-driven, ~30 min total):
   - **Zenodo DOI on `results/affinage.db`** → paste into paper, rebuild PDF.
   - **GitHub release tag** `v1.0-icml` on `cheeseman-lab/affinage`.
   - **ICML GenBio portal upload** — anonymization + page-count check.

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
| Two-pass annotation pipeline | DONE | Pass 1 + R1∪R2∪R3-gated Pass 2 |
| Structural QC rules (R1/R2/R3) | DONE | `affinage/qc_rules.py`; upstream of LLM |
| Output-side concordance rules (R4–R9) | DONE | `affinage/audit_rules.py`; reproducible from `affinage.db` |
| Deterministic detector script | DONE | `scripts/detect_audit_flags.py` → `results/audit_flags.csv` |
| UniProt prefetch fix | DONE | Primary `geneName.value` match in `affinage/prefetch.py`; cache refreshed via one-shot now committed |
| Live web service (FastAPI + MCP) | DONE | https://affinage-production.up.railway.app |
| Per-gene literature-graph viewer | DONE | `/graph/{symbol}` cytoscape.js |
| Audit-flag banner on flagged genes | DONE | Reads `results/audit_flags.csv` |
| Paper draft (ICML GenBio short paper) | DONE | `paper/icml2026/affinage.tex`, builds clean, body 4 pages |
| Codebase cleanup pass | DONE | 17 → 11 scripts, 12 GB → 5.4 GB results dir |

---

## Post-submission queue

### Higher priority

1. **TMEM107-class refusal-text leakage** — when Round 2 declines, the
   placeholder string ("Parse failed", refusal-corpus message) lands in
   `gene_open_model.open_model` for ~134 genes (caught as Tier 2 by R8).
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
