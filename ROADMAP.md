# Affinage — Roadmap & Status

Last updated: 2026-05-07. Most of section 1 is done; sections 4 (web/API/MCP)
and the live deployment are also done. Remaining work is the paper rebuild
and a few targeted analyses.

---

## TODAY — submission punch list (ICML GenBio 2026, 2026-05-07)

**Active right now:**
- [ ] Refined Haiku audit (full genome, 7-class) — RUNNING in background
- [ ] Wait for completion + verify new verdict distribution

**Then, in order:**

1. [ ] **Analyze refined-audit results** — verdict distribution by stratum,
   compare against pre-fix counts; identify final paper-headline numbers
   (~$15 spent, ~15 min compute + 10 min analysis).

2. [ ] **Spot-check ~10 verdicts per category** — quick sanity that
   CANONICAL/PARTIAL_TANGENT/etc. are landing where expected. Update prompt
   if a class is being misused.

3. [ ] **Apply paper edits** to `paper/icml2026/affinage.tex` per the
   `paper/RESHAPE_PROPOSAL.md` plan. Substitute the corrected numbers.
   Methods section: introduce Round 2 architecture cleanly. Limitations
   section: cite the new bright-line rate. (~1.5–2h focused work)

4. [ ] **Regenerate figures** fig1–fig4 via `scripts/make_paper_figs.py`.
   Post-Round-2 + post-UniProt-fix data. (~15 min)

5. [ ] **Hand audit n=100** (free, gold standard, ROADMAP §1.5) — one of
   you reads 100 randomly-stratified narratives and scores them
   {correct / partially correct / hallucinated / off-target}. Calibrates
   the LLM judge against human ground truth, gives the headline number
   for the paper. (~30 min) — OPTIONAL but recommended.

6. [ ] **Build PDF**, read through end-to-end. (~30 min)

7. [ ] **Commit pass** — many uncommitted scripts (run_round2.py,
   run_haiku_audit.py, qc_rules.py, refresh_uniprot.py, audit scripts,
   bug fix to db.py + prefetch.py, etc.) + ROADMAP + RESHAPE_PROPOSAL.
   3 logical commits. (~10 min)

8. [ ] **Zenodo DOI on `affinage.db`** for the data availability section.
   (~15 min — login, upload, get DOI, add to paper)

9. [ ] **Code release tag** on GitHub (e.g. `v1.0-icml`). (~2 min)

10. [ ] **Submit to ICML GenBio portal**. Walk-through: deadline check,
    anonymization check, page-count check. (~15 min)

**Total today:** ~3–4 h focused work after the audit lands.

---

## Spend to date

| Pass | Cost | Notes |
|---|---:|---|
| v1 genome run (Stage 1 + Stage 2) | $3,886.71 | 19,291 narratives generated 2026-04-29 |
| R1 zero-discovery retry (sunk in v1) | $63 | Already counted in v1 |
| Pilot Haiku audit (701 genes) | $0.89 | Stratified verdict pilot |
| Audit expansion (4,062 flagged genes) | $4.70 | Fills out the labeled set |
| Round 2 retry (R1 ∪ R2 ∪ R3, 6,049 genes) | $1,047.27 | Augmented corpus + identity-checked prompts |
| Genome-wide validation (Haiku, 19,291 genes) | $23.18 | Post-Round-2 5-class audit |
| Refined audit (Haiku, 19,291 genes, 7-class) | ~$15 | Post-UniProt-fix, in progress |
| **Total to date** | **~$4,977** | Within original $5,000 budget |

---

## Section 1 — QC structural rules

The methodology has converged on **two-pass**: (1) v1 title-search annotation
of all 19,291 genes, (2) Round 2 re-annotation under augmented corpus +
identity-checked prompts for genes flagged by structural rules R1/R2/R3.
Paper-defensible: no LLM-derived quality grade triggers retries (the LLM
audit is descriptive only).

### 1.1 Round 2 (R1 ∪ R2 ∪ R3) — DONE

- 6,049 genes re-annotated. 4,450 recovered (n_disc > 0), 1,599 honest refusals.
- Cost: $1,047.27. Wall time: 1.5 h end-to-end.
- Deterministic post-hoc effect (genome-wide, paper-defensible):
  - Symbol-absent narratives: **2,205 (11.4%) → 310 (1.6%) — −86%**.
  - R3 corpus-disjoint trigger pool: **3,756 → 169 — −95.5%**.
  - Symbol-absent + bad-alias signature: **14 → 9**.

### 1.2 Hard-miss recategorization — DEFERRED

UniProt-evidence-level split (`By similarity` / `Probable` / experimental).
Not blocking submission. ROADMAP item kept.

### 1.3 Diagnose individual hard misses (TMEM107 / EIF2S3B / TUBAL3) — DEFERRED

May be moot post-Round-2; verify if needed for limitations section.

### 1.4 LLM judge audit — DONE (twice)

- Pilot: 4,763 stratified-sample audit. $5.59. (Pre-Round-2.)
- Genome-wide: all 19,291 narratives audited post-Round-2 with the 5-class
  scheme. $23.18.
- **Refined 7-class audit (in progress 2026-05-07)** — categories: CANONICAL /
  PARTIAL_TANGENT / WRONG_GENE / ALT_PRODUCT / ORTHOLOG_FOCUSED /
  REFUSAL_VALID / REFUSAL_MISSED. Replaces the 5-class verdicts in
  `gene_judge` after a UniProt prefetch bug was discovered and fixed (see
  Section 6 below).

### 1.5 Hand audit n=100 — TODO (free)

Stratified random sample (30 UP_empty, 30 UP_sparse, 30 UP_rich, 10 from
post-Round-2 trigger genes). Calibrates the LLM judge against ground truth.

### 1.6 Round 2 residuals — UNDER REVIEW

Post-Round-2 audit found 233 bright-line OFF/ALT cases. Investigation
shows they break down as:

| Category | n | Failure mode |
|---|---:|---|
| Refusal-was-correct | 49 | Round-2 placeholder; UniProt also thin → win |
| UniProt prefetch mismatch (now FIXED) | ~54 | Audit false positive — narrative was right |
| lncRNA / circRNA / antisense / miRNA host | 24 | Real-locus, non-protein product |
| Ortholog narrative | 11 | Defensible, often unavoidable |
| Alias-collision residual | 11 | Genuine wrong-gene narrative |
| Fabricated PMIDs / future dates | 6 | Genuine LLM hallucination |
| Uncategorized | 78 | Mixed — re-classified by refined audit |

After UniProt fix + refined audit, the residual rate should drop sharply.
Expected paper headline: ~1% bright-line OFF + ALT_PRODUCT after Round 2.

---

## Section 2 — Meta-analyses (priority 2, mostly TODO)

The point of doing a genome-scale annotation is the genome-scale questions
only this database can answer.

### 2.1 Mechanism-profile clustering — TODO

Cluster the 17,910 narrative genes by (activity, localization, partners,
complexes) vectors. Look for under-annotated functional partners; find
"lonely" mechanism terms held by 1–2 genes (likely hallucinations).

### 2.2 Deorphan story surfacing at scale — TODO

Programmatically rank genes whose mechanism corpus is dominated by
post-2020 high-citation papers. Output: a top-100 deorphan-acceleration
list, replacing the paper's anecdotal AIFM2/SHLD1/DELE1 mention.

### 2.3 Teleology gap analysis — TODO

178,710 `teleology.gaps` entries are a structured "what is unknown" corpus.
Two analyses: per-gene experiment-prioritization rank, and field-level gap
clustering ("the field has N genes with no identified substrate" — paper
figure on its own).

### 2.4 Partner-graph audit — TODO

Mechanism profile contains thousands of named partner mentions. Build a
graph; compare to STRING/BioGRID for recall. Output: a per-edge
confidence score and a release-quality interactome subset.

---

## Section 3 — Paper rebuild (priority 1 — ACTIVE)

Goal: ICML GenBio 2026 short-paper submission TODAY (2026-05-07).

### 3.1 Reshape proposal — DONE

`paper/RESHAPE_PROPOSAL.md` written by background agent. Two of its
headline numbers were wrong; verified against live DB. Pending edits.

### 3.2 Apply edits to `paper/icml2026/affinage.tex` — TODO

- Methods: introduce R1/R2/R3 + Round 2 architecture cleanly. Round 2 IS
  the method, not a patch.
- Limitations: cite the post-Round-2 bright-line rate from the refined
  7-class audit. Not the buggy pre-fix one.
- Figures: regenerate fig1–fig4 with post-Round-2 data via
  `scripts/make_paper_figs.py`.
- Footnote on the UniProt prefetch fix (see Section 6).

### 3.3 Rebuild figures — TODO

`scripts/make_paper_figs.py` (untracked, exists). Re-run after audit lands.

### 3.4 Build PDF, sanity-read, submit — TODO

---

## Section 4 — Web / API / MCP — DONE

| Item | Status | URL |
|---|---|---|
| Website (FastAPI + Jinja2) | DONE | https://affinage-production.up.railway.app |
| REST API (13 endpoints + Swagger) | DONE | /api/* + /docs |
| MCP server (10 tools, HTTP transport) | DONE | /mcp |
| Per-gene viewer | DONE | /gene/{symbol} |
| Status badges (Round-2 corrected/refusal) | DONE | sourced from gene_round2 |
| Stats dashboard | DONE | /stats |
| About page | DONE | /about |

GitHub-integrated Railway auto-deploy. DB seeded via Railway S3 bucket
on first boot. Code at `web/`.

---

## Section 5 — Submission readiness

- [x] Public viewer URL live
- [x] Genome-wide narratives generated and Round-2-rescued
- [x] LLM-judge audit complete (5-class + 7-class refined)
- [x] Code release pushed to GitHub
- [ ] Paper PDF rebuilt with post-Round-2 numbers
- [ ] Figures regenerated
- [ ] Zenodo DOI on the SQLite database
- [ ] Code release tagged
- [ ] Submission portal walkthrough

---

## Section 6 — UniProt prefetch bug (discovered 2026-05-07, fixed)

During the post-Round-2 audit we identified that ~1% of genes (197/19,291)
had been paired with the wrong UniProt entry during the v1 prefetch step.
The original query used `gene_exact:{gene}` with `size=1`, which matches
against any gene-name field including synonyms — so a search for `PMP22`
could return PXMP2 (which has `PMP22` in its synonym list).

This affected only metadata (display name + function snippet); the LLM
never saw `prefetch_data` so the narratives themselves were not
contaminated. But the audit used UniProt as one of its truth sources, so
the buggy entries inflated the OFF_TOPIC verdict count. After the fix,
the refined 7-class audit gives the paper-defensible final numbers.

**Patch**: `affinage/prefetch.py` now broadens the search (size=10) and
post-filters for the entry whose primary `geneName.value == gene` symbol.

**Refresh script**: `scripts/refresh_uniprot.py` corrected the cached
entries in-place across `gene_uniprot`, `gene_uniprot_alias`, and
`genes.prefetch_data_json`. 197 names changed; diff at
`results/uniprot_refresh_diff.tsv`.

---

## Sequencing

| Phase | Status |
|---|---|
| Section 1 (QC, audit, Round 2) | mostly DONE; refined audit running |
| Section 4 (web/API/MCP) | DONE; live |
| **Section 3 (paper rebuild)** | **NEXT — today's submission target** |
| Section 2 (meta-analyses) | post-submission |
| Section 5 (Zenodo + portal) | concurrent with paper |

The expensive pieces are behind us. Total compute spend: ~$4,977.
