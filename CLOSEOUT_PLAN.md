# Affinage Camera-Ready Closeout Plan

**Status:** genome-wide run is clean and complete. This plan takes it (and the
100-gene cohort) through eval → site → paper, on **one uniform pipeline**, then
does a final code cleanup and push. Designed for autonomous overnight execution.

---

## Guiding principle: one pipeline, any gene set

Every gene set (cohort or genome) takes the **identical 4-stage path**:

```
1. annotate     run_batch.py / run_genome_wide.py   (prompts locked; deterministic)
2. flags        scripts/detect_audit_flags.py --db DB   → writes gene_audit_flag (R1–R10)
3. eval         scripts/run_prometheus_all.py           → faithfulness + pairwise
4. figures/site make_paper_figs.py + web deploy
```

No special-casing. If a stage needs a DB column/table, it must source it from
data **every freshly-built DB already has** (the `prefetch_data_json` blob /
`.prep`), NOT a denormalized table that only some DBs contain. See
[robustness invariant](#uniformity-invariant-must-hold-before-trusting-any-eval).

---

## Current state (done this session — do NOT redo)

- **Genome:** `results/affinage.db` = **19,293 / 19,293 real targets (100%)**,
  ~$2.5k spend. Parse-failures resolved (2 recovered, the rest were refusals).
  `stop_reason` backfilled into all 19,293 genes; R1–R10 recomputed.
- **Genome R1–R10 = 291 / 19,293 (1.51%)**: R1 120, R2 0, R3 0, R4 18, R5 2,
  R6 23, R7 66, R8 29, R9 0, R10 57 (55 model_safety_refusal + 2 unexpected_refusal).
  Refusal rate **0.30%**, host-pathogen/viral-entry enriched.
- **Detector fixes landed** (`affinage/audit_rules.py`, `affinage/audit_detect.py`):
  R3 reads `.prep` aliases (was empty DB table → renamed-gene FPs); R5 reads
  UniProt from `prefetch_data_json` + excludes parse-failures; R8 recognizes the
  `PMID:bio_` preprint form; R10 classifies refusal vs parse-failure from
  `stop_reason` (output_tokens fallback) + is gated on a failure-stub narrative +
  R10 genes are excluded from all other rules; `batch.py` now persists `stop_reason`.
- **Web:** round2 feature removed, R4–R9→R1–R10 wording fixed (verified rendering).
- **Tests:** 406 pass. Nothing committed.

---

## Phase A — Genome closeout

**A0. (BLOCKER) Make genome Prometheus run on the genome DB.**
`run_prometheus_all.py` sources UniProt from `gene_uniprot.function_text`, which
the genome DB does NOT have (it's in `prefetch_data_json`). Resolve the same way
as the audit fixes: make the Prometheus UniProt source read `prefetch_data_json
→ uniprot.function` (or build a read-only `gene_uniprot` projection from the
blob). **Do not re-annotate.** Verify on the genome DB before A1.

**A1. Prometheus on the genome (sample).** 19k genes can't all be judged — judge
a defined sample (reuse the cohort's faithfulness rubric/sampling). Faithfulness
(absolute) + pairwise-vs-UniProt. Record sample size + seed in the paper.
*Done when:* genome faithfulness + pairwise numbers exist and are reproducible.

**A2. Website rebuild.** Push the finished `results/affinage.db` to the site's S3
bucket so Railway serves it (`web/entrypoint.sh` downloads from S3 on boot; set
`S3_FORCE_REFRESH=1` once after upload). Smoke-test `/healthz`, `/`, `/stats`,
`/about`, `/gene/TP53`, `/api/audit/TP53` → all 200, no round2, no `gene_uniprot`
500s (fix any remaining 500 the same blob-sourcing way).
*Done when:* site serves the genome DB, key pages 200.

**A3. Text refresh + figures.** In `paper/icml2026/affinage_revised.tex`:
- Fill genome PENDINGs: coverage 99.98%, total cost (~$2.5k), R1–R10 counts
  (above), **refusal rate 0.30%** (note the host-pathogen/viral-entry enrichment
  as an honest model-safety finding).
- **Fix the R7 claim** (§~255, ~720): "structurally impossible / R7 = 0 for every
  strong config" is FALSE — genome shows **66 genuine citation hallucinations**
  (real PMIDs misattributed to unrelated claims, verified vs PubMed). Reframe:
  index-citation makes confabulation *rare*, not impossible; R7 catches the
  residual raw-PMID slips (0.34%).
- Regenerate genome figs: `make_paper_figs.py genome_length genome_concordance`
  (+ `export_fig_data.py`). Review every figure for clarity; remove any stale
  fig. Confirm the figure set is the agreed 2-figure shape (Fig 1 pipeline,
  Fig 2 evaluation megapanel) + appendix fig3.
*Done when:* PDF builds clean, no PENDINGs, R7 reframed, figures reviewed.

---

## Phase B — 100-gene cohort: reconcile to the same pipeline

**Answer to "do we re-run with the baseline fixer?": NO re-annotation.** The
cohort narratives are unchanged and already correct (it used the sync path, which
stored `stop_reason`; parse-failures were already backfilled). Only the **detector
changed**, so:

**B1. Re-run R1–R10 on every cohort DB** with the fixed detector:
`detect_audit_flags.py --db <db>` for the winning DB + 9 ablation variants +
full-text DB (iterate `bucket_manifest`). This updates the cohort's audit numbers
to match the genome's rules (R3/R5/R8/R10 fixes + exclusion).
*Done when:* every cohort bucket has a refreshed `gene_audit_flag`.

**B2. Prometheus: REUSE, do not re-run.** Faithfulness/pairwise judge the
*narratives*, which did not change → existing Prometheus results are valid.
Confirm the eval tables are intact; only re-run a bucket if its narratives
actually changed.

**B3. Regenerate cohort figures** with the updated R1–R10 + existing Prometheus:
`make_paper_figs.py cohort fig3`. Reconcile any cohort audit number in the paper
(e.g. the variant-judge table, the audit count) to the refreshed flags.
*Done when:* cohort figures + paper numbers consistent with the new detector.

---

## Phase C — Final cleanup + push

**C1. Trim verbose comments.** This session added several multi-line explanatory
comment blocks (in `audit_rules.py`, `audit_detect.py`, `batch.py`,
`backfill_*.py`, etc.). Trim them to the repo's terse, single-line house style
(match surrounding code; keep one line of *why* where non-obvious, drop the
paragraphs). Do not change logic.

**C2. Lint + format.** `ruff check affinage/ scripts/ tests/ web/` (fix the
~19 pre-existing E501/E402 too while here, or `# noqa` the intentional ones),
then `ruff format`. `python -m pytest -q` must stay green.

**C3. Commit + push.** File-targeted `git add` (never `-A`/`.`). One coherent
commit (or a few). Push the `revisions` branch. Commit message ends with the
`Co-Authored-By: Claude Opus 4.8` line.

---

## Uniformity invariant (must hold before trusting any eval)

R1–R10 **and** Prometheus must produce correct results on **any freshly-built DB**
with no manual table-building. Two instances already fixed (R3 alias source, R5/R10
UniProt+stop_reason); **the genome Prometheus `gene_uniprot` dependency (A0) is the
third — fix it before A1.** Before declaring done, run the full path on the genome
DB end-to-end and confirm no rule/eval silently degrades.

## Constraints

- Shared HPC: no `/tmp` (use `./tmp`); `eval "$(conda shell.bash hook)" && conda
  activate affinage`; check Slurm limits before GPU jobs (Prometheus judge).
- Do NOT commit until Phase C. Spend: genome Prometheus sample + cohort R1–R10 are
  cheap/free; no full re-annotation anywhere.
- Open: confirm the 3 PCDH@ cluster sentinels stay excluded (denominator = 19,293).
