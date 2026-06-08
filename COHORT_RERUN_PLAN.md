# Cohort Rerun — Clean 3-Layer Orchestration Plan

Status: **planning / approved-not-started.** Write the orchestrator in this shape,
then run the cohort end-to-end clean (camera-ready prep). Genome-wide run is a
separate later phase (see "Out of scope").

---

## Goal

Make the 100-gene cohort rerun **VERY uniform**: every experiment ("bucket") is
the same three layers, and the only thing that varies between buckets is *how the
corpus is acquired*. Everything downstream (annotation, db schema, Prometheus,
figures) is identical.

```
Layer 1  ACQUIRE corpus (pluggable) → ANNOTATE (uniform S1→S2) → standard .db
Layer 2  PROMETHEUS(.db, prep_dir)  → faithfulness + pairwise json
Layer 3  make_paper_figs(manifest)  → all cohort figures + tables
```

Why this shape:
- The full-text run's OOD weirdness (full-text retrieval cascade, 1M context) is
  **sealed inside its Layer-1 corpus acquisition**; its output is a standard db,
  so it is indistinguishable downstream. No special-casing in the orchestrator.
- Prometheus is a pure function of `(.db, prep_dir)` — it already is.
- `make_paper_figs` becomes the single aggregator over a **bucket manifest**:
  reads each bucket's db + Prometheus json + deterministic outputs (R1–R10 audit,
  memorization probe rows) → emits every cohort figure and table.

---

## Background: fixes already landed (UNCOMMITTED, `revisions` branch)

Do NOT redo these — they are in the working tree, 329 tests pass:

1. **Ambiguous-alias retrieval filter** (`affinage/alias_filter.py`,
   `affinage/corpus_filter.py`): `build_alias_owners()` (HGNC token→claiming
   symbols), `safe_query_terms()` now dict-aware (drops any alias claimed by
   another gene — catches MCT4 shared by SLC16A3/SLC16A4, not just approved-symbol
   collisions). `load_alias_owners()` reads `.cache/hgnc_complete_set.json`; wired
   via `corpus_filter.load_precision_inputs()` → threads through fetch unchanged.
   Blast radius: 3,213 genes (16.7%) had an ambiguous alias.
2. **Prompt fix**: `unambiguous_aliases()` helper; `run_cohort.py` + `run_ablation.py`
   filter aliases through it before `mine_timeline`, so the Stage-1 prompt no longer
   tells the model an ambiguous alias "refers to the SAME gene" (the SLC16A4→MCT4
   rope). Unambiguous synonyms (MEIOK21→BRME1) preserved for recall.
3. **`run_cohort.py --refresh-prefetch`** flag added (threads `prefetch_all(refresh=)`).
   REQUIRED to pick up the alias fix — default reuses the stale/contaminated cache.
4. **R1 upgraded to corpus-identity** (`affinage/audit_rules.py`,
   `affinage/audit_detect.py`): R1 now has two arms — `corpus_ungrounded` (new,
   strong: gene named in < `R1_GROUNDING_THRESHOLD`=0.25 of its own corpus
   abstracts, with ≥ `R1_MIN_ABSTRACTS`=20) + `alias_collision` (legacy narrative).
   Counts canonical + *unambiguous* aliases; strips `_N` dup suffix (C4A_2→C4A).
   **Still exactly 10 rules**, IDENTITY=R1–R4, GROUNDING=R5–R8, BEHAVIOR=R9–R10.
   On the (still-contaminated) cohort it flags exactly SLC16A4, SCG2, CGA — no
   false positives. `audit_detect` sources the full alias list from the PREP cache
   (DB `gene_hgnc_alias` is empty for cohort DBs) and passes `corpus_aliases`.
5. **Faithfulness judge rearchitecture** (`scripts/run_faithfulness_eval.py`,
   `affinage/eval_faithfulness.py`): 3-anchor rubric (supported/unsupported/
   contradicted), gap-statement route-out, **two-pass per-citation re-scoring**
   (rescues multi-cited false flags), **alias injection** into the judge
   instruction, `defect_rate` in summary. `run_prometheus_all.py` drops
   `faithfulness_fulltext` (full-text faithfulness is confounded — refs parse to
   intros); full-text kept as pairwise-quality only (`pairwise_winning_vs_fulltext`).

Validated cohort numbers (pre-rerun, hand-audited): true faithfulness defect ~0.75%
(3/399, all paralog mis-retrieval), pairwise vs UniProt 48/8/3, memorization 5/5+5/5.
See memory `project_faithfulness_audit_finding`.

---

## Bucket inventory (cohort)

| Bucket | Corpus acquisition | Annotate → db | Prometheus? | prep_dir |
|---|---|---|---|---|
| `winning` (s46→o48) | abstract (refreshed) | `run_cohort` → `results/100_gene.db` | yes | `results/.prep` |
| 9 ablation variants | abstract (shared `.prep`) | `run_ablation --sweep` → `results/ablation/<v>.db` | yes (faithfulness + vs-uniprot + winning-vs) | `results/.prep` |
| 2 `direct_*` | abstract | `run_ablation` (degenerate) | no (used for "Stage-1 load-bearing" counts only) | `results/.prep` |
| `fulltext` | full-text cascade | full-text run → `results/cohort/fulltext.db` | pairwise `winning_vs_fulltext` only | `results/.prep_fulltext` |
| `memorization` | empty + wrong-corpus | `run_memorization_probes` → `gene_memorization_probe` rows | no (deterministic) | n/a |
| `audit` | — | `detect_audit_flags` → `gene_audit_flag` + `audit_flags.csv` | no (deterministic) | `results/.prep` |

The 9 matrix variants: `s46_o45, s46_o46, s46_o47, s46_s46, s46_h45, s45_o48,
h45_o48, o48_o48, o48_s46`. Drop the redundant `s46_o48` from the sweep (already
made by `run_cohort`): pass `--variants` explicitly or filter it out.

---

## Implementation steps

### Step 1 — Standardize the full-text db (the real cleanup)
**Problem:** `results/cohort/fulltext.db` is NOT uniform. It has
`gene_mechanistic_narrative` (93 narratives) + a bespoke `fulltext_annotations`
table, but is **missing the other 14 standard tables** (`genes`, `gene_discovery`,
`gene_corpus_paper`, `gene_teleology`, `gene_partner`, `gene_audit_flag`, …). It
was built piecemeal (`run_fulltext_stage2.py` wrote narratives in without the
standard upsert path).

**Do:** make the full-text "run all the way" produce a **standard-schema db via
`init_db` + `GeneRecord` → `upsert_record`** — identical to `run_cohort`. Keep the
full-text *corpus acquisition* (`build_fulltext_corpus` cascade, 1M-context Stage 1)
sealed inside; only the OUTPUT path changes to the standard record. Retire
`fulltext_annotations`. Result: `fulltext.db` has the same 15 tables as
`100_gene.db` and is indistinguishable downstream.
- Likely: fold `run_fulltext_cohort.py` (Stage 1) + `run_fulltext_stage2.py`
  (Stage 2) into one "run all the way" that mirrors `run_cohort.run_pipeline` but
  with `prep_dir=results/.prep_fulltext` and the 1M-context `betas`.
- Note prior soft failures to handle: CDS2/ESCO2 oversized Stage-1 context;
  LDLRAD3 empty Stage-2. Log + continue (don't crash the bucket).

### Step 2 — Bucket manifest (single source of truth)
A small list both Prometheus and `make_paper_figs` iterate over. One entry per
db-bucket:
```python
# {label, db, prep_dir, role}
BUCKETS = [
  {"label": "winning",  "db": "results/100_gene.db",        "prep": "results/.prep",          "role": "winning"},
  {"label": "s46_o45",  "db": "results/ablation/s46_o45.db","prep": "results/.prep",          "role": "variant"},
  ...  # 9 variants
  {"label": "fulltext", "db": "results/cohort/fulltext.db", "prep": "results/.prep_fulltext", "role": "fulltext"},
]
```
This replaces the hard-coded paths currently inside `run_prometheus_all._build_comparisons`
and is read by Layer 3. Keep `run_prometheus_all` deriving its comparison matrix
from this manifest (it already does most of this; just source the list).

### Step 3 — Refactor `make_paper_figs` into the Layer-3 aggregator
`make_paper_figs.py` currently targets the genome `affinage.db` (fig1–4). Generalize
it to the **cohort aggregator** over the manifest:
- reads each bucket's db (narratives, discoveries, R1–R10 flags, memorization rows)
  + its Prometheus json (`results/cohort/<comparison>/summary.json`),
- emits the **cohort** figures + tables: ablation table (`tab:variant-judge`),
  faithfulness defect table, pairwise-vs-UniProt, winning-vs-X, memorization, R1–R10
  IDENTITY/GROUNDING/BEHAVIOR counts, full-text cost/yield comparison.
- Genome figs (fig1 length, fig2 concordance) stay gated on the genome run — emit
  them only when the genome db is present, else skip with a logged note.

### Step 4 — The master orchestrator (`scripts/run_cohort_paper.py`)
Dead-simple driver over the three layers. NO `make_paper_figs` chained blindly;
call it as the explicit Layer-3 step.
```
# Layer 1 — annotate → standard dbs
run_cohort --refresh-prefetch            # winning + REFRESHES .prep (must be first)
run_ablation --sweep (minus s46_o48)     # 9 variants + 2 direct, reuse refreshed .prep
run_memorization_probes --limit 5
[optional --with-fulltext] full-text run → standard fulltext.db
# Layer 1b — deterministic
detect_audit_flags  (per db, R1–R10)
# Layer 2 — eval
sbatch eval_prometheus_all_a6000.sbatch  (GPU; over the manifest)
# Layer 3 — aggregate
make_paper_figs (cohort aggregator over manifest)
```
Flags: `--with-fulltext` (default off — it's the expensive/slow bucket),
`--skip-prefetch` (reuse clean cache on re-run), `--limit`.

**Ordering is load-bearing:** `run_cohort --refresh-prefetch` MUST run before
`run_ablation` — ablation reads the shared `results/.prep` and never re-fetches. If
prefetch is skipped/fails, variants silently run on a stale corpus.

---

## Execution order, cost, time (cohort, all non-GPU until Prometheus)

| Phase | ~Cost | Notes |
|---|---|---|
| refresh-prefetch (100 genes) | free | NCBI; **must load `.env` for `NCBI_API_KEY`** or 429s |
| run_cohort (winning) | ~$20 | Anthropic API |
| run_ablation (9+2) | ~$160 | Anthropic API; bulk |
| memorization (n=5) | ~$2 | Anthropic API |
| detect_audit_flags | free | CPU |
| full-text (if `--with-fulltext`) | ~$160 | +slow retrieval +1M context; OPTIONAL |
| Prometheus (GPU) | — | `eval_prometheus_all_a6000.sbatch`, fp8 2×A6000, ~1.5 h |

Core (no full-text): **~$180 Anthropic + 1 GPU job.** With full-text: ~$340.

---

## Gotchas / invariants
- **NCBI 429**: any direct `prefetch_all` call must `load_dotenv(.env)` first
  (`run_cohort` does; ad-hoc scripts must too). With the key → 10 req/s, no 429.
- **Prometheus faithfulness needs the matching `prep_dir`** (corpus the model read)
  — abstract→`.prep`, full-text→`.prep_fulltext`. The manifest pairs them.
- **`gene_corpus_paper` is empty in cohort dbs**; corpus lives in `.prep`. R1's
  corpus arm + R7 + faithfulness all read `.prep`, not the db. Keep prep available.
- **fp8 on A6000 is the accepted judge stack** (memory `project_eval_gpu_stack_constraint`).
- **Commit policy**: do NOT commit unless asked. All current fixes are uncommitted.
- Archive prior `results/cohort/*` comparison dirs before a Prometheus re-run so the
  new rubric recomputes (resumability would otherwise skip valid-looking summaries).

---

## Out of scope (Phase 2 — genome run)
The **genome-wide run** is item #5: the winning model over ~19,296 HGNC genes →
`results/affinage.db`, producing the genome-scale PENDINGs in the paper (genome
faithfulness/pairwise, R1–R10 genome counts, $ cost, fig1 length, fig2 concordance).
It is **just another bucket** in this architecture (winning model, genome corpus),
but it is a separate, expensive phase done AFTER the cohort is locked. Do not start
it as part of this orchestrator.

---

## Done-when (cohort)
- [ ] full-text run emits a standard-schema `fulltext.db` (15 tables); `fulltext_annotations` retired
- [ ] bucket manifest exists; `run_prometheus_all` + `make_paper_figs` both read it
- [ ] `make_paper_figs` produces all cohort figs/tables from the manifest (genome figs gated/skipped)
- [ ] `scripts/run_cohort_paper.py` runs Layers 1→3 with correct ordering + `--with-fulltext` flag
- [ ] one clean end-to-end run: refreshed corpus (SLC16A4 etc. clean), winning + 9 variants + full-text + memorization + audit + Prometheus + cohort figs
- [ ] paper cohort sections fillable from the generated tables; remaining PENDINGs are genome-only
