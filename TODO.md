# Affinage TODO

Pending items awaiting PI review before implementation.

---

## 1. Incremental reruns — corpus-delta cost cap

**Goal:** On rerun, skip genes with no new papers; run Stage 1 only on new papers
when the delta is small. Estimated ~90% cost reduction on a typical rerun where
only 1–2/18 genes have new literature.

**Design:**
- New function `diff_corpus(gene, today_pmids) -> (new_pmids, already_seen)` reads
  the newest `results/{GENE}_*.json` and returns the PMID delta.
- `run_batch.py` branches per gene:
  - **0 new PMIDs** → skip Stage 1 + Stage 2 entirely. Copy forward the previous
    GeneRecord with an updated `run_date`. Free.
  - **<5 new PMIDs** → Stage 1 on new papers + existing discoveries as context;
    merge outputs. Skip Stage 2 unless merge produced material change. ~$0.05/gene.
  - **≥5 new PMIDs, or ≥2 years since last run** → full pipeline. Normal cost.

**Biggest win:** monthly cron with `--incremental`. Timeline becomes append-only
except when contradicted by a later paper.

**Files touched:** `affinage/batch.py`, `scripts/run_batch.py`, maybe new
`affinage/diff.py`. ~1 afternoon of work.

---

## 2. Long-term storage + API + MCP access

**Current pain:** flat timestamped JSONs in `results/` are fine at 18 genes and
break at 1000+. No versioning beyond filename timestamps. No programmatic query.

**Proposed stack** (single-machine, no server ops):

### SQLite schema
```
gene            (symbol PK, current_record_id FK)
gene_record     (id PK, gene, run_date, prefetch_data JSON, cost JSON)
discovery       (id PK, gene_record_id FK, year, finding, method, confidence, pmids JSON)
teleology_step  (id PK, gene_record_id FK, year, claim, evidence, confidence, gaps JSON)
narrative       (gene_record_id PK, open_model TEXT)
corpus_paper    (gene, pmid, title, citation_count, is_preprint, date)   -- for incremental diffing
```
Per-gene versioning: every rerun appends a new `gene_record`; `gene.current_record_id`
points to the latest. FTS5 virtual table over `open_model` + `discovery.finding`
for full-text search.

### FastAPI (~200 LOC)
- `GET /gene/{symbol}` → full current record
- `GET /gene/{symbol}/history` → all past versions with pairwise diffs
- `GET /search?q=...` → FTS over narratives + findings
- `POST /annotate/{symbol}` → enqueue a fresh batch (auth-gated)
- `GET /cost/summary?since=YYYY-MM-DD` → spend tracking from `gene_record.cost`

### MCP server (thin wrapper over the API, mirrors `functional-genomics-mcp` pattern)
- `get_gene_summary(symbol)` → open_model + top 5 discoveries + GTEx + DepMap
- `search_genes_by_process(query)` → FTS
- `find_novel_role_genes(process)` → genes with novel-role findings in a process
- `get_gene_history(symbol)` → all runs with diff
- `compare_genes(symbols[])` → side-by-side open_model + shared interactors

**Phasing** (after PI review):
1. Migration script `scripts/migrate_jsons_to_sqlite.py` (half day).
2. Rewrite `batch.py` and `build_viewer.py` to read from SQLite (half day).
3. FastAPI layer (half day).
4. MCP wrapper on top of FastAPI (half day).

---

## 3. GTEx v10 migration (minor)

Currently hardcoded to `datasetId=gtex_v8` in `affinage/prefetch.py` because v10
returned empty data on every gene tested in 2026-04.

**Action:** Periodically retest v10 (portal GUI already uses it). When the API
stops returning empty `data: []` for known genes (e.g. HJURP, GAPDH), swap the
constant `GTEX_DATASET_ID`. Also verify tissue names haven't been restructured
— v10 uses finer-grained sub-tissue categories in some cases.

**Test to run:**
```python
curl 'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000123485.11&datasetId=gtex_v10'
```
If `data` is non-empty, the migration is one constant change plus tissue-name
spot-checks in the viewer rendering.
