# Affinage UI redesign — design spec

Date: 2026-05-07
Owner: Cheeseman lab
Implementation target: the FastAPI/Jinja2/CSS surface under `web/src/affinage_web/`
Consuming agent: `/frontend-design:frontend-design`

## 1. Purpose

The first iteration (v1) of the public viewer was over-decorated with
journal-affectations (specimen numbers, italic wordmarks, "No 001 — Vol I",
"Selected entries" featured-gene cards, agents callouts). The second
iteration (v2) over-corrected into bare functional minimalism — a search
box, one paragraph, and section markers stripped out — and now reads as
half-finished.

This spec describes a third iteration that lands in between: clean,
scientifically grounded, no editorial flourishes, but deliberate about
what each page is for and what a reader is supposed to do on it. The
target reader is a working scientist (lab member, paper reviewer,
agent-loop developer) who arrived from a citation, a Slack link, or a
Claude Desktop tool call. They expect a research resource, not a
designed-product website.

## 2. Tonal target

### Should feel like
- A reference resource (UniProt, NCBI Gene, RefSeq) with better typography
- A small research-group's data-release page (clean, restrained, captions explain what the reader is looking at)
- A documentation site that respects the reader's time

### Should not feel like
- A literary journal (no italicized brand mark, no specimen numbers, no Vol/No)
- A pitch site (no hero illustrations, no card-based "selected entries", no marketing copy)
- A startup landing page (no agents-callouts with code snippets in a featured strip, no testimonials, no animated counters)
- A dashboard (no stat tiles with big colored numbers as the page's centerpiece)

### Inspirations to draw from
- HGNC's gene pages
- UniProt's per-entry pages
- The Open Targets Platform per-target pages
- The default GitHub README rendering — content with restraint

## 3. Cross-cutting decisions

### 3.1 Banner / masthead

Visible on every page.

- **Wordmark:** the literal word `Affinage`, no italics, no decoration. Sans-serif, weight 600. No subtitle.
- **Nav links** (right side, equal weight): `Search · Stats · About · API`. All four are top-level pages.
- **Search input:** present in the masthead on every page **except** the home page (`/`). On `/`, the masthead has the wordmark + nav only — the page itself is the search affordance. On all other pages, the masthead carries a compact search input between the wordmark and the nav.
- **Two-row banner:** wordmark + nav on row one; a hairline rule below; pages start under the rule. This is the "title and chapter heading" treatment.
- **Active page indicator:** subtle (underline or weight bump on the active nav link), no pill or chip styling.
- **Banner search behaviour:** identical to the homepage search — typeahead from `/api/search`, Enter behaviour described in §3.4.

### 3.2 Footer

A minimal footer on every page: just the wordmark `Affinage`, four small links (`About · Stats · API · GitHub`), and nothing else. No pipeline tagline, no method footnote, no stage labels. The footer is structural, not promotional.

### 3.3 Audit-flag chip

A new visual element representing the deterministic R4–R9 detector's flags.

- **Color:** warm amber/ochre. Distinct from Round-2's existing colors (Round 2 corrected = green family, Round 2 refusal = red family). Chip background is a tinted amber (e.g. `#fdf3e1`), border or text in a deeper amber (`#a07a1f`).
- **Shape:** identical chip treatment to existing Round-2 status badges — small, rounded, inline.
- **Single color across all three tiers.** The tier is encoded in the chip's text, not in its color.
- **Chip text:** `Audit flag: wrong gene` (Tier 1) / `Audit flag: rerun needed` (Tier 2) / `Audit flag: alt product` (Tier 3).
- **Coexistence:** an audit-flag chip can sit alongside a Round-2-corrected chip. Both are valid simultaneously. Order: Round-2 chip first (status), audit-flag chip second (concern).
- **Where it appears:** on the per-gene page, in the header area beside any Round-2 chip. Not on the home page, not in stats.
- **Banner-style explanation:** below the chip, the existing inline banner (the longer prose explanation pulled from `audit_flag.issue`) remains. Same amber palette as the chip. The banner explains *why* the gene was flagged; the chip is the at-a-glance marker.

### 3.4 Search behaviour

Bug fix to the existing Enter-key handler:

- **If the trimmed input matches a known HGNC symbol or alias exactly** (case-insensitive), navigate directly to `/gene/<UPPERCASED_SYMBOL>`. Example: `CDC20` (or `cdc20`) → `/gene/CDC20`.
- **Otherwise, if the typeahead has results,** navigate to the first hit's gene page.
- **Otherwise, fall back to** `/gene/<UPPERCASED_INPUT>` (which 404s for non-symbols — acceptable).

The current handler always picks the first typeahead hit when results exist, even when the input is an exact symbol match. This is the bug.

### 3.5 PMID linkification

Unchanged from current implementation: `PMID:12345678` patterns in any prose render as links to `https://pubmed.ncbi.nlm.nih.gov/12345678/`. The `_linkify_pmids` helper in `web/src/affinage_web/api.py` already handles this.

### 3.6 Page-relative breadcrumb

On non-home, non-listing pages, a breadcrumb appears under the masthead before the page heading:

`Search / GENE_SYMBOL`

The first segment links back to `/`. The breadcrumb is plain text, no separators-as-images, no decorative caret.

## 4. Per-page contracts

### 4.1 Homepage `/`

The home page is search-first.

```
[masthead — wordmark + nav, no search input]

[ Para 1 ]
Affinage is a free, mechanism-grounded annotation for every human
protein-coding gene, drawn directly from the published literature. Each
per-gene record carries a citation-anchored description, a year-by-year
mechanistic history with the open questions made explicit, and a
structured mechanism profile — molecular activities, named partners,
complex memberships.

[ Search hero ]
A single large input. Placeholder: "Gene symbol, e.g. HJURP or CDC20".
Right-aligned hint: "{N} human protein-coding genes" (where N = gene count).
Typeahead opens below on input. Enter behaviour per §3.4.

[ Para 2 ]
Two language-model passes produce these records: a reading pass extracts
dated findings from PubMed, and a synthesis pass arranges them into a
description, a year-by-year mechanistic history, and a structured profile.
Reference databases like UniProt are never shown to the model — every
claim traces back to a PMID. The pipeline re-runs as the literature
expands, so downstream tools, agents, and screen-interpretation pipelines
can call Affinage's representation directly via the API rather than
re-paraphrasing the same papers.

[ Example gene links ]
Try: HJURP · CDC20 · INF2 · BRCA1 · VIRMA

(Five gene-symbol text links, separated by middle dots. No cards. Each
link goes to /gene/<symbol>.)
```

**What this page does NOT have:**
- No "Selected entries" / featured-gene cards
- No stats strip with big numbers
- No agents-callout with code snippets
- No "Browse by category" affordance (the only real category — flagged genes — is now surfaced inline on the gene page, not on home)
- No "An atlas of mechanism" eyebrow
- No "No 001 — Vol I" specimen number
- No "Method, in brief" signoff

### 4.2 Per-gene page `/gene/{symbol}`

The substantive page of the resource. Reader walks top-down from synthesized claim to underlying evidence.

```
[masthead — wordmark + compact search + nav]

[ Breadcrumb: Search / GENE_SYMBOL ]

[ Header block ]
GENE_SYMBOL                              [Round-2 chip if applicable]
UniProt full name (plain, not italic)    [Audit-flag chip if applicable]
                                         Annotated 2026-04-29

[ Audit-flag banner — visible only if flagged ]
Tier label · subtype.
One-paragraph diagnostic from the rule's `Issue` field.
"This narrative is held for revision; treat as provisional."

[ Counts strip ]
N papers in source corpus · M papers cited in narrative · K extracted findings
(small text, with tooltips on each number explaining why they can differ —
N is what Stage 0 retrieved, M is the distinct PMIDs Sonnet referenced as
evidence, K is the count of discovery rows; one paper may yield multiple
findings or one finding may reference multiple PMIDs)

═══════════════════════════════════════════════════════════════════
DESCRIPTION                              [collapse ▾]
Synthesis pass · prose summary of the discoveries below

A flat paragraph. PMIDs hyperlinked inline. No callout box. No quote-mark
styling. Plain body text. ~3-5 sentences typical. Reads like a UniProt
function field, not a pull-quote.

═══════════════════════════════════════════════════════════════════
MECHANISTIC HISTORY                      [collapse ▾]
Synthesis pass · year-by-year structured walk

Renders ONLY teleology entries that have a year (year-backed claims).
Sorted ascending by year.

  ┌───────┬─────────────────────────────────────────────────────────┐
  │ 2007  │ claim text (one or two sentences)                       │
  │       │ Evidence: short evidence string                          │
  │       │ PMID:12345 · PMID:67890                                  │
  │       │ Open questions at the time:                              │
  │       │   – gap1                                                 │
  │       │   – gap2                                                 │
  ├───────┼─────────────────────────────────────────────────────────┤
  │ 2009  │ ...                                                      │
  └───────┴─────────────────────────────────────────────────────────┘

The "Open questions at the time" sub-block on each step is small,
italicized in a secondary color, and only renders when the step has
gaps. Confidence label (High/Medium/Low) sits beside the year.

═══════════════════════════════════════════════════════════════════
OPEN QUESTIONS                           [collapse ▾]
Synthesis pass · forward-looking unresolved questions

Renders ONLY teleology entries that have NO year and NO PMIDs (the
forward-looking summary entries Opus emits separately). Each entry's
claim and gap list rendered as a single bulleted list.

  – structural basis of HJURP–CENP-C interaction
  – mechanism by which HJURP coordinates with MCM2-7 helicase ...
  – ...

This section ONLY appears if at least one no-year teleology entry exists
for the gene. Otherwise omitted.

═══════════════════════════════════════════════════════════════════
MECHANISM PROFILE                        [collapse ▾]
Synthesis pass · controlled-vocabulary classification

Five sub-sections rendered as chip lists when populated:
  – Molecular activity (GO MF terms with ID + label)
  – Localization (GO CC terms)
  – Pathway (Reactome terms)
  – Partners (clickable gene-symbol chips → /gene/<partner>)
  – Complex memberships (free-text complex names)

A small link "explore literature graph →" sits in the section's meta
area, links to /graph/<symbol>.

═══════════════════════════════════════════════════════════════════
EVIDENCE                                 [collapse ▸] (collapsed by default)
Reading pass · per-paper findings extracted from the source corpus

A table, sortable by year (default ascending). One row per discovery.

  Year | Finding                | Method   | Journal       | Conf  | PMIDs
  -----|------------------------|----------|---------------|-------|-------
  2007 | HJURP localizes to ... | Y2H, ... | Mol Cell Bio  | Med   | 17579...
  2009 | HJURP forms a pre-...  | Co-IP    | Cell          | High  | 19410...

═══════════════════════════════════════════════════════════════════
SOURCE PAPERS                            [collapse ▸] (collapsed by default)
The corpus of papers Stage 0 retrieved and ranked

A table, sorted by citation count descending. One row per paper.

  Year | Title                  | Journal | Citations | PMID
```

**Side rail (right column on wide screens):**
The existing right-rail with UniProt / DepMap / OpenCell / HPA / OMIM /
AlphaFold panels stays as-is in this redesign. None of the panels are
modified — they're already dense and factual. The redesign focuses on
the main column.

**What the gene page does NOT have:**
- No specimen number `№ 0X · Vol. I`
- No `§ I / § II / § III` section markers in headings
- No italics on the gene-symbol h1 or UniProt full name
- No "Discoveries" section labeled as such (the table is now called "Evidence")
- No standalone "Open questions" panel pulling from EVERY teleology gap (gaps stay inline within their year-step; only no-year teleology renders here)
- No quote-mark callout around the description paragraph
- No "Sonnet" / "Opus" model names in the section subscripts (use "Reading pass" / "Synthesis pass")

### 4.3 Flagged-gene treatment

There is **no separate `/flagged` index page**. Flagged genes are
surfaced exclusively on their own per-gene page via:

1. The audit-flag chip in the header (§3.3)
2. The audit-flag banner below the header (§3.3)

Both are populated from `web/src/affinage_web/audit_flags.py:get_flag(gene)`,
which reads `results/audit_flags.csv` (the deterministic R4–R9 detector's
output).

### 4.4 Graph viewer `/graph/{symbol}`

Mostly unchanged from the current implementation. Two fixes only:

1. **Layout extension bug** — drop the `<script src="…cytoscape-cose-bilkent.js">` tag and the `cose-bilkent` layout name. Use cytoscape's built-in `cose` layout instead. (Already applied in the current source; preserve this in the redesign.)

2. **Reading-friendliness** (optional, low priority) — slight increase in default node spacing so labels overlap less. No structural changes to the page layout, the legend, or the sidebar.

The graph page is otherwise out of scope for this redesign pass.

### 4.5 Stats page `/stats`

```
[masthead]
[breadcrumb: Search / Stats]

Stats
[lede paragraph: Coverage, discovery confidence, audit-flag distribution,
and compute spend for the genome-wide run.]

[Headline numbers — 4 cells in one row]
  19,291                 274,637                 6,049           $4,934
  Genes annotated        Discoveries             Round 2 retried Total spend
  (99.97% of 19,296)     (avg 14.2 / gene)       (31.4% of genome) ($0.256/gene)

[Two-column row]
  AUDIT FLAGS                       DISCOVERY CONFIDENCE
  Tier 1 — wrong gene     17        High    ████████████ N (X%)
  Tier 2 — rerun needed   134       Medium  ████████     N (X%)
  Tier 3 — alt product    48        Low     ███          N (X%)
  Total flagged: 199 (1.0%)

[Full-width: Discovery year histogram]
  Bars 1990–2026, post-2020 in red, with annotation: "≥2020: 79,748 (29%)"

[Full-width: Cost ledger]
  Round 1 (genome run)          $3,886.71  (19,291 genes, ~$0.20/gene)
  Round 2 (R1∪R2∪R3 retry)      $1,047.27  (6,049 genes flagged)
```

**Dropped from current /stats:**
- Round-2 outcomes by rule (in the paper; not interesting to a casual reader)
- "Internal QC measurements" eyebrow

### 4.6 About page `/about`

```
[masthead]
[breadcrumb: Search / About]

About Affinage
[lede paragraph]

[ Run metadata block ]
Last run:  2026-04-29 (Pass 1) · 2026-05-06 (Pass 2)
Models:    Claude Sonnet 4.5 (reading pass) · Claude Opus 4.5 (synthesis pass)
Dataset:   HGNC 2026-04 protein-coding snapshot · 19,291 genes

═══════════════════════════════════════════════════════════════════
Pipeline

Round 1 — genome-wide annotation (every gene)
  Stage 0    Corpus assembly
             PubMed [Title] search ∪ Europe PMC preprints, ranked by
             peer-review status then NIH iCite citation count.
  Reading pass  Extracts dated findings from the corpus.
                ▸ View system prompt   [collapsed by default]
                  (when expanded: full text of affinage/annotate.py:SYSTEM_PROMPT)
  Synthesis pass  Produces description + mechanistic history + mechanism profile.
                  ▸ View system prompt
                    (full text of affinage/synthesize.py:SYSTEM_PROMPT)

Structural QC layer (R1, R2, R3)
  Three deterministic rules computed from the database alone:
  R1 — zero-discovery
  R2 — symmetric alias
  R3 — corpus-disjointness
  Genes that fire any of these enter Round 2.

Round 2 — flagged-gene re-annotation (6,049 genes)
  Augmented corpus    Title-search ∪ NCBI gene2pubmed, deduplicated.
  Reading pass (Round 2)  Adds a KEEP/EXCLUDE classifier upfront.
                          ▸ View system prompt
                            (affinage/annotate.py:SYSTEM_PROMPT_ROUND2)
  Synthesis pass (Round 2)  Identity-anchored on UniProt full-name, with
                            explicit refusal instructions if mismatch.
                            ▸ View system prompt
                              (affinage/synthesize.py:SYSTEM_PROMPT_ROUND2)

Concordance detector (R4–R9)
  Six deterministic rules on the synthesized narrative — no LLM, no API.
  Flags 199 narratives (1.0% of the genome) across three tiers.
  Re-run reproduces the same set from affinage.db alone.

═══════════════════════════════════════════════════════════════════
Authorship + citation

Built in the Cheeseman lab, Whitehead Institute. Source:
github.com/cheeseman-lab/affinage. The accompanying paper [link, when DOI lands].

═══════════════════════════════════════════════════════════════════
Limitations

- Abstract-only ingestion; full-text mechanism literature in PMC is not
  yet ingested.
- 118 hard-miss genes (UniProt-rich, Affinage no-discovery, 0.61% of
  the genome).
- 199 narratives flagged by the deterministic detector for revision.
- No external benchmark against expert-curated mechanism sets.
```

**Each "View system prompt" dropdown** loads the actual prompt text from
the source file — not a paraphrase. The text is the source of truth for
what the model was asked to do. Long prompt blocks render in a
monospace/preformatted block.

**Dropped from current /about:**
- "How to read it" section (homepage paragraphs cover this)
- "Querying it" section (moves to /api page)
- v1 "Citation" section (replaced with the citation paragraph above)
- Colophon eyebrow

### 4.7 API + MCP page `/api`

Page is a "menu of recipes" — one shared reference section listing what's
available, then five collapsible `<details>` blocks, one per surface a
reader might be coming from. Each recipe is self-contained: short prose
+ one code block. No nested sub-recipes — opinionated cuts (one path
per surface) keep dropdowns flat.

```
[masthead]

API & MCP
[lede]
Pick the surface you're working in. Each recipe is self-contained:
one paragraph, one snippet. The data is the same — only the transport
differs.
[lede aside]
The server is hosted on Railway and sleeps when idle, so the first
call after a quiet period takes 20–60 s to warm up.

═══════════════════════════════════════════════════════════════════
What's available     (always visible — shared reference)
REST base URL:  https://affinage-production.up.railway.app/api
MCP endpoint:   https://affinage-production.up.railway.app/mcp
Interactive REST docs: /docs (Swagger UI)

[ REST endpoint table — 11 rows ]
GET /api/gene/{symbol}                       Full GeneRecord JSON
GET /api/mechanistic_narrative/{symbol}      Description paragraph
GET /api/discoveries/{symbol}                Reading-pass per-paper findings
GET /api/teleology/{symbol}                  Synthesis-pass mechanistic history
GET /api/mechanism_profile/{symbol}          Controlled-vocab terms
GET /api/uniprot/{symbol}                    UniProt prefetch slice
GET /api/corpus/{symbol}                     Source papers (citation-ranked)
GET /api/paper/{pmid}                        Paper lookup by PMID
GET /api/search?q={term}                     Full-text search across narratives
GET /api/list?round2=true                    Filtered gene listing
GET /api/neighborhood/{symbol}?hops=N        Graph neighborhood (cytoscape JSON)

[ MCP tool pill row — 9 tools ]
get_gene · get_mechanistic_narrative · get_discoveries · get_teleology
get_mechanism_profile · get_uniprot · get_corpus · get_paper · search_genes

═══════════════════════════════════════════════════════════════════
Recipes      (each is a <details> dropdown, closed by default)

▸ Script (Python or curl)               REST · no setup
  Hit the REST API directly. No auth, no SDK. Returns JSON.
  [ curl + Python snippet ]

▸ Claude.ai web                          MCP · custom connector
  Settings → Connectors → Add custom connector. Paste:
    https://affinage-production.up.railway.app/mcp
  Note: many enterprise workspaces disable custom connectors.
  Use the Claude Desktop recipe below in that case.

▸ Claude Desktop                         MCP · config file
  Settings → Developer → Edit Config. Merge and ⌘Q-restart:
    {"mcpServers": {"affinage": {"command": "npx",
     "args": ["-y", "mcp-remote", "<URL>"]}}}
  Requires Node.js. Routes around enterprise policies that
  block the web UI's custom-connector picker.

▸ Claude Code (CLI)                      MCP · one-liner
  claude mcp add affinage --transport http <URL>

▸ Cursor / other MCP clients             MCP · streamable HTTP
  Same JSON shape, point at <URL>. Cursor: ~/.cursor/mcp.json.
  Continue/Windsurf use their own config locations.
```

**Why a menu of recipes (not the prior REST-then-MCP split):** Claude
Desktop's stable build doesn't natively speak remote streamable-HTTP
MCP — it reads `command`/`args` (stdio) and bridges remote servers via
the `mcp-remote` npm proxy. The previous spec showed only the
forward-looking `url`/`transport` form, which fails in practice for
the lab/PI audience. Different surfaces have meaningfully different
recipes; pretending they're variations of one snippet is misleading.

**Dropped from current state:**
- The agents-callout code-block on the homepage (now lives here)
- MCP setup info that was implicit in /docs (now explicit)
- The single Desktop snippet (replaced by surface-specific recipes)

## 5. Naming and labels

| Schema field / model | Renamed in UI to |
|---|---|
| `mechanistic_narrative` (Pydantic field) | **Description** (section heading) |
| Stage 1 / Sonnet (model name) | **Reading pass** (section subscript) |
| Stage 2 / Opus (model name) | **Synthesis pass** (section subscript) |
| `teleology` with year | **Mechanistic history** (section heading) |
| `teleology` without year | **Open questions** (section heading) |
| `discoveries` (Stage 1 output) | **Evidence** (section heading) |
| `mechanism_profile.molecular_activity` | **Molecular activity** |
| `mechanism_profile.localization` | **Localization** |
| `mechanism_profile.pathway` | **Pathway** |
| `mechanism_profile.partners` | **Partners** |
| `mechanism_profile.complexes` | **Complex memberships** |
| `corpus_meta` (Stage 0 corpus) | **Source papers** |

These names appear in section headings on the gene page, in API endpoint
documentation strings on the /api page, and in the data-lineage subscripts
on each gene-page section.

The schema field names (`mechanistic_narrative`, `teleology`, etc.) **do not change
in the database, the API, the MCP tools, or any internal code**. The
rename is UI-surface only.

## 6. Data the redesign reads

The redesign does not change any data shapes. It reads from:

- `results/affinage.db` (read-only, via `web/src/affinage_web/db.py`)
- `results/audit_flags.csv` (via `web/src/affinage_web/audit_flags.py`)
- `affinage/annotate.py:SYSTEM_PROMPT` and `SYSTEM_PROMPT_ROUND2` (for the About page prompt dropdowns)
- `affinage/synthesize.py:SYSTEM_PROMPT` and `SYSTEM_PROMPT_ROUND2` (same)

Reading the prompts at request-time (rather than baking them at build-time)
means the About page's dropdowns automatically stay in sync with the
prompts the pipeline actually uses.

## 7. Bugs noted along the way

These are correctness fixes, not redesign decisions, but they need to land in the same pass:

1. **Search Enter-key handler** picks the first typeahead hit even when the input is an exact gene-symbol match. Fix per §3.4.
2. **Cytoscape `cose-bilkent` layout** fails to load (extension script tag doesn't auto-register). Fix: drop the extension script tag, use built-in `cose`. (Already applied; preserve in redesign.)
3. The current per-gene page has both an aggregated "Open questions" panel (pulling from EVERY teleology gap) and inline gaps within each year-step. This is double-rendering. Fix: gaps stay inline only on year-backed steps; the standalone "Open questions" section renders only no-year teleology entries (per §4.2).

## 8. Out of scope for this redesign

- The REST API URL contract (paths, query params, response shapes) — unchanged
- The MCP tool definitions (names, signatures, return shapes) — unchanged
- The Pydantic schemas in `affinage/schemas.py` — unchanged
- The DB schema — unchanged
- The right-rail prefetch panels (UniProt, DepMap, OpenCell, HPA, OMIM, AlphaFold) on the gene page — unchanged
- The graph viewer's overall layout, color encoding, sidebar (only the cose-bilkent → cose bug fix and an optional spacing tweak)
- Per-gene comments / annotations — deferred to v1.1 post-submission
- The four paper figures (`paper/fig*.png`) — unchanged
- Any change to `paper/icml2026/affinage.tex` — unchanged

## 9. Implementation notes for the consuming agent

- Existing CSS lives in `web/src/affinage_web/static/affinage.css`. Extend or refactor; do not rebuild from zero. A clean diff is preferable to a green-field rewrite.
- Templates use Jinja2; current files in `web/src/affinage_web/templates/`. The base template is `base.html`; per-page templates are `index.html`, `gene.html`, `graph.html`, `stats.html`, `about.html`. Add `api.html` (does not exist yet — currently the `API` nav link goes to `/docs` which is the FastAPI Swagger UI; the new `/api` route + `api.html` template need to be created).
- All page changes must keep the existing API and MCP routes functional. The redesign is layout/copy/style only.
- After the redesign, the existing test in `web/src/affinage_web` (the FastAPI TestClient smoke tests we've been running) must still pass: every page returns 200; the gene page renders the audit-flag banner for genes in the flagged set; the graph page renders without JS errors.

## 10. Done when

- All 6 pages (`/`, `/gene/{symbol}`, `/graph/{symbol}`, `/stats`, `/about`, `/api`) match the contracts in §4.
- The audit-flag chip and banner render in the new color on flagged genes.
- The Enter-key search bug is fixed.
- The "Reading pass" / "Synthesis pass" / "Description" / "Mechanistic history" / "Open questions" / "Mechanism profile" / "Evidence" / "Source papers" naming is consistent across templates and the API page documentation strings.
- About page's four prompt dropdowns each show the actual prompt text from source.
- Smoke tests still pass (every route returns 200; per-gene page renders correctly for HJURP, TMEM107 (flagged Tier 2), and RHBDL3 (flagged Tier 1)).
