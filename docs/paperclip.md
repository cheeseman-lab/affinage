# Paperclip

Search, read, and analyze 8M+ biomedical papers from the command line

## Overview

Paperclip provides a command-line interface for AI agents where every paper is a directory containing full text, sections, figures, and supplements on a virtual filesystem at `/papers/`.

- Search with natural language or regex across 8M+ papers
- Run subagents to read papers in parallel and return answers to queries
- Pipe results through standard Unix tools (grep, awk, sed, jq, etc.)
- Ask questions over figures
- Query the database directly with SQL

**8M+**Papers indexed**Full text**Every paper searchable**3 sources**bioRxiv · medRxiv · PMC## Installation

1Install Paperclip (Python 3.8+ required):

```
curl -fsSL https://paperclip.gxl.ai/install.sh | bash
```

Installs to `~/.paperclip/` with a wrapper at `~/.local/bin/paperclip`.2Sign in (happens automatically on first use, or run manually):

```
paperclip login
```

3Verify your setup:

```
paperclip config
# Server:  https://paperclip.gxl.ai
# Auth:    ✓ you@example.com
# Config:  ~/.paperclip
```

### Alternative: MCP server

Use Paperclip as an MCP server directly — no local install needed.

When using the MCP server, native CLI commands using `paperclip` are not available.Claude Code1Add the MCP server:

```
claude mcp add --transport http paperclip https://paperclip.gxl.ai/mcp
```

2Start `claude`, enter `/mcp`, and select **Authenticate** under the paperclip server.

Cursor1Add to `~/.cursor/mcp.json` (or `.cursor/mcp.json` in your project):

```
{
  "mcpServers": {
    "paperclip": {
      "url": "https://paperclip.gxl.ai/mcp",
      "type": "http"
    }
  }
}
```

2`Cmd/Ctrl + Shift + P` → **Tools & MCPs**, enable the `paperclip` server, and authenticate.

## Quick Start

```
# Search for papers
paperclip search "CRISPR base editing efficiency"

# Read a paper's metadata
paperclip cat /papers/bio_4f78753a6feb/meta.json

# Preview the first 50 lines
paperclip head -50 /papers/bio_4f78753a6feb/content.lines

# Grep within a single paper
paperclip grep -i "binding affinity" /papers/bio_4f78753a6feb/content.lines

# Grep across the entire corpus
paperclip grep -i "alphamissense" /papers/

# Map over search results with an AI reader
paperclip map --from s_abc123 "What methods were used?"

# Save results to a local file
paperclip search "CRISPR" -n 5 > results.txt
```

Any command works directly as a subcommand. Use `paperclip bash '...'` for pipes and chains:

```
paperclip bash 'search "protein folding" | grep "deep learning"'
```

SearchHybrid search across 8M+ papersMapParallel AI analysis across papersGrepRegex search within or across papersSQLDirect database queriesask-imageVision AI for figures and chartsResultsView, export, and manage saved results## Using with Agents

Once installed (via CLI skill or MCP), invoke Paperclip from Claude Code by mentioning `/paperclip` in your prompt. Claude loads the skill automatically and runs commands on your behalf.

```
❯ Using /paperclip, find the relative frequency of methods which use Boltz
vs. Chai models in papers

● Skill(paperclip)
  ⎿  Successfully loaded skill

● I'll search for papers using both Boltz and Chai as structure prediction
  models, then dig into the methods sections.

● Bash(paperclip search "Boltz structure prediction" -n 50 --all 2>&1 | head -60)
  ⎿  Found 29 papers  [s_1cbc742e]

● Bash(paperclip search "Chai-1 structure prediction" -n 50 --all 2>&1 | head -60)
  ⎿  Found 20 papers  [s_0ef54807]
```

You can also run Paperclip commands directly from the terminal alongside Claude:

```
# In your terminal (while Claude Code is running)
paperclip search "GLP-1 receptor agonist efficacy" -n 5
paperclip map --from s_abc123 "What were the primary endpoints?"
paperclip grep -i "hazard ratio" /papers/med_84637b0c77f5/content.lines
```

Claude Code will automatically use `search → map → synthesize` workflows when you ask research questions. The skill teaches it the full command set.Search and discovery commands use dedicated backends — search indexes, parallel document processing, vision models, and SQL engines. They look and feel like regular shell commands, but each one is powered by specialized infrastructure.

## paperclip search

Search across all sources using hybrid search (Elasticsearch BM25 + vector similarity).```
paperclip search "protein structure prediction" -n 20
paperclip search -e "genome-wide association study"
paperclip search "cancer" --year 2024 --sort date
paperclip search --ranking vector "mechanisms of immune evasion in solid tumors"
paperclip search --ranking bm25 "TP53 R175H mutation"
paperclip search pmc --since 1y "gene therapy"
paperclip search --source biorxiv,pmc "gene therapy"
paperclip search -a "David Baker" -n 20
paperclip search -r "CRISPR.*Cas9"
paperclip search -c "CRISPR"
```

| Parameter | Type | Description |
| --- | --- | --- |
| QUERYrequired | string | Natural language search query (or regex with -r) |
| -n | int= 100 | Number of results (max: 1000) |
| --source | string= all | Filter by source: biorxiv, medrxiv, pmc. Comma-separated for multiple. Also accepted as positional keyword before query. |
| -e, --exact | flag | Exact phrase matching (sets mode to phrase) |
| -m | string= any | Match mode: any, all, 50%, 75%, phrase |
| -r, --regex | flag | Treat query as a regex pattern (uses trigram grep internally) |
| -a, --author | string | Search by author name |
| -t, --title | string | Search by title |
| -c, --count | flag | Count mode — return only the match count, no results |
| -M, --metadata | flag | Search metadata only (not full text) |
| --sort | string= relevance | Sort order: relevance or date |
| --ranking | string= hybrid | Ranking strategy: hybrid, bm25, vector |
| --since | string | Time filter: 30d, 7d, 6m, 1y, etc. |
| --recent | flag | Shorthand for last year |
| --year | string | Filter by publication year (e.g. 2024) |
| --category | string | Filter by subject category (e.g. Neuroscience) |
| --journal | string | Filter by journal name |
| --article-type | string | Filter by article type (e.g. review-article, research-article). PMC only. |
| -T, --type | string | Filter by document type (e.g. youtube, meeting) |
| --tag | string | Tag for result accumulation — multiple searches with the same tag merge results |
| --all | flag | Search full corpus (slower, removes index optimizations) |
| --quiet | flag | Minimal output |
| --json | flag | Return results as JSON |

Every search returns a **results ID** (e.g. `s_1907a2d0`) that can be passed to `map`, `filter`, `reduce`, or `grep --from`.

## paperclip searches

Run multiple search queries in parallel and merge results.```
# Run three searches in parallel
paperclip searches "CRISPR delivery" "gene editing cancer" "viral vectors"

# Tag results for accumulation across calls
paperclip searches --quiet --tag crispr "CRISPR delivery" "gene editing cancer"

# All results accumulated into: s_abc123  [tag: crispr]  (58 unique papers)
```

| Parameter | Type | Description |
| --- | --- | --- |
| QUERIESrequired | string[] | One or more search queries (quoted strings) |
| -n | int= 50 | Limit per search (max: 1000) |
| -m | string | Match mode: any, all, 50%, 75%, phrase |
| -e, --exact | flag | Exact phrase matching |
| --recent | flag | Limit to recent papers |
| --quiet | flag | Minimal output — only the accumulated count and result ID |
| --tag | string | Tag for result accumulation |

## paperclip lookup

Look up papers by a specific metadata field.```
paperclip lookup doi 10.1101/2024.01.15.575556
paperclip lookup author "David Baker" -n 10
paperclip lookup title "CRISPR base editing"
paperclip lookup pmc PMC7194329
paperclip lookup pmid 32943797
paperclip lookup journal "Nature Medicine"
paperclip lookup keywords "CRISPR"
paperclip lookup year 2024
paperclip lookup type review-article
```

| Parameter | Type | Description |
| --- | --- | --- |
| FIELDrequired | string | Field to search (see below) |
| VALUErequired | string | Value to look up |
| -n | int= 25 | Max results |

### Available fields

| Parameter | Type | Description |
| --- | --- | --- |
| doi | TEXT | Digital Object Identifier |
| title | TEXT | Paper title |
| author | TEXT | Author name |
| abstract | TEXT | Abstract text |
| source | TEXT | biorxiv, medrxiv, or pmc |
| month_year, date | TEXT | Publication date (bioRxiv/medRxiv) |
| pmc | TEXT | PMC ID (e.g. PMC7194329). PMC only. |
| pmid | TEXT | PubMed ID. PMC only. |
| journal | TEXT | Journal name. PMC only. |
| publisher | TEXT | Publisher name. PMC only. |
| type | TEXT | Article type (e.g. review-article). PMC only. |
| keywords | TEXT | Keywords. PMC only. |
| category | TEXT | Subject categories. PMC only. |
| license | TEXT | License type. PMC only. |
| year | TEXT | Publication year. PMC only. |
| volume, issue, issn | TEXT | Journal volume, issue, ISSN. PMC only. |

## paperclip grep

Regex search within a paper or across the entire corpus. Corpus-wide grep uses a trigram index — sub-second across 8M+ documents.```
# Corpus-wide regex search
paperclip grep -i "crispr\|cas9" /papers/

# Within a single paper
paperclip grep -i "binding" /papers/bio_4f78753a6feb/content.lines

# Show context lines
paperclip grep -i -C 2 "p53 mutation" /papers/bio_4f78753a6feb/content.lines

# Within a search result set
paperclip grep --from s_abc123 "kinase"

# Multiple patterns (OR'd together)
paperclip grep -e "CRISPR" -e "Cas9" /papers/bio_4f78753a6feb/content.lines
```

| Parameter | Type | Description |
| --- | --- | --- |
| PATTERNrequired | string | Regex pattern (or use -e for multiple) |
| PATH | string | /papers/ for corpus-wide, or /papers/<id>/file.lines for single paper |
| -i | flag | Case-insensitive matching |
| -n | flag | Show line numbers |
| -c | flag | Count matches only |
| -v | flag | Invert match (show non-matching lines) |
| -o | flag | Print only the matching part of lines |
| -w | flag | Match whole words only |
| -l | flag | List only filenames with matches |
| -h | flag | Suppress filename prefix |
| -F | flag | Fixed strings (literal match, no regex) |
| -e PATTERN | string | Explicit pattern (repeatable for multi-pattern OR) |
| -m NUM | int | Stop after NUM matches |
| -A NUM | int | Show NUM lines after each match |
| -B NUM | int | Show NUM lines before each match |
| -C NUM | int | Show NUM lines of context (before and after) |
| --from | string | Grep within a search result set (e.g. --from s_abc123) |

## paperclip scan

Multi-pattern grep — search for several keywords in a single pass, results grouped by pattern.```
paperclip scan /papers/bio_4f78753a6feb/content.lines "AAV" "efficiency" "in vivo"
paperclip scan -i -C 3 /papers/bio_4f78753a6feb/content.lines "p53" "MDM2"
```

| Parameter | Type | Description |
| --- | --- | --- |
| FILErequired | string | Path to the file to scan |
| PATTERNSrequired | string[] | One or more patterns (quoted strings) |
| -i | flag | Case-insensitive matching |
| -C NUM | int= 5 | Lines of context per match |

`scan` is faster than running multiple `grep` calls — it reads the file once and matches all patterns in a single pass.## paperclip sql

Run read-only SQL queries against the unified papers database.```
# Count papers by source
paperclip sql "SELECT source, COUNT(*) FROM documents GROUP BY source"

# Find papers by author
paperclip sql "SELECT title, doi, source FROM documents WHERE authors ILIKE '%Doudna%' LIMIT 5"

# Top journals (PMC papers)
paperclip sql "SELECT journal_title, COUNT(*) c FROM documents WHERE source = 'pmc' GROUP BY 1 ORDER BY c DESC LIMIT 10"

# Recent papers about a topic
paperclip sql "SELECT title, doi, pub_date FROM documents WHERE abstract_text ILIKE '%CRISPR%' ORDER BY pub_date DESC LIMIT 10"
```

| Parameter | Type | Description |
| --- | --- | --- |
| QUERYrequired | string | SQL SELECT statement |
| --source, -s | string= all | Filter by source: pmc or biorxiv |

Only `SELECT` on the `documents` table is allowed. 15-second timeout, 200-row limit.

### Schema: documents

| Parameter | Type | Description |
| --- | --- | --- |
| id | TEXT | Paper identifier |
| title | TEXT | Paper title |
| doi | TEXT | Digital Object Identifier |
| authors | TEXT | Comma-separated author list |
| source | TEXT | 'biorxiv', 'medrxiv', or 'pmc' |
| abstract_text | TEXT | Paper abstract |
| pub_date | TEXT | Publication date (text) |
| journal_title | TEXT | Journal name. PMC only. |
| article_type | TEXT | e.g. research-article, review-article. PMC only. |
| pmid | TEXT | PubMed ID. PMC only. |
| keywords | JSONB | Array of keywords. PMC only. |
| categories | JSONB | Array of subject categories. PMC only. |
| pub_year | INT | Publication year. PMC only. |
| created_at | TIMESTAMP | When the record was indexed |

PMC-only columns are NULL for bioRxiv/medRxiv papers. Use `WHERE source = 'pmc'` when querying these fields.## paperclip export

Export SQL query results to CSV and a table artifact (up to 1,000 rows).```
paperclip export "SELECT title, doi, authors FROM documents WHERE source = 'biorxiv' ORDER BY created_at DESC LIMIT 100"

paperclip export --desc "CRISPR papers 2024" "SELECT DISTINCT d.title, d.doi FROM documents d JOIN content_blocks cb ON d.document_id = cb.document_id WHERE cb.content ILIKE '%CRISPR%' AND d.month_year >= '2024-01'"
```

| Parameter | Type | Description |
| --- | --- | --- |
| QUERYrequired | string | SQL SELECT or WITH statement |
| --desc | string | Description for the export |

The `export` command has access to additional tables beyond `documents`: `content_blocks` (id, document_id, line_number, content, section, block_type) and `figures` (document_id, graphic, source_path). Up to 1,000 rows.

## paperclip map

Run parallel AI reader tasks over multiple papers from a search result.Each paper gets read in full by an LLM that extracts the information you ask for. Results are returned with per-paper answers.

Typical workflow: `search` → `map` → synthesize from results.

Step 1 — Searchbash```
# Step 1: search for papers
$ paperclip search "AAV gene therapy delivery" -n 3

Found 3 papers  [s_1907a2d0]

  1. Covalently linked adenovirus-AAV complexes as a novel
     platform technology for gene therapy
     Logan Thrasher Collins, Wandy Beatty, et al.
     bio_f402e4cf6e4a · bioRxiv · 2024-08-21

  2. Myocardial infarction creates a critical time window
     for AAV gene therapy
     Gonglie Chen, Yueyang Zhang, et al.
     bio_f2997a136fe7 · bioRxiv · 2024-06-10

  3. A facile chemical strategy to synthesize precise
     AAV-protein conjugates for targeted gene delivery
     Quan Pham, Jake Glicksman, et al.
     bio_ea44a956784e · bioRxiv · 2024-07-20

[197ms, saved to s_1907a2d0]
```

Step 2 — Mapbash```
# Step 2: map over those results
$ paperclip map --from s_1907a2d0 \
    "What delivery vector was used and what transduction efficiency was reported?"

Map complete: 3/3 papers

  ✓ Covalently linked adenovirus-AAV complexes as a novel platform...
    The study used covalently linked adenovirus-AAV (Ad-AAV) complexes.
    In vitro, approximately 80% transduction in HEK293 cells.

  ✓ Myocardial infarction creates a critical time window for AAV...
    The study utilized AAV9. Transduction efficiency: 32.4 ± 4.5% at
    1 day post-MI vs 16.2 ± 3.1% in sham controls.

  ✓ A facile chemical strategy to synthesize precise AAV-protein...
    AAV2-HER2 conjugates for targeted delivery to HER2+ cancer cells.
    Explicit transduction efficiency percentages were not provided.
```

| Parameter | Type | Description |
| --- | --- | --- |
| QUERYrequired | string | Question applied to every paper |
| --from | string | Results ID from a previous search (s_xxx). If omitted, uses the last search result. |
| --output_schema | string | JSON schema for structured output per paper |
| --limit | int | Max number of papers to process |
| --offset | int | Skip first N papers in the result set |

Keep search results to 3–10 papers for fast map execution. Use `-n 5` on your search to limit the set. The map command shows a live progress bar during execution.## paperclip reduce

Synthesize results from a map operation into a structured summary.```
# Summarize map results
paperclip reduce --from m_a83650c0 --strategy summarize "What delivery methods are most common?"

# Generate a table
paperclip reduce --from m_a83650c0 --strategy table --columns "Paper,Vector,Efficiency"

# Extract themes
paperclip reduce --from m_a83650c0 --strategy themes
```

| Parameter | Type | Description |
| --- | --- | --- |
| --fromrequired | string | Map results ID (m_xxx) |
| --strategy | string= summarize | Synthesis strategy: summarize, table, themes, consensus, bullet_points, extract |
| QUESTION | string | Optional guiding question for the synthesis |
| --columns | string | Comma-separated column names (for table strategy) |
| --fields | string | Comma-separated field names to extract |
| --limit, --max | int | Max items to include |

## paperclip filter

Filter search results for relevance to a specific query, removing off-topic papers.```
# Filter results — removes irrelevant papers
paperclip filter --from s_abc123 "AAV delivery to the lung"

# Require at least N papers to pass (exit code 1 if fewer survive)
paperclip filter --from s_abc123 --require 5 "AAV delivery to the lung"
```

| Parameter | Type | Description |
| --- | --- | --- |
| --fromrequired | string | Results ID to filter (s_xxx) |
| QUERYrequired | string | The user's original query (used to judge relevance) |
| --require N | int | Fail (exit code 1) if fewer than N papers survive. Filtered results are still saved. |

Previously-evaluated papers are cached — re-running filter after adding new search results only evaluates new papers.

## paperclip ask-image

Analyze figures from papers using vision AI. Requires a paper directory context.```
# List available figures for a paper
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ask_image --list'

# Describe a figure (default question)
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ask_image fig1.tif'

# Ask a specific question about a figure
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ask_image fig1.tif "What does this figure show?"'

# Analyze multiple figures
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ask_image fig1.tif fig2.tif "Compare these"'

# First, list figures to see what's available
paperclip ls /papers/bio_4f78753a6feb/figures/
```

| Parameter | Type | Description |
| --- | --- | --- |
| FIGURE_IDrequired | string | Figure filename (e.g. fig1.tif, 657517v1_fig1.tif) |
| QUESTION | string= "Describe this figure in detail." | Question about the image |
| --list | flag | List available figures for the current paper |

`ask-image` requires being inside a paper directory. From the CLI, wrap with `paperclip bash 'cd /papers/ID/ && ask_image ...'`. When used via MCP, the agent's session maintains the working directory automatically.## paperclip cat

Read file contents from the paper filesystem. Large files are automatically truncated with a section index.```
# Read metadata
paperclip cat /papers/bio_4f78753a6feb/meta.json

# Read full text (first 100 lines by default)
paperclip cat /papers/bio_4f78753a6feb/content.lines

# Read with line numbers
paperclip cat -n /papers/bio_4f78753a6feb/content.lines

# Read first N lines
paperclip cat --lines 50 /papers/bio_4f78753a6feb/content.lines

# Read a specific line range
paperclip cat --lines 100-200 /papers/bio_4f78753a6feb/content.lines

# Read a specific section
paperclip cat /papers/bio_4f78753a6feb/sections/Methods.lines
```

| Parameter | Type | Description |
| --- | --- | --- |
| FILErequired | string | Path to the file to read |
| -n | flag | Show line numbers |
| --lines N | int | Show first N lines (overrides the 100-line default) |
| --lines N-M | range | Show lines N through M |

For large files, `cat` automatically shows the first 100 lines plus a section index. Use `head`, `grep`, or `scan` for more targeted reads.

## paperclip head / tail

Display the first or last lines of a file.```
paperclip head -50 /papers/bio_4f78753a6feb/content.lines
paperclip tail -20 /papers/bio_4f78753a6feb/content.lines

# Short form (equivalent)
paperclip head -n 50 /papers/bio_4f78753a6feb/content.lines
```

| Parameter | Type | Description |
| --- | --- | --- |
| FILErequired | string | Path to the file |
| -n N or -N | int= 10 | Number of lines to show |

## paperclip ls

List directory contents in the paper filesystem.```
paperclip ls /papers/bio_4f78753a6feb/
# meta.json  content.lines  sections/  figures/  supplements/

paperclip ls /papers/bio_4f78753a6feb/sections/
# Introduction.lines  Methods.lines  Results.lines  Discussion.lines

# Long format with token estimates
paperclip ls -l /papers/bio_4f78753a6feb/
```

| Parameter | Type | Description |
| --- | --- | --- |
| PATH | string= current directory | Directory to list |
| -l | flag | Long format (shows permissions, token estimates, titles) |
| -a | flag | Show all entries (including hidden) |

## paperclip tree

Display a directory tree.```
paperclip tree /papers/bio_4f78753a6feb/
paperclip tree -L 2 /papers/bio_4f78753a6feb/
```

| Parameter | Type | Description |
| --- | --- | --- |
| PATH | string= current directory | Directory to display |
| -L, --depth | int= 3 | Maximum depth |

## paperclip wc

Count lines, words, or characters in paper files.```
paperclip wc -l /papers/bio_4f78753a6feb/content.lines
#      847 /papers/bio_4f78753a6feb/content.lines

paperclip wc -w /papers/bio_4f78753a6feb/content.lines
```

| Parameter | Type | Description |
| --- | --- | --- |
| FILErequired | string | File to count |
| -l | flag | Count lines |
| -w | flag | Count words |
| -c, -m | flag | Count characters |

With no flags, all three counts are shown.

## paperclip cd / pwd

Navigate the virtual filesystem within `bash` chains. Entering a paper directory shows a summary with title and token count.```
# cd + command chain (cd only persists within the bash call)
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ls'
paperclip bash 'cd /papers/bio_4f78753a6feb/ && ask_image --list'
paperclip bash 'cd /papers/bio_4f78753a6feb/ && grep -i "kinase" content.lines'
```

`~` expands to `/papers`. From the CLI, `cd` is useful inside `paperclip bash '...'` chains to set context for commands that need a paper directory (like `ask_image`). When Paperclip is used as an MCP server, the agent's session maintains directory state across calls automatically.

## paperclip sort / uniq / cut / tr

Standard text processing utilities, available as subcommands or in pipes.```
# Sort, reverse, numeric, unique
paperclip bash 'grep "kinase" /papers/bio_abc123/content.lines | sort -u'

# Cut specific fields
paperclip bash 'grep "gene" /papers/bio_abc123/content.lines | cut -d: -f2'

# Translate characters
paperclip bash 'head -10 /papers/bio_abc123/content.lines | tr A-Z a-z'
```

| Parameter | Type | Description |
| --- | --- | --- |
| sort | cmd | -r reverse, -n numeric, -u unique |
| uniq | cmd | -c count occurrences, -d only duplicates, -u only unique |
| cut | cmd | -d delimiter, -f field numbers |
| tr | cmd | -d delete chars, -s squeeze repeats, or two charsets for translate |

## paperclip sed

Stream editor (limited subset). Supports address ranges, substitution, and line deletion.```
# Extract lines 50-100
paperclip sed -n '50,100p' /papers/bio_4f78753a6feb/content.lines

# Substitution
paperclip bash 'head -20 /papers/bio_abc123/content.lines | sed "s/CRISPR/crispr/g"'

# Delete matching lines
paperclip bash 'cat /papers/bio_abc123/content.lines | sed "/^$/d"'
```

| Parameter | Type | Description |
| --- | --- | --- |
| EXPRESSIONrequired | string | sed expression (s///, N,Mp, /pattern/d, /pattern/!d) |
| FILE | string | Input file (or pipe via stdin) |
| -n | flag | Suppress default output (print only with p) |

## paperclip awk

Pattern processing (limited subset).```
# Print Nth field
paperclip bash 'grep "kinase" /papers/bio_abc123/content.lines | awk "{print \$2}"'

# Custom delimiter
paperclip bash 'grep "kinase" /papers/bio_abc123/content.lines | awk -F: "{print \$1}"'

# Print matching lines (like grep)
paperclip bash 'cat /papers/bio_abc123/content.lines | awk "/kinase/"'

# Line range
paperclip bash 'cat /papers/bio_abc123/content.lines | awk "NR>=5 && NR<=10"'
```

| Parameter | Type | Description |
| --- | --- | --- |
| PROGRAMrequired | string | Supported: /pattern/, /start/,/end/, {print $N}, NR>=N && NR<=M, {print NR, $0} |
| -F | string= whitespace | Field delimiter |

## paperclip jq

Minimal JSON query tool. Supports dot-path access, keys, and length.```
paperclip bash 'cat /papers/bio_4f78753a6feb/meta.json | jq .title'
paperclip bash 'cat /papers/bio_4f78753a6feb/meta.json | jq keys'
```

| Parameter | Type | Description |
| --- | --- | --- |
| FILTERrequired | string | jq filter: ., .key, .key.subkey, keys, length |

## Pipes & bash

For compound expressions (pipes, `&&`, chains), wrap in `paperclip bash '...'`. Single commands don't need this wrapper.```
# Count grep matches
paperclip bash 'grep -ic "p53" /papers/bio_4f78753a6feb/content.lines'

# Chain search → grep
paperclip bash 'search "CRISPR delivery" -n 10 | grep "AAV"'

# Write results to scratch space
paperclip bash 'grep -i "kinase" /papers/ > /.gxl/kinase_hits.txt'

# Multi-step pipeline
paperclip bash 'head -100 /papers/bio_abc123/content.lines | grep -i "method" | wc -l'
```

Inside `bash`, you can use any allowlisted command without the `paperclip` prefix. Pipes (`|`) and chains (`&&`) work as expected.

Python is also available via `paperclip python "print(2+2)"` or `paperclip python3 script.py`, executed in a sandboxed environment.## paperclip results

View, browse, and export saved search and map results.Every `search`, `lookup`, and `map` command saves its output with a result ID. Use `results` to access them later.

```
# Interactive picker (arrow keys to navigate, enter to save)
paperclip results

# View a specific result
paperclip results s_4a2b61f6

# View a map result
paperclip results m_ec2c9cc9

# Non-interactive list
paperclip results --list

# Export to CSV
paperclip results s_4a2b61f6 --save results.csv

# Export to plain text
paperclip results s_4a2b61f6 --save results.txt
```

| Parameter | Type | Description |
| --- | --- | --- |
| RESULT_ID | string | Specific result to view (s_xxx for search, m_xxx for map) |
| --list | flag | Non-interactive list of all saved results |
| --save PATH | string | Export to file. .csv exports structured data; other extensions export plain text. |

With no arguments, `paperclip results` opens an interactive TUI picker where you can navigate with arrow keys, paginate with n/p, and press enter to select and save.## Redirection

Append `>` to any Paperclip command to save its output to a local file.Standard shell redirection captures command output to your local filesystem.

```
# Save search results locally
paperclip search "CRISPR delivery" -n 10 > crispr_results.txt

# Save a paper's metadata
paperclip cat /papers/bio_4f78753a6feb/meta.json > meta.json

# Save SQL query output
paperclip sql "SELECT title, doi FROM documents WHERE authors ILIKE '%Doudna%' LIMIT 20" > doudna_papers.txt

# Append to an existing file
paperclip search "protein folding" >> research_log.txt

# Download a figure
paperclip cat /papers/bio_abc123/figures/fig1.tif > fig1.tif
```

When `cat` encounters a binary file (image/figure), Paperclip generates a short-lived signed URL and streams the bytes directly — no intermediate text encoding.

## Authentication

Paperclip uses OAuth for authentication. Signing in happens automatically on first use, or you can trigger it manually. Credentials are stored at `~/.paperclip/credentials.json` and refreshed automatically.

```
paperclip login     # opens browser for sign-in
paperclip config    # check auth status
paperclip logout    # clear credentials
```

## Config

Configuration is stored in `~/.paperclip/config.json`.

```
paperclip config                              # show current config
paperclip config --url http://localhost:8002   # set server URL (local dev)
```

| Parameter | Type | Description |
| --- | --- | --- |
| --url | string | Set the server base URL |
| --show | flag | Show current configuration (default when no flags) |
| PAPERCLIP_BASE_URL | env | Env var to override the server base URL |
| PAPERCLIP_CONFIG_DIR | env= ~/.paperclip | Env var to override the config directory |

## Skill Install

Install the Paperclip skill so your coding agent (Claude Code, Codex, Cursor) knows how to use Paperclip automatically.

```
paperclip install
# Select your coding agent:
#   › Claude Code   .claude/skills/paperclip/SKILL.md
#     Codex         AGENTS.md

# Install to a specific project directory
paperclip install --dir /path/to/project
```

The skill file is fetched from the server and stays up to date. It also auto-refreshes on `paperclip login`.## Update

Update Paperclip to the latest version. The CLI also performs silent background update checks (every 4 hours).

```
paperclip update
# Current version: 0.1.2
# Checking for updates...
# ✓ Already up to date (v0.1.2)
```

If an update is available, `paperclip` (with no arguments) will show a hint in the dashboard.

## Filesystem Layout

Each paper lives at `/papers/<id>/` with the following structure:

```
meta.json        — title, authors, doi, date, abstract, journal (JSON)
content.lines    — full text, line-numbered: L<n>: <text>
sections/        — named section files (Introduction.lines, Methods.lines, …)
figures/         — figure files (PMC papers)
supplements/     — supplementary files (PMC papers)
```

Paper IDs use prefixes by source:

- bio_ — bioRxiv papers
- med_ — medRxiv papers
- PMC — PubMed Central papers (e.g. PMC12345678)

**Scratch space:** `/.gxl/` is a writable directory for session files, map outputs, and temporary data.

`content.lines` files can be very long. Always use `head -N` to paginate rather than `cat` for large papers.