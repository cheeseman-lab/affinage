# affinage-web

Read-only FastAPI + FastMCP service over the Affinage gene annotation
SQLite database. Public, no auth — Railway-deployable.

## What it serves

| Surface | Endpoint |
|---|---|
| Search landing page | `GET /` |
| Per-gene HTML view | `GET /gene/{symbol}` |
| Corpus-wide statistics page | `GET /stats` |
| Cluster map / per-gene graph pages | `GET /clusters`, `GET /graph/{symbol}` |
| Interactive API docs (Swagger) | `GET /docs` |
| Full record JSON | `GET /api/gene/{symbol}` |
| Mechanistic narrative | `GET /api/mechanistic_narrative/{symbol}` |
| UniProt summary | `GET /api/uniprot/{symbol}` |
| Audit flag (deterministic R1–R10; null if clean) | `GET /api/audit/{symbol}` |
| Discovery timeline (with PMIDs) | `GET /api/discoveries/{symbol}` |
| Mechanistic-history teleology | `GET /api/teleology/{symbol}` |
| Mechanism profile (terms, partners, complexes) | `GET /api/mechanism_profile/{symbol}` |
| Corpus papers | `GET /api/corpus/{symbol}` |
| Cross-gene paper lookup by PMID | `GET /api/paper/{pmid}` |
| Search | `GET /api/search?q=…&limit=20` |
| Whole partner graph, clustered (one ~158 KB request) | `GET /api/clusters` |
| One cluster's members + internal edges | `GET /api/cluster/{id}` |
| Graph neighborhood of a gene (cytoscape JSON) | `GET /api/neighborhood/{symbol}?hops=1\|2` |
| Snapshot identifier + corpus cutoff | `GET /api/version` |
| Health | `GET /healthz` |
| MCP transport | `*` under `/mcp` (FastMCP streamable HTTP) |

**MCP tools (10):** `get_gene`, `get_mechanistic_narrative`, `get_discoveries`,
`get_teleology`, `get_mechanism_profile`, `get_paper`, `get_corpus`,
`get_uniprot`, `get_audit_flag`, `search_genes`.

**Crawling.** Start with `/api/clusters`: it returns the cluster-level view of
the whole partner graph in a single request, which a per-gene crawl of
`/api/mechanism_profile` would take ~19k requests to rebuild. Record
`/api/version` alongside any crawl — `snapshot` changes only when the
annotations do, so two crawls with the same value saw the same Affinage.
Per-gene endpoints return 404 for a symbol with no record; treat that as "no
record", never as "uncharacterized".

Lookups are HGNC alias-aware: a previous/alias symbol resolves to its current
record (e.g. `ZNRD1` → `POLR1H`), with `resolved_from` reported in the response.

## Local development

```bash
cd /lab/barcheese01/mdiberna/affinage/web
conda create -n affinage_web -c conda-forge python=3.11 uv pip -y
eval "$(conda shell.bash hook)" && conda activate affinage_web
uv pip install -e .

# Point at the snapshot DB so we don't compete with the live pipeline:
export AFFINAGE_DB_PATH=/lab/barcheese01/mdiberna/affinage/results/.snapshot_for_web.db

# HTTP server (FastAPI + FastMCP both mounted on this process):
uvicorn affinage_web.server:app --host 127.0.0.1 --port 8000

# Or via the package CLI:
affinage-web --http --port 8000
```

Smoke tests:

```bash
curl localhost:8000/healthz
curl localhost:8000/api/gene/HJURP | jq '.gene'
curl localhost:8000/api/gene/HJURP | jq '.narrative.mechanistic_narrative | length'
curl 'localhost:8000/api/search?q=kinetochore&limit=5'
curl localhost:8000/gene/HJURP | head
```

## MCP client setup

### Claude Code (stdio, local)

```jsonc
// ~/.claude/mcp.json
{
  "mcpServers": {
    "affinage": {
      "command": "/path/to/conda/envs/affinage_web/bin/python",
      "args": ["-m", "affinage_web.server"],
      "env": {
        "AFFINAGE_DB_PATH": "/lab/barcheese01/mdiberna/affinage/results/affinage.db"
      }
    }
  }
}
```

### claude.ai or any HTTP MCP client (after Railway deploy)

Point your client at `https://<your-railway-app>.up.railway.app/mcp`.
No auth headers — the service is public read-only.

## Railway deploy

The repository ships `web/Dockerfile` and `web/railway.json` so Railway
builds the slim image directly. The DB lives on a 2 GB Railway volume
mounted at `/data`, expected at `/data/affinage.db`.

### Recommended: GitHub-integrated (matches `functional_genomics_mcp` pattern)

Auto-deploy on `git push` to `main`. Once configured, you only touch the
CLI to push the DB to the volume; everything else flows from git.

**One-time setup:**

1. **Push the `web/` directory to GitHub** (the existing
   `cheeseman-lab/affinage` repo works):
   ```bash
   git add web/
   git commit -m "feat(web): Railway-deployable FastAPI + MCP server"
   git push origin main
   ```

2. **Create the Railway project from the GitHub repo:**
   - Go to <https://railway.app/dashboard> → **New Project** →
     **Deploy from GitHub repo** → pick `cheeseman-lab/affinage`.
   - In the service's **Settings** tab, set:
     - **Root Directory** = `web` (so Railway only builds from this subfolder)
     - **Build Command** is read from `railway.json` automatically
     - **Healthcheck Path** = `/healthz`

3. **Add the persistent volume** (Railway dashboard → service → **Volumes**):
   - Mount path: `/data`
   - Size: 2 GB

4. **Push the SQLite DB to the volume** (one-time + after each pipeline
   re-run):
   ```bash
   railway login
   railway link              # bind this local repo to the Railway project
   # If the pipeline is still running, deploy with a snapshot:
   railway volume push results/.snapshot_for_web.db /data/affinage.db
   # Or once the run has finished and persisted:
   railway volume push results/affinage.db /data/affinage.db
   ```

5. **Trigger the first deploy:** push to `main` (or hit "Deploy" in the
   dashboard). Railway builds `web/Dockerfile`, mounts the volume, runs
   the Uvicorn `CMD`. Subsequent pushes auto-deploy.

**Updating after a code change:** `git push` — Railway rebuilds + redeploys.

**Updating after a DB change** (e.g., a pipeline re-run):
```bash
railway volume push results/affinage.db /data/affinage.db
railway redeploy           # forces the running pod to remount the volume
```

### Alternative: CLI-only (no GitHub integration)

If you want to skip GitHub and push code straight from your laptop:

```bash
cd /lab/barcheese01/mdiberna/affinage     # repo root
railway login
railway init                              # create a new project
railway link                              # link this repo to the project
railway volume add --mount-path /data --size 2
railway volume push results/affinage.db /data/affinage.db
railway up                                # builds web/Dockerfile, deploys
```

Updating: `railway up` for code, `railway volume push` for DB.

The service binds `$PORT` automatically. Set no other env vars — the
Dockerfile pins `AFFINAGE_DB_PATH=/data/affinage.db`.

## Tested

- Python 3.11
- FastMCP via `mcp[cli]>=1.2.0`
- SQLite read-only via URI mode (`mode=ro`)
- Verified locally against the 19,291-gene snapshot DB.

## Missed-literature submissions

Community submissions live in a separate writable SQLite on the Railway volume
(`AFFINAGE_SUBMISSIONS_DB_PATH`, default `<AFFINAGE_DB_PATH dir>/submissions.db`).

Env controls:
- `AFFINAGE_SUBMISSIONS_ENABLED=0` — kill-switch (hides the card, rejects posts).
- `AFFINAGE_SUBMISSIONS_RATE_PER_HOUR` — per-client cap (default 5; client IP read from `X-Forwarded-For`).
- `AFFINAGE_SUBMISSIONS_GLOBAL_PER_HOUR` — site-wide hourly cap across all clients (default 50).
- `AFFINAGE_ADMIN_TOKEN` — required as `X-Admin-Token` for `DELETE /missed-literature/{id}`.
- `AFFINAGE_SUBMISSIONS_SALT` — salts the stored IP hash.
- `AFFINAGE_SUBMISSIONS_DB_PATH` — path to the submissions SQLite (default `<AFFINAGE_DB_PATH dir>/submissions.db`).

Moderate from the volume: `python scripts/moderate_submissions.py list` /
`... hide <id>`. Removal is a soft-delete (`hidden=1`).

## Notes

- **No auth.** The service is intentionally public.
- **Read-only DB.** Connections open with `mode=ro` and the schema is
  not initialized here — the source of truth is the upstream Affinage
  pipeline at the repo root.
- **No FTS.** Search uses SQL `LIKE` over `gene_mechanistic_narrative.mechanistic_narrative`
  and `gene_uniprot.full_name`. Adding FTS5 is a follow-up if needed.

## License & Data Reuse

- **Software & code:** [MIT License](../LICENSE).
- **Generated mechanistic narratives, database & API/MCP outputs:**
  [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) (Creative Commons
  Attribution–NonCommercial 4.0 International), freely permitting non-commercial
  academic and open-repository reuse (e.g., NIH portals) with attribution, an
  **AI-generated** label, release version/date (from `GET /api/version`), a link
  back to `https://affinage.wi.mit.edu/gene/<SYMBOL>`, and citation
  (*Di Bernardo & Cheeseman, 2026*,
  [arXiv:2607.02217](https://arxiv.org/abs/2607.02217)).
- **Human-gene scope & caching:** Narratives describe human protein-coding genes
  (flag as human ortholog when displaying on non-human gene pages). Prefer local
  caching or periodic snapshots over uncached live page-load queries. Commercial
  reuse inquiries should be directed to the Whitehead Institute.
- **Upstream reference metadata:** PubMed/NCBI, bioRxiv/medRxiv, HGNC, UniProt,
  Human Protein Atlas, OMIM, DepMap, and OpenCell metadata displayed by the
  service remains subject to each source's respective terms.
