"""Affinage MCP server + FastAPI sidecar (dual-transport entry point).

Exposes seven read-only MCP tools over an Affinage SQLite DB and mounts a
small FastAPI app on the same uvicorn process for the human-readable web UI.

Transports:
- stdio (default, for Claude Code local usage): `python -m affinage_web.server`
- HTTP (Railway / claude.ai): `uvicorn affinage_web.server:app ...` or
  `python -m affinage_web.server --http --port 8000`

NO authentication. The data is public read-only.
"""

from __future__ import annotations

import json
import logging
import math
import os
from typing import Optional

from mcp.server.fastmcp import FastMCP
from mcp.server.streamable_http import TransportSecuritySettings
from mcp.types import ToolAnnotations

from affinage_web import db
from affinage_web.api import router as fastapi_router

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


SERVER_INSTRUCTIONS = """Affinage MCP — query the LLM-generated gene annotation database.

Affinage is an LLM-powered annotator that runs Stage 1 (Sonnet) over a
literature corpus to extract dated mechanistic discoveries, then Stage 2
(Opus) to synthesize a 2-3 sentence consensus narrative ("open_model")
with inline PMID citations. Coverage: ~19,291 HGNC protein-coding genes.

Each gene record contains:
  - timeline: chronological discoveries (year, finding, method, confidence, PMIDs)
  - narrative.open_model: declarative consensus paragraph with PMID links
  - narrative.teleology: causal mechanistic history
  - prefetch_data: external metadata (UniProt, DepMap, OpenCell, HPA, OMIM, ...)
  - corpus_meta: ranked source papers

Use `get_open_model(symbol)` for a quick, citation-anchored summary.
Use `get_discoveries(symbol)` to see the evidence chain Stage 1 extracted (each row carries the PMIDs).
Use `get_teleology(symbol)` for the causal narrative — how the mechanism was figured out, year by year, with open gaps.
Use `get_mechanism_profile(symbol)` for the machine-readable classification (GO/Reactome terms, partners, complexes).
Use `search_genes(query)` to find genes whose narratives mention a process or term.
Use `get_corpus(symbol)` to see the citation-ranked source papers Stage 1 read.
Use `get_paper(pmid)` for cross-gene lookup: which Affinage genes cite this PubMed paper.
Use `get_uniprot(symbol)` for an independent UniProt reference (the LLM never sees this).
Use `get_gene(symbol)` for the full record, including prefetch_data for
panels not exposed by the smaller tools.

The `gene_round2` table tracks genes that were re-annotated under stricter
QC rules (R1 = retry on zero discoveries, R2/R3 = identity / name-anchor
issues). `list_round2_genes(rule="R3")` returns the rescued ones."""


# Initialize FastMCP
mcp = FastMCP("affinage", instructions=SERVER_INSTRUCTIONS)
mcp.settings.transport_security = TransportSecuritySettings(
    enable_dns_rebinding_protection=False,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _clean_nan(obj):
    """Replace non-finite floats with None so json.dumps emits valid JSON."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, dict):
        return {k: _clean_nan(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean_nan(v) for v in obj]
    return obj


def _fmt(obj, limit: int = 12000) -> str:
    text = json.dumps(_clean_nan(obj), indent=2, ensure_ascii=False)
    if len(text) > limit:
        text = text[:limit] + "\n... (truncated)"
    return text


# ---------------------------------------------------------------------------
# Tools (7 total — keep this list aligned with README and tests)
# ---------------------------------------------------------------------------


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_gene(symbol: str) -> str:
    """Return the full Affinage GeneRecord JSON for a gene symbol.

    Includes timeline (Stage 1 discoveries), narrative (Stage 2 open_model
    + teleology), prefetch_data (UniProt/DepMap/OpenCell/HPA/...), corpus_meta
    (ranked source papers), and per-stage cost breakdown. Use this when you
    need everything; for a quick summary, prefer `get_open_model`.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
    """
    record = db.get_full_record(symbol)
    if record is None:
        return json.dumps({"error": f"Gene not found: {symbol}"})
    return _fmt(record, limit=200_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_open_model(symbol: str) -> str:
    """Return the declarative consensus narrative paragraph (`open_model`) only.

    The open_model is Affinage's flagship output: 2-3 sentences synthesizing
    the mechanistic literature consensus, with inline PMID citations. Faster
    and cheaper than `get_gene` when you don't need the full record.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
    """
    text = db.get_open_model(symbol)
    if text is None:
        return json.dumps({"error": f"Gene not found: {symbol}"})
    return _fmt({"gene": symbol.upper(), "open_model": text}, limit=20_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_discoveries(symbol: str, limit: int = 10) -> str:
    """Return the Stage 1 timeline rows for a gene.

    Each row is one mechanistic finding: {idx, year, finding, method,
    journal, confidence, confidence_rationale, is_preprint}. Useful when you
    want the evidence chain rather than the synthesized paragraph.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
        limit: Max number of rows (1-100, default 10). Sorted by `idx` (chronological).
    """
    rows = db.get_discoveries(symbol, limit=limit)
    if not rows:
        return json.dumps({"error": f"No discoveries for: {symbol}"})
    return _fmt(rows, limit=20_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def search_genes(query: str, limit: int = 20) -> str:
    """Free-text search over the open_model narratives and UniProt full names.

    Returns hits ranked: UniProt full_name matches first, then open_model
    matches. Each hit has {gene, full_name, snippet}. Uses SQL LIKE; not
    full-text. Two-character minimum query length.

    Args:
        query: Free-text query, e.g. "kinetochore", "RNA polymerase II".
        limit: Max hits (1-100, default 20).
    """
    if not query or len(query.strip()) < 2:
        return json.dumps({"error": "Query must be at least 2 characters"})
    hits = db.search_genes(query, limit=limit)
    return _fmt(hits, limit=15_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def list_round2_genes(rule: Optional[str] = None, limit: int = 100) -> str:
    """List genes that went through Round 2 retry, optionally filtered by rule.

    Round 2 re-annotates genes flagged by structural QC rules:
      R1 = retry on zero discoveries from non-empty corpus
      R2 = gene-identity check (e.g. paper subject != gene)
      R3 = UniProt name anchor (open_model talks about wrong protein family)

    Args:
        rule: Optional filter, one of "R1", "R2", "R3", or None for all.
        limit: Max rows (1-1000, default 100).
    """
    rows = db.list_round2_genes(rule=rule, limit=limit)
    return _fmt({"count": len(rows), "rows": rows}, limit=30_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_uniprot(symbol: str) -> str:
    """Return the UniProt summary fields for a gene.

    Returns {gene, accession, full_name, length_aa, mass_kda, function_text,
    subcellular_location, url}. This is curated UniProt data cached by the
    Affinage prefetch step — the LLM never sees this, so it's a useful
    independent reference when reading an Affinage narrative.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
    """
    row = db.get_uniprot(symbol)
    if row is None:
        return json.dumps({"error": f"No UniProt record for: {symbol}"})
    return _fmt(row, limit=10_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_corpus(symbol: str, limit: int = 50) -> str:
    """Return the citation-ranked paper list Affinage built for this gene.

    Each row: {pmid, title, journal, year, citations, is_preprint}. Sorted by
    citation count (descending) then year. This is the corpus the Stage 1
    LLM read to produce the timeline; use it for source transparency.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
        limit: Max papers (1-500, default 50).
    """
    rows = db.get_corpus(symbol, limit=limit)
    if not rows:
        return json.dumps({"error": f"No corpus papers for: {symbol}"})
    return _fmt(rows, limit=40_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_teleology(symbol: str) -> str:
    """Return the causal mechanistic-history timeline (narrative.teleology).

    Each step is a year-stamped answer to a specific mechanistic question,
    with PMIDs that established it and any open gaps the literature has
    not settled. Where `get_open_model` gives a synthesized paragraph and
    `get_discoveries` gives raw findings, `get_teleology` is the *story*
    of how the mechanism was figured out.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
    """
    rows = db.get_teleology(symbol)
    if not rows:
        return json.dumps({"error": f"No teleology for: {symbol}"})
    return _fmt(rows, limit=30_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_mechanism_profile(symbol: str) -> str:
    """Return controlled-vocabulary classification of the gene's mechanism.

    Stage 2 also produces structured `mechanism_profile` output: lists of
    GO/Reactome terms grouped by axis (molecular_activity, localization,
    pathway), plus protein partners and complex memberships. This is the
    machine-readable companion to the prose `open_model`.

    Args:
        symbol: HGNC gene symbol, e.g. "HJURP".
    """
    profile = db.get_mechanism_profile(symbol)
    return _fmt(profile, limit=20_000)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False),
          structured_output=False)
def get_paper(pmid: str) -> str:
    """Look up a paper by PMID across the entire Affinage corpus.

    Returns the paper's metadata plus the list of genes whose corpus
    includes it. Use this for cross-gene lookups: "what genes did Affinage
    learn from this paper?" Includes a PubMed URL for direct human reading.

    Args:
        pmid: PubMed ID (digits only, e.g. "31000160").
    """
    rec = db.get_paper(pmid)
    if rec is None:
        return json.dumps({"error": f"PMID {pmid} not found in any corpus"})
    return _fmt(rec, limit=20_000)


# ---------------------------------------------------------------------------
# ASGI app: FastMCP streamable HTTP + FastAPI sidecar
# ---------------------------------------------------------------------------


def _build_app():
    """Compose the FastMCP HTTP transport with the FastAPI router.

    FastMCP exposes a Starlette ASGI app via `streamable_http_app()` whose
    own router already mounts the protocol at the path `/mcp` (plus
    discovery endpoints). To avoid `/mcp/mcp`, we copy that route into our
    FastAPI app and reuse the FastMCP app's lifespan so the session manager
    starts up.
    """
    from pathlib import Path

    from fastapi import FastAPI
    from fastapi.staticfiles import StaticFiles

    mcp_app = mcp.streamable_http_app()

    api_app = FastAPI(
        title="Affinage Web",
        description="Read-only HTML + JSON viewer over the Affinage gene DB.",
        version="0.1.0",
        lifespan=mcp_app.router.lifespan_context,
    )

    # Static assets (CSS). Mount before the catch-all FastMCP mount so
    # `/static/*` is dispatched here.
    static_dir = Path(__file__).parent / "static"
    if static_dir.exists():
        api_app.mount("/static", StaticFiles(directory=str(static_dir)), name="static")

    api_app.include_router(fastapi_router)
    # Mount the FastMCP ASGI app at root so its `/mcp` route stays at `/mcp`.
    # This lets the rest of FastAPI's routes win (FastAPI is dispatched first
    # by the surrounding mount), and the MCP handler picks up `/mcp` requests.
    api_app.mount("/", mcp_app)
    return api_app


app = _build_app()


# ---------------------------------------------------------------------------
# CLI entry point (mirrors functional_genomics_mcp pattern)
# ---------------------------------------------------------------------------


def main() -> None:
    """Run the server. Dual transport — stdio (default) or HTTP."""
    import argparse

    parser = argparse.ArgumentParser(description="Affinage MCP + Web server")
    parser.add_argument("--http", action="store_true",
                        help="Run as HTTP server (default: stdio for Claude Code)")
    parser.add_argument("--port", type=int,
                        default=int(os.environ.get("PORT", 8000)),
                        help="HTTP port (default: $PORT or 8000)")
    parser.add_argument("--host", type=str, default="0.0.0.0",
                        help="HTTP host (default: 0.0.0.0)")
    args = parser.parse_args()

    if args.http:
        import uvicorn
        logger.info(f"Starting Affinage HTTP server on {args.host}:{args.port}")
        uvicorn.run(app, host=args.host, port=args.port,
                    proxy_headers=True, forwarded_allow_ips="*")
    else:
        # stdio transport for Claude Code local usage
        mcp.run()


if __name__ == "__main__":
    main()
