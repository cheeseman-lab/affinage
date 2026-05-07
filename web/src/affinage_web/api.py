"""FastAPI routes for the Affinage web viewer.

Mounted as a sidecar on the same uvicorn process that serves the FastMCP
streamable HTTP transport. All reads go through `affinage_web.db` (read-only
SQLite via URI mode).
"""

from __future__ import annotations

import re
from html import escape
from pathlib import Path
from typing import Any, Optional

from fastapi import APIRouter, HTTPException, Query
from fastapi.responses import HTMLResponse, JSONResponse
from fastapi.templating import Jinja2Templates
from starlette.requests import Request

from affinage_web import db
from affinage_web.models import (
    CorpusPaper,
    DiscoveryRow,
    Health,
    MechanismProfile,
    PaperLookup,
    Round2Row,
    SearchHit,
    TeleologyStep,
    UniProtSummary,
)

_TEMPLATES_DIR = Path(__file__).parent / "templates"
templates = Jinja2Templates(directory=str(_TEMPLATES_DIR))

router = APIRouter()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


_PMID_RE = re.compile(r"PMID:(\d+)")
_PMC_RE = re.compile(r"PMC(\d+)")


def _linkify_pmids(text: str) -> str:
    """Mirror of scripts/build_viewer.py:_linkify_pmids — turn PMIDs into <a> tags."""
    out = escape(text)
    out = _PMID_RE.sub(
        lambda m: (
            f'<a href="https://pubmed.ncbi.nlm.nih.gov/{m.group(1)}" '
            f'target="_blank" rel="noopener" class="pmid-link">'
            f'PMID:{m.group(1)}</a>'
        ),
        out,
    )
    out = _PMC_RE.sub(
        lambda m: (
            f'<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC{m.group(1)}/" '
            f'target="_blank" rel="noopener" class="pmid-link">'
            f'PMC{m.group(1)}</a>'
        ),
        out,
    )
    # Soften the look: turn [<a>...</a>, <a>...</a>] into (<a>...</a>, <a>...</a>).
    out = re.sub(
        r"\[(<a [^>]+>[^<]+</a>(?:[,;]\s*<a [^>]+>[^<]+</a>)*)\]",
        lambda m: "(" + m.group(1) + ")",
        out,
    )
    return out


# ---------------------------------------------------------------------------
# HTML routes
# ---------------------------------------------------------------------------


@router.get("/", response_class=HTMLResponse)
def index(request: Request) -> Any:
    return templates.TemplateResponse(
        request,
        "index.html",
        {"stats": db.healthcheck()},
    )


@router.get("/gene/{symbol}", response_class=HTMLResponse)
def gene_page(request: Request, symbol: str) -> Any:
    record = db.get_full_record(symbol)
    if record is None:
        raise HTTPException(status_code=404, detail=f"Gene not found: {symbol}")

    open_model = ""
    narrative = record.get("narrative") or {}
    if isinstance(narrative, dict):
        open_model = narrative.get("open_model") or ""
    if not open_model:
        # Fallback to the projection table.
        open_model = db.get_open_model(symbol) or ""

    discoveries = db.get_discoveries(symbol, limit=50)
    uniprot = db.get_uniprot(symbol) or {}
    corpus = db.get_corpus(symbol, limit=20)

    return templates.TemplateResponse(
        request,
        "gene.html",
        {
            "gene": record["gene"],
            "open_model_html": _linkify_pmids(open_model) if open_model else "",
            "discoveries": discoveries,
            "uniprot": uniprot,
            "corpus": corpus,
            "run_date": record.get("run_date", ""),
        },
    )


# ---------------------------------------------------------------------------
# JSON API
# ---------------------------------------------------------------------------


@router.get("/api/gene/{symbol}")
def api_gene(symbol: str) -> JSONResponse:
    record = db.get_full_record(symbol)
    if record is None:
        raise HTTPException(status_code=404, detail=f"Gene not found: {symbol}")
    return JSONResponse(record)


@router.get("/api/open_model/{symbol}")
def api_open_model(symbol: str) -> dict[str, Any]:
    text = db.get_open_model(symbol)
    if text is None:
        raise HTTPException(status_code=404, detail=f"Gene not found: {symbol}")
    return {"gene": symbol.upper(), "open_model": text}


@router.get("/api/uniprot/{symbol}", response_model=UniProtSummary)
def api_uniprot(symbol: str) -> UniProtSummary:
    row = db.get_uniprot(symbol)
    if row is None:
        raise HTTPException(status_code=404, detail=f"No UniProt record for: {symbol}")
    return UniProtSummary(**row)


@router.get("/api/discoveries/{symbol}", response_model=list[DiscoveryRow])
def api_discoveries(symbol: str, limit: int = 10) -> list[DiscoveryRow]:
    rows = db.get_discoveries(symbol, limit=limit)
    return [DiscoveryRow(**r) for r in rows]


@router.get("/api/corpus/{symbol}", response_model=list[CorpusPaper])
def api_corpus(symbol: str, limit: int = 50) -> list[CorpusPaper]:
    rows = db.get_corpus(symbol, limit=limit)
    return [CorpusPaper(**r) for r in rows]


@router.get("/api/teleology/{symbol}", response_model=list[TeleologyStep])
def api_teleology(symbol: str) -> list[TeleologyStep]:
    """Causal mechanistic-history timeline (Stage 2 narrative.teleology).

    Each step answers a specific mechanistic question and lists the papers
    that established it plus any unresolved gaps.
    """
    rows = db.get_teleology(symbol)
    if not rows:
        raise HTTPException(404, f"No teleology for {symbol}")
    return [TeleologyStep(**r) for r in rows]


@router.get("/api/mechanism_profile/{symbol}", response_model=MechanismProfile)
def api_mechanism_profile(symbol: str) -> MechanismProfile:
    """Controlled-vocabulary classification: GO/Reactome terms + interactors.

    Useful for downstream automation that needs structured fields rather
    than free text.
    """
    profile = db.get_mechanism_profile(symbol)
    return MechanismProfile(**profile)


@router.get("/api/paper/{pmid}", response_model=PaperLookup)
def api_paper(pmid: str) -> PaperLookup:
    """Cross-gene paper lookup. Returns the paper's metadata plus the
    list of genes whose Affinage corpus includes it."""
    rec = db.get_paper(pmid)
    if rec is None:
        raise HTTPException(404, f"PMID {pmid} not found in any gene corpus")
    return PaperLookup(**rec)


@router.get("/api/search", response_model=list[SearchHit])
def api_search(
    q: str = Query(..., min_length=2, description="Free-text query"),
    limit: int = Query(20, ge=1, le=100),
) -> list[SearchHit]:
    return [SearchHit(**r) for r in db.search_genes(q, limit=limit)]


@router.get("/api/list", response_model=list[Round2Row])
def api_list(
    round2: bool = Query(False, description="If true, list rows from gene_round2"),
    rule: Optional[str] = Query(None, description="Filter rules_fired LIKE %rule%"),
    limit: int = Query(100, ge=1, le=1000),
) -> list[Round2Row]:
    if not round2:
        # v1: only round2 listing is supported. A future pass can add full-DB pagination.
        raise HTTPException(
            status_code=400,
            detail="Pass round2=true; full-genome listing endpoint is not yet implemented.",
        )
    return [Round2Row(**r) for r in db.list_round2_genes(rule=rule, limit=limit)]


# ---------------------------------------------------------------------------
# Health
# ---------------------------------------------------------------------------


@router.get("/healthz", response_model=Health)
def healthz() -> Health:
    """Health probe.

    Returns 200 in two states so the Railway pod stays up while the
    persistent volume is being seeded on first deploy:
      - "ok" with row counts when the DB is mounted and queryable.
      - "db_missing" before `railway volume push` has run.
    """
    try:
        info = db.healthcheck()
        return Health(status="ok", **info)
    except FileNotFoundError as e:
        return Health(status="db_missing", db_path=str(e), genes=0, gene_open_model=0)
