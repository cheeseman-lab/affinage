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

from affinage_web import audit_flags, db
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

# Cache-bust the stylesheet via mtime so a deploy that changes affinage.css
# never serves stale CSS against new HTML class names. Browsers will revalidate
# on every URL change; the file mtime updates whenever the package is rebuilt.
_STATIC_CSS = Path(__file__).parent / "static" / "affinage.css"
try:
    _ASSET_V = str(int(_STATIC_CSS.stat().st_mtime))
except OSError:
    _ASSET_V = "0"
templates.env.globals["asset_v"] = _ASSET_V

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
            f'<a href="https://pubmed.ncbi.nlm.nih.gov/{m.group(1)}/" '
            f'target="_blank" rel="noopener" class="pmid-link">'
            f"PMID:{m.group(1)}</a>"
        ),
        out,
    )
    out = _PMC_RE.sub(
        lambda m: (
            f'<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC{m.group(1)}/" '
            f'target="_blank" rel="noopener" class="pmid-link">'
            f"PMC{m.group(1)}</a>"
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


def _round2_badge(gene: str, open_model: str) -> Optional[dict[str, str]]:
    """Determine status badge from the round2 table.

    - "Round 2 corrected" if gene is in gene_round2 with n_disc_v2 > 0
    - "Round 2 refusal" if n_disc_v2 == 0 and open_model starts with
      "No mechanistic" / "Insufficient"
    - None otherwise
    """
    row = db.get_round2_status(gene)
    if not row:
        return None
    if row.get("n_disc_v2", 0) > 0:
        return {"label": "Round 2 corrected", "cls": "badge-r2-corrected"}
    if open_model and (
        open_model.startswith("No mechanistic") or open_model.startswith("Insufficient")
    ):
        return {"label": "Round 2 refusal", "cls": "badge-r2-refused"}
    return None


# Featured genes shown on the home page (curated demos of the pipeline).
# Blurbs are short hand-written annotations; titles fall back to UniProt.
_FEATURED = [
    (
        "HJURP",
        "Histone chaperone for the centromeric histone H3 variant CENP-A; required for inheritance of the centromere mark across cell division.",
        "centromere · chaperone",
    ),
    (
        "GPI",
        "Glucose-6-phosphate isomerase, second step of glycolysis. Round 2 rescued the narrative from a wrong-protein collision.",
        "glycolysis · enzyme",
    ),
    (
        "NTN1",
        "Netrin-1, the prototypical axon guidance cue. Round 2 corrected an off-target paper-set from a paralog conflation.",
        "guidance · secreted",
    ),
    (
        "MED9",
        "Subunit of the Mediator complex bridging gene-specific transcription factors to RNA Pol II.",
        "transcription · complex",
    ),
    (
        "CDC20",
        "Activator of the anaphase-promoting complex; a paper-source default of choice for QC stress-tests.",
        "mitosis · APC/C",
    ),
    (
        "BRCA1",
        "Tumor suppressor with E3 ligase and BRCT-mediated DNA-damage scaffold roles.",
        "DNA repair · tumor suppressor",
    ),
]


def _featured_genes() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for sym, blurb, tag in _FEATURED:
        up = db.get_uniprot(sym) or {}
        out.append(
            {
                "gene": sym,
                "full_name": up.get("full_name") or "",
                "blurb": blurb,
                "tag": tag,
            }
        )
    return out


# ---------------------------------------------------------------------------
# HTML routes
# ---------------------------------------------------------------------------


@router.get("/", response_class=HTMLResponse)
def index(request: Request) -> Any:
    stats = db.get_site_stats()
    return templates.TemplateResponse(
        request,
        "index.html",
        {
            "active": "home",
            "stats": stats,
            "featured": _featured_genes(),
        },
    )


@router.get("/graph/{symbol}", response_class=HTMLResponse)
def graph_page(request: Request, symbol: str) -> Any:
    """Per-gene literature neighborhood viewer — show the gene plus its
    cited partners as an interactive graph. No claims, just structure."""
    symbol = symbol.upper()
    record = db.get_full_record(symbol)
    if record is None:
        raise HTTPException(status_code=404, detail=f"No record for gene {symbol}")
    stats = db.get_site_stats()
    return templates.TemplateResponse(
        request,
        "graph.html",
        {
            "active": "graph",
            "stats": stats,
            "symbol": symbol,
            "uniprot_full_name": (
                record.get("prefetch_data", {}).get("uniprot", {}).get("full_name", "")
            ),
        },
    )


@router.get("/api/neighborhood/{symbol}")
def api_neighborhood(symbol: str, hops: int = Query(1, ge=1, le=2)) -> JSONResponse:
    """Return the literature neighborhood of `symbol` as a node/edge JSON
    suitable for cytoscape.js or any other graph renderer. Edges are
    'gene cites partner' from the Affinage `gene_partner` table; nodes
    that are themselves in the gene universe are flagged so the renderer
    can link them out."""
    symbol = symbol.upper()
    nbhd = db.get_neighborhood(symbol, hops=hops)
    if nbhd is None:
        raise HTTPException(status_code=404, detail=f"No record for gene {symbol}")
    return JSONResponse(nbhd)


def _load_prompt(module: str, name: str) -> str:
    """Read a SYSTEM_PROMPT* string from `affinage/<module>.py` via AST parsing.

    The web image deliberately doesn't depend on the affinage pipeline
    package (no anthropic SDK, etc.), so we can't `import` the module to
    pluck out a string constant. Instead, parse the source file and
    evaluate the named top-level assignment. Supports the two shapes the
    pipeline uses:
      - `SYSTEM_PROMPT = "..."`  (single string literal)
      - `SYSTEM_PROMPT_ROUND2 = ("..." + SYSTEM_PROMPT)` (concat of literal
        and a previously-defined name in the same module).
    Reading at request time means the About page auto-syncs with whatever
    prompt the pipeline actually used. Returns "" if the file isn't
    available or the AST shape isn't recognised — the dropdown then stays
    empty rather than 500-ing the page.
    """
    import ast

    src_path = Path(__file__).resolve().parents[3] / "affinage" / f"{module}.py"
    if not src_path.exists():
        return ""
    try:
        tree = ast.parse(src_path.read_text(encoding="utf-8"))
    except Exception:
        return ""

    constants: dict[str, str] = {}

    def _eval(node: ast.AST) -> str | None:
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            return node.value
        if isinstance(node, ast.JoinedStr):
            return None  # f-strings can't be statically evaluated
        if isinstance(node, ast.Name):
            return constants.get(node.id)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            left = _eval(node.left)
            right = _eval(node.right)
            if left is None or right is None:
                return None
            return left + right
        return None

    for stmt in tree.body:
        if isinstance(stmt, ast.Assign):
            value = _eval(stmt.value)
            if value is None:
                continue
            for target in stmt.targets:
                if isinstance(target, ast.Name):
                    constants[target.id] = value

    return constants.get(name, "") or ""


@router.get("/api", response_class=HTMLResponse)
def api_page(request: Request) -> Any:
    return templates.TemplateResponse(
        request,
        "api.html",
        {"active": "api", "stats": db.get_site_stats()},
    )


@router.get("/about", response_class=HTMLResponse)
def about_page(request: Request) -> Any:
    stats = db.get_site_stats()
    prompts = {
        "reading_pass": _load_prompt("annotate", "SYSTEM_PROMPT"),
        "synthesis_pass": _load_prompt("synthesize", "SYSTEM_PROMPT"),
        "reading_pass_round2": _load_prompt("annotate", "SYSTEM_PROMPT_ROUND2"),
        "synthesis_pass_round2": _load_prompt("synthesize", "SYSTEM_PROMPT_ROUND2"),
    }
    return templates.TemplateResponse(
        request,
        "about.html",
        {"active": "about", "stats": stats, "prompts": prompts},
    )


@router.get("/stats", response_class=HTMLResponse)
def stats_page(request: Request) -> Any:
    stats = db.get_site_stats()

    # Audit-flag distribution from the deterministic detector.
    flag_total = audit_flags.total_flagged()
    flag_by_tier_raw = audit_flags.by_tier()
    audit_flag_rows = [
        {"label": "Tier 1 — wrong gene", "count": flag_by_tier_raw.get("1_REWRITE", 0), "cls": "tier-1"},
        {"label": "Tier 2 — rerun needed", "count": flag_by_tier_raw.get("2_RERUN", 0), "cls": "tier-2"},
        {"label": "Tier 3 — alt product", "count": flag_by_tier_raw.get("3_ALT_PRODUCT", 0), "cls": "tier-3"},
    ]
    if flag_by_tier_raw.get("5_MIXED"):
        audit_flag_rows.append(
            {"label": "Tier 5 — cross-species focus", "count": flag_by_tier_raw["5_MIXED"], "cls": "tier-5"}
        )

    # Confidence distribution
    confs_raw = db.get_confidence_distribution()
    c_total = sum(r["count"] for r in confs_raw) or 1
    by_c = {r["confidence"]: r["count"] for r in confs_raw}
    confidences = []
    for key, label, cls in [
        ("High", "High", "high"),
        ("Medium", "Medium", "medium"),
        ("Low", "Low", "low"),
    ]:
        n = by_c.get(key, 0)
        confidences.append(
            {
                "label": label,
                "count": n,
                "cls": cls,
                "pct": (n / c_total) * 100 if c_total else 0,
            }
        )

    # Round 2 rules — collapse multi-rule rows into individual rule buckets
    r2_rules_raw = db.get_round2_rule_distribution()
    rule_counts: dict[str, dict[str, int]] = {
        "R1": {"count": 0, "recovered": 0},
        "R2": {"count": 0, "recovered": 0},
        "R3": {"count": 0, "recovered": 0},
    }
    for row in r2_rules_raw:
        rules = [r.strip() for r in (row["rules_fired"] or "").split(",") if r.strip()]
        for r in rules:
            if r in rule_counts:
                rule_counts[r]["count"] += row["count"]
                rule_counts[r]["recovered"] += row["recovered"]
    rule_descs = {
        "R1": "Zero-discovery retry",
        "R2": "Identity check (subject mismatch)",
        "R3": "UniProt name anchor",
    }
    rule_classes = {"R1": "r1", "R2": "r2", "R3": "r3"}
    max_count = max((d["count"] for d in rule_counts.values()), default=1)
    round2_rules = []
    for key in ("R1", "R2", "R3"):
        d = rule_counts[key]
        n = d["count"]
        recov = (d["recovered"] / n * 100) if n else 0
        round2_rules.append(
            {
                "rule": key,
                "desc": rule_descs[key],
                "count": n,
                "recovery": recov,
                "pct": (n / max_count * 100) if max_count else 0,
                "cls": rule_classes[key],
            }
        )

    # Year histogram
    yh = db.get_year_histogram()
    if yh:
        year_min = min(r["year"] for r in yh)
        year_max = max(r["year"] for r in yh)
        ymax_count = max(r["count"] for r in yh) or 1
        bins = []
        years = {r["year"]: r["count"] for r in yh}
        for y in range(year_min, year_max + 1):
            n = years.get(y, 0)
            bins.append(
                {
                    "year": y,
                    "count": n,
                    "height": (n / ymax_count) * 100 if ymax_count else 0,
                    "post_2020": y >= 2020,
                }
            )
    else:
        bins = []
        year_min = year_max = 0
        ymax_count = 1
    year_total = sum(r["count"] for r in yh)
    post_2020_count = sum(r["count"] for r in yh if r["year"] >= 2020)
    post_2020_pct = (post_2020_count / year_total * 100) if year_total else 0

    return templates.TemplateResponse(
        request,
        "stats.html",
        {
            "active": "stats",
            "stats": stats,
            "flag_total": flag_total,
            "audit_flag_rows": audit_flag_rows,
            "confidences": confidences,
            "round2_rules": round2_rules,
            "year_bins": bins,
            "year_min": year_min,
            "year_max": year_max,
            "year_total": year_total,
            "post_2020_count": post_2020_count,
            "post_2020_pct": post_2020_pct,
        },
    )


# Audit-flag chip + banner labels per spec §3.3. The chip is the at-a-glance
# marker in the gene-page header; the banner expands the diagnostic.
_AUDIT_CHIP_BY_TIER = {
    "1_REWRITE": ("wrong gene", "Tier 1 · wrong gene"),
    "2_RERUN": ("rerun needed", "Tier 2 · rerun needed"),
    "3_ALT_PRODUCT": ("alt product", "Tier 3 · alt product"),
    "5_MIXED": ("cross-species focus", "Tier 5 · cross-species focus"),
}


def _enrich_audit_flag(flag: dict | None) -> dict | None:
    if not flag:
        return None
    chip, banner = _AUDIT_CHIP_BY_TIER.get(flag.get("tier", ""), ("flagged", "Flagged"))
    out = dict(flag)
    out["chip_text"] = chip
    out["banner_label"] = banner
    return out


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
        open_model = db.get_open_model(symbol) or ""

    uniprot = db.get_uniprot(symbol) or {}
    corpus = db.get_corpus(symbol, limit=500)
    teleology = db.get_teleology(symbol)
    discoveries = db.get_discoveries(symbol, limit=100)
    mech = db.get_mechanism_profile(symbol)
    omim_entries = db.get_omim_entries(symbol)
    prefetch = record.get("prefetch_data") or {}
    badge = _round2_badge(record["gene"], open_model)
    audit_flag = _enrich_audit_flag(audit_flags.get_flag(record["gene"]))

    # Per spec §4.2: Mechanistic history shows ONLY year-backed teleology;
    # Open Questions shows ONLY no-year teleology entries (the forward-looking
    # summary entries Opus emits). Gaps stay inline within their year-step.
    mech_history = [s for s in (teleology or []) if s.get("year")]
    forward_questions = [
        s for s in (teleology or [])
        if not s.get("year") and (s.get("claim") or s.get("gaps"))
    ]

    # Counts strip: N corpus papers, M distinct PMIDs cited as evidence, K findings.
    n_corpus = len(corpus)
    cited_pmids: set[str] = set()
    for d in discoveries:
        for p in d.get("pmids") or []:
            cited_pmids.add(str(p))

    return templates.TemplateResponse(
        request,
        "gene.html",
        {
            "active": "gene",
            "stats": db.get_site_stats(),
            "gene": record["gene"],
            "open_model_html": _linkify_pmids(open_model) if open_model else "",
            "mech_history": mech_history,
            "forward_questions": forward_questions,
            "discoveries": discoveries,
            "uniprot": uniprot,
            "corpus": corpus,
            "mech": mech,
            "depmap": prefetch.get("depmap") or {},
            "opencell": prefetch.get("opencell") or {},
            "hpa": prefetch.get("hpa") or {},
            "alphafold": prefetch.get("alphafold") or {},
            "omim_entries": omim_entries,
            "status_badge": badge,
            "audit_flag": audit_flag,
            "run_date": record.get("run_date", ""),
            "n_corpus": n_corpus,
            "n_cited_pmids": len(cited_pmids),
            "n_findings": len(discoveries),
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
