"""Read-only SQLite helpers over the Affinage DB.

The production Affinage pipeline owns `results/affinage.db`. This module
opens that file in `mode=ro` so the web service can never accidentally
mutate it. For local development against a snapshot, set
`AFFINAGE_DB_PATH=/.../results/.snapshot_for_web.db`.

The DB has both:
  - a denormalized blob table `genes` (timeline_json, narrative_json, ...)
    which we use for full-record reads and to mirror Affinage's `get_record()`
    JSON shape, and
  - normalized projection tables (`gene_mechanistic_narrative`, `gene_uniprot`,
    `gene_corpus_paper`, `gene_discovery`) which are far cheaper to query for
    search/listing endpoints.

Both come from the same source-of-truth pipeline, so they should agree.
"""

from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator, Optional


# Resolve DB path lazily so tests/dev can override AFFINAGE_DB_PATH.
def _db_path() -> Path:
    env = os.environ.get("AFFINAGE_DB_PATH")
    if env:
        return Path(env).expanduser().resolve()
    # Default to the production DB location relative to repo root. In Docker
    # the Dockerfile sets AFFINAGE_DB_PATH=/data/affinage.db so this branch
    # is only hit during local development without an env var.
    return Path("results/affinage.db").resolve()


# SQLite connections aren't safe to share across threads by default. Use
# a per-thread connection cache so FastAPI's threadpool can reuse them
# without re-opening the file on every request.
_local = threading.local()


def _get_conn() -> sqlite3.Connection:
    conn = getattr(_local, "conn", None)
    if conn is not None:
        return conn
    path = _db_path()
    if not path.exists():
        raise FileNotFoundError(
            f"Affinage DB not found at {path}. Set AFFINAGE_DB_PATH to a valid SQLite file."
        )
    # mode=ro guarantees we can't write even if a tool calls execute() with DML.
    uri = f"file:{path}?mode=ro"
    conn = sqlite3.connect(uri, uri=True, check_same_thread=False)
    conn.row_factory = sqlite3.Row
    _local.conn = conn
    return conn


@contextmanager
def cursor() -> Iterator[sqlite3.Cursor]:
    """Context manager yielding a cursor on the per-thread read-only connection."""
    cur = _get_conn().cursor()
    try:
        yield cur
    finally:
        cur.close()


# ---------------------------------------------------------------------------
# Symbol resolution (HGNC alias-aware)
# ---------------------------------------------------------------------------
# Older papers index a gene under a previous symbol, so a request for ZNRD1
# must resolve to the record stored under its current symbol POLR1H. The
# gene_hgnc_alias table maps canonical gene -> {prev_symbol, alias_symbol};
# we invert it once into an in-memory map so resolution is a dict lookup with
# no per-request query. The DB is read-only and only changes on redeploy, so
# the cache never goes stale within a process.

_alias_lock = threading.Lock()
_known: Optional[set[str]] = None
_alias_to_canon: Optional[dict[str, tuple[str, str]]] = None


def _load_symbol_maps() -> tuple[set[str], dict[str, tuple[str, str]]]:
    global _known, _alias_to_canon
    if _known is not None and _alias_to_canon is not None:
        return _known, _alias_to_canon
    with _alias_lock:
        if _known is not None and _alias_to_canon is not None:
            return _known, _alias_to_canon
        try:
            with cursor() as cur:
                known = {
                    r[0].upper() for r in cur.execute("SELECT gene FROM gene_mechanistic_narrative")
                }
                try:
                    rows = cur.execute("SELECT gene, alias, kind FROM gene_hgnc_alias").fetchall()
                except sqlite3.OperationalError:
                    rows = []
        except FileNotFoundError:
            _known, _alias_to_canon = set(), {}
            return _known, _alias_to_canon
        # prev_symbol is a stronger resolution signal than alias_symbol.
        rank = {"prev_symbol": 0, "alias_symbol": 1}
        best: dict[str, tuple[int, str, str]] = {}
        for r in rows:
            canon = (r["gene"] or "").upper()
            alias = (r["alias"] or "").upper()
            if not canon or not alias or canon not in known:
                continue
            if alias in known:
                continue  # never let an alias shadow a real symbol
            score = rank.get(r["kind"] or "", 2)
            prev = best.get(alias)
            if prev is None or score < prev[0]:
                best[alias] = (score, canon, r["kind"] or "")
        _known = known
        _alias_to_canon = {a: (canon, kind) for a, (_, canon, kind) in best.items()}
        return _known, _alias_to_canon


def resolve_symbol(symbol: str) -> tuple[str, Optional[str]]:
    """Resolve a possibly-aliased gene symbol to its canonical Affinage record.

    Returns (canonical_symbol, alias_kind). If `symbol` already has a record,
    or no alias maps it, returns (symbol.upper(), None) so callers 404 as
    usual on a genuinely unknown symbol.
    """
    s = (symbol or "").upper()
    known, amap = _load_symbol_maps()
    if s in known:
        return s, None
    hit = amap.get(s)
    if hit:
        return hit
    return s, None


def _canon(gene: str) -> str:
    """Uppercased, alias-resolved symbol for per-gene reads."""
    return resolve_symbol(gene)[0]


def healthcheck() -> dict[str, Any]:
    """Verify DB connectivity. Returns counts; raises on failure."""
    with cursor() as cur:
        n_genes = cur.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
        n_open = cur.execute("SELECT COUNT(*) FROM gene_mechanistic_narrative").fetchone()[0]
    return {"genes": n_genes, "gene_mechanistic_narrative": n_open, "db_path": str(_db_path())}


_version_cache: dict[str, Any] | None = None
_version_lock = threading.Lock()


def get_version() -> dict[str, Any]:
    """Return a stable identifier for the DB snapshot this process is serving.

    `content_sha256` hashes every gene's (symbol, run_date, mechanistic
    narrative) in symbol order, so two deployments report the same value iff
    they serve the same annotations. Each gene's corpus is retrieved when it
    is annotated, so the newest run_date is the corpus cutoff. Cached once per
    process — the DB only changes when it is replaced.
    """
    global _version_cache
    if _version_cache is not None:
        return _version_cache
    with _version_lock:
        if _version_cache is not None:
            return _version_cache
        h = hashlib.sha256()
        n_genes = 0
        run_min = run_max = ""
        # Two table-order scans joined in Python: an ORDER BY on `genes` walks
        # its blob-heavy rows in index order, which is random I/O over the file.
        with cursor() as cur:
            run_dates = dict(cur.execute("SELECT gene, run_date FROM genes").fetchall())
            narratives = dict(
                cur.execute(
                    "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative"
                ).fetchall()
            )
        for gene in sorted(run_dates):
            run_date = run_dates[gene]
            for field in (gene, run_date, narratives.get(gene)):
                h.update((field or "").encode("utf-8"))
                h.update(b"\0")
            n_genes += 1
            if run_date:
                run_min = run_date if not run_min else min(run_min, run_date)
                run_max = max(run_max, run_date)
        digest = h.hexdigest()
        cutoff = run_max[:10]
        _version_cache = {
            "snapshot": f"{cutoff or 'empty'}-{digest[:12]}",
            "content_sha256": digest,
            "corpus_cutoff": cutoff,
            "run_date_min": run_min,
            "run_date_max": run_max,
            "genes": n_genes,
        }
    return _version_cache


# ---------------------------------------------------------------------------
# Stats / aggregate queries (cheap; cached on first call)
# ---------------------------------------------------------------------------


_stats_cache: dict[str, Any] | None = None
_stats_lock = threading.Lock()


def get_site_stats() -> dict[str, Any]:
    """Return cached aggregates for the home/stats pages.

    Calls are O(N) over a few summary tables, so we cache once per process.
    The data is read-only and only changes when the DB is replaced.
    """
    global _stats_cache
    if _stats_cache is not None:
        return _stats_cache
    with _stats_lock:
        if _stats_cache is not None:
            return _stats_cache
        with cursor() as cur:
            n_genes = cur.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
            n_disc = cur.execute("SELECT COUNT(*) FROM gene_discovery").fetchone()[0]
            n_papers = cur.execute("SELECT COUNT(DISTINCT pmid) FROM gene_corpus_paper").fetchone()[
                0
            ]
            last_run_iso = cur.execute("SELECT MAX(run_date) FROM genes").fetchone()[0] or ""
            # Total LLM spend summed from each record's stored cost_json — dynamic
            # so the figure tracks the DB and never goes stale against a re-run.
            cost_total = 0.0
            for (cj,) in cur.execute(
                "SELECT cost_json FROM genes WHERE cost_json IS NOT NULL AND cost_json != ''"
            ):
                try:
                    cost_total += float(json.loads(cj).get("total_usd") or 0)
                except (ValueError, TypeError):
                    pass
        # Format YYYY-MM-DD... → MM/YYYY for the public-facing run-date label.
        last_run_short = ""
        if len(last_run_iso) >= 7 and last_run_iso[4] == "-":
            last_run_short = f"{last_run_iso[5:7]}/{last_run_iso[:4]}"

        _stats_cache = {
            "genes": n_genes,
            "discoveries": n_disc,
            "papers": n_papers,
            "cost_v1": cost_total,
            "cost_total": cost_total,
            "last_run_iso": last_run_iso,
            "last_run_short": last_run_short,
        }
    return _stats_cache


def get_confidence_distribution() -> list[dict[str, Any]]:
    """Return rows from gene_discovery grouped by confidence."""
    with cursor() as cur:
        rows = cur.execute(
            "SELECT confidence, COUNT(*) AS n FROM gene_discovery GROUP BY confidence"
        ).fetchall()
    return [{"confidence": r["confidence"], "count": r["n"]} for r in rows]


def get_year_histogram(min_year: int = 1980, max_year: int = 2026) -> list[dict[str, Any]]:
    """Return per-year discovery counts for histogram."""
    with cursor() as cur:
        rows = cur.execute(
            "SELECT year, COUNT(*) AS n FROM gene_discovery "
            "WHERE year >= ? AND year <= ? GROUP BY year ORDER BY year",
            (min_year, max_year),
        ).fetchall()
    return [{"year": r["year"], "count": r["n"]} for r in rows]


def get_omim_entries(gene: str) -> list[dict[str, Any]]:
    """Return OMIM entries (mim_id, title, url) for a gene."""
    gene = _canon(gene)
    with cursor() as cur:
        rows = cur.execute(
            "SELECT * FROM gene_omim WHERE gene = ? LIMIT 10",
            (gene,),
        ).fetchall()
    return [dict(r) for r in rows]


def get_specimen_no(gene: str) -> Optional[int]:
    """Return the alphabetical rank of a gene as its 'specimen number'."""
    gene = _canon(gene)
    with cursor() as cur:
        row = cur.execute(
            "SELECT COUNT(*) + 1 AS n FROM gene_mechanistic_narrative WHERE gene < ?",
            (gene,),
        ).fetchone()
    return row["n"] if row else None


# ---------------------------------------------------------------------------
# Full-record read (mirrors affinage/db.py:get_record)
# ---------------------------------------------------------------------------


def get_full_record(gene: str) -> Optional[dict[str, Any]]:
    """Return the full GeneRecord dict (timeline + narrative + prefetch + corpus + cost).

    Mirrors the JSON shape of `affinage.db.get_record(...).model_dump()`.
    """
    gene = _canon(gene)
    with cursor() as cur:
        row = cur.execute(
            "SELECT gene, run_date, timeline_json, narrative_json, "
            "prefetch_data_json, corpus_meta_json, cost_json, "
            "stage1_raw, stage2_raw FROM genes WHERE gene = ?",
            (gene,),
        ).fetchone()
    if row is None:
        return None
    return {
        "gene": row["gene"],
        "run_date": row["run_date"] or "",
        "timeline": json.loads(row["timeline_json"]) if row["timeline_json"] else None,
        "narrative": json.loads(row["narrative_json"]) if row["narrative_json"] else None,
        "prefetch_data": json.loads(row["prefetch_data_json"] or "{}"),
        "corpus_meta": json.loads(row["corpus_meta_json"] or "[]"),
        "cost": json.loads(row["cost_json"] or "{}"),
        "stage1_raw": row["stage1_raw"] or "",
        "stage2_raw": row["stage2_raw"] or "",
        "audit_flag": get_audit_flag(row["gene"]),
    }


def get_audit_flag(gene: str) -> Optional[dict[str, Any]]:
    """Return the deterministic R1–R10 audit flag for a gene, or None.

    Sourced from `gene_audit_flag` (written by scripts/detect_audit_flags.py):
    output-side concordance flags carrying tier, verdict, subtype, the rules
    that fired, and a one-line issue. Returns None for unflagged genes or when
    the table is absent on an older DB snapshot.
    """
    gene = _canon(gene)
    with cursor() as cur:
        try:
            row = cur.execute(
                "SELECT gene, tier, verdict, subtype, uniprot_band, rules_fired, issue "
                "FROM gene_audit_flag WHERE gene = ?",
                (gene,),
            ).fetchone()
        except sqlite3.OperationalError:
            return None
    return dict(row) if row else None


def get_gene_eval(gene: str) -> Optional[dict[str, Any]]:
    """Per-gene cross-family (Prometheus-8x7b) evaluation, or None.

    Two independent judgements when available (gene_pairwise / gene_faithfulness,
    written by scripts/load_eval_into_db.py):
      - pairwise: blind, position-swapped head-to-head quality vs UniProt
        (verdict win/tie/loss, win = Affinage preferred);
      - faithfulness: per-claim corpus-grounding tally (n_supported / n_total).
    Returns None when neither table has a row for the gene (e.g. UniProt carries
    no substantive function, so no head-to-head, and the gene has no narrative).
    """
    gene = _canon(gene)
    out: dict[str, Any] = {}
    with cursor() as cur:
        try:
            row = cur.execute(
                "SELECT verdict FROM gene_pairwise WHERE gene = ?", (gene,)
            ).fetchone()
            if row:
                out["pairwise"] = row["verdict"]
        except sqlite3.OperationalError:
            pass
        try:
            row = cur.execute(
                "SELECT n_supported, n_total FROM gene_faithfulness WHERE gene = ?", (gene,)
            ).fetchone()
            if row and row["n_total"]:
                out["faith_supported"] = row["n_supported"]
                out["faith_total"] = row["n_total"]
                out["faith_pct"] = 100.0 * row["n_supported"] / row["n_total"]
        except sqlite3.OperationalError:
            pass
    return out or None


# ---------------------------------------------------------------------------
# Slim projections (use the normalized tables for speed)
# ---------------------------------------------------------------------------


def get_mechanistic_narrative(gene: str) -> Optional[str]:
    gene = _canon(gene)
    with cursor() as cur:
        row = cur.execute(
            "SELECT mechanistic_narrative FROM gene_mechanistic_narrative WHERE gene = ?", (gene,)
        ).fetchone()
    return row["mechanistic_narrative"] if row else None


def get_uniprot(gene: str) -> Optional[dict[str, Any]]:
    gene = _canon(gene)
    with cursor() as cur:
        row = cur.execute(
            "SELECT gene, accession, full_name, length_aa, mass_kda, "
            "function_text, subcellular_location, url "
            "FROM gene_uniprot WHERE gene = ?",
            (gene,),
        ).fetchone()
    if row is None:
        return None
    return dict(row)


def get_discoveries(gene: str, limit: int = 10) -> list[dict[str, Any]]:
    gene = _canon(gene)
    limit = max(1, min(int(limit), 100))
    with cursor() as cur:
        rows = cur.execute(
            "SELECT idx, year, finding, method, journal, confidence, "
            "confidence_rationale, is_preprint "
            "FROM gene_discovery WHERE gene = ? "
            "ORDER BY idx ASC LIMIT ?",
            (gene, limit),
        ).fetchall()
        # Attach PMIDs (stored separately in discovery_pmid)
        pmid_rows = cur.execute(
            "SELECT idx, pmid FROM discovery_pmid WHERE gene = ? ORDER BY idx, pmid",
            (gene,),
        ).fetchall()
    pmids_by_idx: dict[int, list[str]] = {}
    for r in pmid_rows:
        pmids_by_idx.setdefault(r["idx"], []).append(str(r["pmid"]))
    out = []
    for r in rows:
        d = dict(r)
        d["pmids"] = pmids_by_idx.get(d["idx"], [])
        out.append(d)
    return out


def get_teleology(gene: str) -> list[dict[str, Any]]:
    """Return the causal mechanistic-history timeline.

    Each step is a dated answer to a specific mechanistic question, with
    associated PMIDs and any open gaps the literature did not settle.
    Sourced from `gene_teleology` + `teleology_pmid` + `teleology_gap`.
    """
    gene = _canon(gene)
    with cursor() as cur:
        rows = cur.execute(
            "SELECT step_idx, year, claim, evidence, confidence "
            "FROM gene_teleology WHERE gene = ? ORDER BY step_idx ASC",
            (gene,),
        ).fetchall()
        pmid_rows = cur.execute(
            "SELECT step_idx, pmid FROM teleology_pmid WHERE gene = ?",
            (gene,),
        ).fetchall()
        gap_rows = cur.execute(
            "SELECT step_idx, gap_idx, gap FROM teleology_gap WHERE gene = ? "
            "ORDER BY step_idx, gap_idx",
            (gene,),
        ).fetchall()
    pmids_by_step: dict[int, list[str]] = {}
    for r in pmid_rows:
        pmids_by_step.setdefault(r["step_idx"], []).append(str(r["pmid"]))
    gaps_by_step: dict[int, list[str]] = {}
    for r in gap_rows:
        gaps_by_step.setdefault(r["step_idx"], []).append(r["gap"] or "")
    return [
        {
            "step_idx": r["step_idx"],
            "year": r["year"],
            "claim": r["claim"] or "",
            "evidence": r["evidence"] or "",
            "confidence": r["confidence"] or "",
            "pmids": pmids_by_step.get(r["step_idx"], []),
            "gaps": gaps_by_step.get(r["step_idx"], []),
        }
        for r in rows
    ]


def get_mechanism_profile(gene: str) -> dict[str, Any]:
    """Return controlled-vocabulary classification for the gene.

    Aggregates `gene_term` (axis = molecular_activity / localization /
    pathway), `gene_partner` (PPI free text), and `gene_complex` (CORUM
    matches) into one dict suitable for downstream automation.
    """
    gene = _canon(gene)
    with cursor() as cur:
        term_rows = cur.execute(
            "SELECT axis, term_id, term_label, support_count "
            "FROM gene_term WHERE gene = ? ORDER BY axis, support_count DESC",
            (gene,),
        ).fetchall()
        partner_rows = cur.execute(
            "SELECT partner FROM gene_partner WHERE gene = ? ORDER BY partner",
            (gene,),
        ).fetchall()
        complex_rows = cur.execute(
            "SELECT complex_name FROM gene_complex WHERE gene = ? ORDER BY complex_name",
            (gene,),
        ).fetchall()
    by_axis: dict[str, list[dict[str, Any]]] = {
        "molecular_activity": [],
        "localization": [],
        "pathway": [],
    }
    for r in term_rows:
        axis = r["axis"]
        if axis in by_axis:
            by_axis[axis].append(
                {
                    "term_id": r["term_id"],
                    "term_label": r["term_label"] or "",
                    "support_count": r["support_count"] or 0,
                }
            )
    return {
        "gene": gene,
        "molecular_activity": by_axis["molecular_activity"],
        "localization": by_axis["localization"],
        "pathway": by_axis["pathway"],
        "partners": [r["partner"] for r in partner_rows],
        "complexes": [r["complex_name"] for r in complex_rows],
    }


def get_paper(pmid: str, limit_genes: int = 100) -> Optional[dict[str, Any]]:
    """Look up a paper by PMID across the entire corpus.

    Returns the paper's metadata plus the list of genes whose corpus
    includes it. Useful for cross-gene lookups (e.g. "what genes did
    Affinage learn from this paper?").
    """
    pmid = str(pmid).strip()
    if not pmid:
        return None
    with cursor() as cur:
        rows = cur.execute(
            "SELECT gene, title, journal, year, citations, is_preprint "
            "FROM gene_corpus_paper WHERE pmid = ? "
            "ORDER BY citations DESC, year DESC LIMIT ?",
            (pmid, max(1, min(int(limit_genes), 1000))),
        ).fetchall()
    if not rows:
        return None
    first = rows[0]
    return {
        "pmid": pmid,
        "title": first["title"] or "",
        "journal": first["journal"] or "",
        "year": first["year"],
        "citations": first["citations"],
        "is_preprint": first["is_preprint"] or 0,
        "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
        "in_n_genes": len(rows),
        "genes": [r["gene"] for r in rows],
    }


def get_corpus(gene: str, limit: int = 50) -> list[dict[str, Any]]:
    gene = _canon(gene)
    limit = max(1, min(int(limit), 500))
    with cursor() as cur:
        rows = cur.execute(
            "SELECT pmid, title, journal, year, citations, is_preprint "
            "FROM gene_corpus_paper WHERE gene = ? "
            "ORDER BY citations DESC, year DESC LIMIT ?",
            (gene, limit),
        ).fetchall()
    return [dict(r) for r in rows]


# ---------------------------------------------------------------------------
# Search / listing
# ---------------------------------------------------------------------------


def search_genes(query: str, limit: int = 20) -> list[dict[str, Any]]:
    """LIKE search over `gene_mechanistic_narrative.mechanistic_narrative` and `gene_uniprot.full_name`.

    Returns at most `limit` rows, each a dict with gene, mechanistic_narrative_snippet,
    full_name. Uses two SELECTs unioned via Python so we can rank: name
    matches first, then mechanistic_narrative matches.
    """
    query = (query or "").strip()
    if not query:
        return []
    limit = max(1, min(int(limit), 100))
    like = f"%{query}%"
    seen: set[str] = set()
    out: list[dict[str, Any]] = []

    with cursor() as cur:
        # Pass 0: exact gene-symbol match wins. Typing "CDC20" must surface
        # /gene/CDC20 first even if the symbol doesn't appear in any UniProt
        # full_name (CDC20's UniProt name is "Cell-division cycle protein 20").
        row = cur.execute(
            "SELECT om.gene AS gene, u.full_name AS full_name, "
            "       om.mechanistic_narrative AS mechanistic_narrative "
            "FROM gene_mechanistic_narrative om "
            "LEFT JOIN gene_uniprot u ON u.gene = om.gene "
            "WHERE om.gene = ? COLLATE NOCASE LIMIT 1",
            (query,),
        ).fetchone()
        if row is not None:
            seen.add(row["gene"])
            out.append(
                _search_hit(row["gene"], row["full_name"], row["mechanistic_narrative"], query)
            )
            if len(out) >= limit:
                return out[:limit]

        # Pass 1: prefer matches in UniProt full_name (more specific signal).
        rows = cur.execute(
            "SELECT u.gene AS gene, u.full_name AS full_name, "
            "       om.mechanistic_narrative AS mechanistic_narrative "
            "FROM gene_uniprot u "
            "LEFT JOIN gene_mechanistic_narrative om ON om.gene = u.gene "
            "WHERE u.full_name LIKE ? COLLATE NOCASE "
            "ORDER BY u.gene LIMIT ?",
            (like, limit),
        ).fetchall()
        for r in rows:
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            out.append(_search_hit(r["gene"], r["full_name"], r["mechanistic_narrative"], query))
        if len(out) >= limit:
            return out[:limit]

        # Pass 2: matches in the mechanistic_narrative narrative.
        remaining = limit - len(out)
        rows = cur.execute(
            "SELECT om.gene AS gene, om.mechanistic_narrative AS mechanistic_narrative, "
            "       u.full_name AS full_name "
            "FROM gene_mechanistic_narrative om "
            "LEFT JOIN gene_uniprot u ON u.gene = om.gene "
            "WHERE om.mechanistic_narrative LIKE ? COLLATE NOCASE "
            "ORDER BY om.gene LIMIT ?",
            (like, remaining + len(seen)),
        ).fetchall()
        for r in rows:
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            out.append(_search_hit(r["gene"], r["full_name"], r["mechanistic_narrative"], query))
            if len(out) >= limit:
                break
    return out[:limit]


def _search_hit(
    gene: str, full_name: Optional[str], mechanistic_narrative: Optional[str], query: str
) -> dict[str, Any]:
    snippet = ""
    if mechanistic_narrative:
        text = mechanistic_narrative
        idx = text.lower().find(query.lower())
        if idx >= 0:
            start = max(0, idx - 60)
            end = min(len(text), idx + len(query) + 120)
            snippet = (
                ("..." if start > 0 else "") + text[start:end] + ("..." if end < len(text) else "")
            )
        else:
            snippet = text[:200] + ("..." if len(text) > 200 else "")
    return {
        "gene": gene,
        "full_name": full_name or "",
        "snippet": snippet,
    }


def get_neighborhood(gene: str, hops: int = 1) -> Optional[dict[str, Any]]:
    """Return the gene's literature neighborhood as a {nodes, edges} dict.

    For a center gene G:
      - nodes: G plus every partner P that Affinage cites for G; if
        hops=2, also each partner of those partners that's in the
        Affinage universe.
      - edges: directed `cites` edges from each gene to its partners.

    Each node carries: id (symbol), in_universe (bool, True if Affinage
    has a record for the symbol), is_center (only G), n_partners (only
    set for in-universe nodes), uniprot_band, primary_activity.
    """
    gene = _canon(gene)
    with cursor() as cur:
        # Verify the center gene exists.
        center_row = cur.execute(
            "SELECT gene FROM gene_mechanistic_narrative WHERE gene = ?", (gene,)
        ).fetchone()
        if center_row is None:
            return None

        # Universe = every gene with an mechanistic_narrative. Used for in-universe flag.
        universe = {
            r["gene"] for r in cur.execute("SELECT gene FROM gene_mechanistic_narrative").fetchall()
        }

        # Partner-popularity: how many distinct genes cite this partner.
        partner_pop = {
            r["partner"]: r["n"]
            for r in cur.execute(
                "SELECT partner, COUNT(DISTINCT gene) AS n FROM gene_partner GROUP BY partner"
            ).fetchall()
        }

        # UniProt-band + primary-activity lookups.
        up_band: dict[str, str] = {}
        up_chars: dict[str, int] = {}
        for r in cur.execute(
            "SELECT gene, COALESCE(LENGTH(function_text),0) AS L FROM gene_uniprot"
        ).fetchall():
            L = r["L"]
            up_chars[r["gene"]] = L
            up_band[r["gene"]] = (
                "empty" if L == 0 else "sparse" if L < 200 else "medium" if L < 1000 else "rich"
            )

        primary_activity: dict[str, str] = {}
        primary_localization: dict[str, str] = {}
        primary_pathway: dict[str, str] = {}
        terms_by_gene: dict[str, dict[str, list[str]]] = {}
        for r in cur.execute(
            "SELECT gene, axis, term_label FROM gene_term WHERE term_label != ''"
        ).fetchall():
            ax = r["axis"]
            label = r["term_label"]
            if ax == "molecular_activity":
                primary_activity.setdefault(r["gene"], label)
            elif ax == "localization":
                primary_localization.setdefault(r["gene"], label)
            elif ax == "pathway":
                primary_pathway.setdefault(r["gene"], label)
            terms_by_gene.setdefault(r["gene"], {}).setdefault(ax, []).append(label)
        complexes_by_gene: dict[str, list[str]] = {}
        for r in cur.execute(
            "SELECT gene, complex_name FROM gene_complex WHERE complex_name != ''"
        ).fetchall():
            complexes_by_gene.setdefault(r["gene"], []).append(r["complex_name"])

        # 1-hop partners of center — restricted to in-universe (HGNC-mapped)
        # symbols only. Free-text partners (complex names, aliases that
        # didn't resolve, off-universe symbols) are dropped at this layer
        # so the renderer never has to decide what to do with them.
        center_partners = [
            r["partner"]
            for r in cur.execute(
                "SELECT DISTINCT partner FROM gene_partner WHERE gene = ?", (gene,)
            ).fetchall()
            if r["partner"] in universe
        ]

        # Optional 2-hop expansion — same in-universe filter applies.
        edges: list[tuple[str, str]] = [(gene, p) for p in center_partners]
        nodes_set = {gene} | set(center_partners)
        if hops >= 2:
            for p in list(center_partners):
                for r in cur.execute(
                    "SELECT DISTINCT partner FROM gene_partner WHERE gene = ?", (p,)
                ).fetchall():
                    if r["partner"] not in universe:
                        continue
                    edges.append((p, r["partner"]))
                    nodes_set.add(r["partner"])

        # Per-node partner count for sizing the renderer's nodes.
        partner_count: dict[str, int] = {}
        for n in nodes_set:
            if n in universe:
                row = cur.execute(
                    "SELECT COUNT(DISTINCT partner) AS n FROM gene_partner WHERE gene = ?", (n,)
                ).fetchone()
                partner_count[n] = row["n"] if row else 0

        # Complexes for the center gene only — keep them as a sidebar list,
        # not in the graph (they're hyperedges, render poorly as nodes).
        center_complexes = [
            r["complex_name"]
            for r in cur.execute(
                "SELECT complex_name FROM gene_complex WHERE gene = ? ORDER BY complex_name",
                (gene,),
            ).fetchall()
        ]

    nodes_payload = []
    for n in sorted(nodes_set):
        ax = terms_by_gene.get(n, {})
        nodes_payload.append(
            {
                "id": n,
                "is_center": (n == gene),
                "in_universe": n in universe,
                "n_partners": partner_count.get(n, 0),
                "popularity": partner_pop.get(n, 0),
                "uniprot_band": up_band.get(n, "unknown"),
                "uniprot_chars": up_chars.get(n, 0),
                "primary_activity": primary_activity.get(n, ""),
                "primary_localization": primary_localization.get(n, ""),
                "primary_pathway": primary_pathway.get(n, ""),
                "molecular_activity": ax.get("molecular_activity", [])[:4],
                "localization": ax.get("localization", [])[:4],
                "pathway": ax.get("pathway", [])[:3],
                "complexes": complexes_by_gene.get(n, [])[:3],
            }
        )
    edges_payload = [{"source": s, "target": t} for s, t in edges]
    return {
        "center": gene,
        "hops": hops,
        "nodes": nodes_payload,
        "edges": edges_payload,
        "complexes": center_complexes,
        "n_nodes": len(nodes_payload),
        "n_edges": len(edges_payload),
    }
