"""Read-only SQLite helpers over the Affinage DB.

The production Affinage pipeline owns `results/affinage.db`. This module
opens that file in `mode=ro` so the web service can never accidentally
mutate it. For local development against a snapshot, set
`AFFINAGE_DB_PATH=/.../results/.snapshot_for_web.db`.

The DB has both:
  - a denormalized blob table `genes` (timeline_json, narrative_json, ...)
    which we use for full-record reads and to mirror Affinage's `get_record()`
    JSON shape, and
  - normalized projection tables (`gene_open_model`, `gene_uniprot`,
    `gene_corpus_paper`, `gene_discovery`, `gene_round2`) which are far
    cheaper to query for search/listing endpoints.

Both come from the same source-of-truth pipeline, so they should agree.
"""

from __future__ import annotations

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
            f"Affinage DB not found at {path}. "
            f"Set AFFINAGE_DB_PATH to a valid SQLite file."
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


def healthcheck() -> dict[str, Any]:
    """Verify DB connectivity. Returns counts; raises on failure."""
    with cursor() as cur:
        n_genes = cur.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
        n_open = cur.execute("SELECT COUNT(*) FROM gene_open_model").fetchone()[0]
    return {"genes": n_genes, "gene_open_model": n_open, "db_path": str(_db_path())}


# ---------------------------------------------------------------------------
# Full-record read (mirrors affinage/db.py:get_record)
# ---------------------------------------------------------------------------


def get_full_record(gene: str) -> Optional[dict[str, Any]]:
    """Return the full GeneRecord dict (timeline + narrative + prefetch + corpus + cost).

    Mirrors the JSON shape of `affinage.db.get_record(...).model_dump()`.
    """
    gene = gene.upper()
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
    }


# ---------------------------------------------------------------------------
# Slim projections (use the normalized tables for speed)
# ---------------------------------------------------------------------------


def get_open_model(gene: str) -> Optional[str]:
    gene = gene.upper()
    with cursor() as cur:
        row = cur.execute(
            "SELECT open_model FROM gene_open_model WHERE gene = ?", (gene,)
        ).fetchone()
    return row["open_model"] if row else None


def get_uniprot(gene: str) -> Optional[dict[str, Any]]:
    gene = gene.upper()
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
    gene = gene.upper()
    limit = max(1, min(int(limit), 100))
    with cursor() as cur:
        rows = cur.execute(
            "SELECT idx, year, finding, method, journal, confidence, "
            "confidence_rationale, is_preprint "
            "FROM gene_discovery WHERE gene = ? "
            "ORDER BY idx ASC LIMIT ?",
            (gene, limit),
        ).fetchall()
    return [dict(r) for r in rows]


def get_corpus(gene: str, limit: int = 50) -> list[dict[str, Any]]:
    gene = gene.upper()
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
    """LIKE search over `gene_open_model.open_model` and `gene_uniprot.full_name`.

    Returns at most `limit` rows, each a dict with gene, open_model_snippet,
    full_name. Uses two SELECTs unioned via Python so we can rank: name
    matches first, then open_model matches.
    """
    query = (query or "").strip()
    if not query:
        return []
    limit = max(1, min(int(limit), 100))
    like = f"%{query}%"
    seen: set[str] = set()
    out: list[dict[str, Any]] = []

    with cursor() as cur:
        # Pass 1: prefer matches in UniProt full_name (more specific signal).
        rows = cur.execute(
            "SELECT u.gene AS gene, u.full_name AS full_name, "
            "       om.open_model AS open_model "
            "FROM gene_uniprot u "
            "LEFT JOIN gene_open_model om ON om.gene = u.gene "
            "WHERE u.full_name LIKE ? COLLATE NOCASE "
            "ORDER BY u.gene LIMIT ?",
            (like, limit),
        ).fetchall()
        for r in rows:
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            out.append(_search_hit(r["gene"], r["full_name"], r["open_model"], query))
        if len(out) >= limit:
            return out[:limit]

        # Pass 2: matches in the open_model narrative.
        remaining = limit - len(out)
        rows = cur.execute(
            "SELECT om.gene AS gene, om.open_model AS open_model, "
            "       u.full_name AS full_name "
            "FROM gene_open_model om "
            "LEFT JOIN gene_uniprot u ON u.gene = om.gene "
            "WHERE om.open_model LIKE ? COLLATE NOCASE "
            "ORDER BY om.gene LIMIT ?",
            (like, remaining + len(seen)),
        ).fetchall()
        for r in rows:
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            out.append(_search_hit(r["gene"], r["full_name"], r["open_model"], query))
            if len(out) >= limit:
                break
    return out[:limit]


def _search_hit(gene: str, full_name: Optional[str], open_model: Optional[str],
                query: str) -> dict[str, Any]:
    snippet = ""
    if open_model:
        text = open_model
        idx = text.lower().find(query.lower())
        if idx >= 0:
            start = max(0, idx - 60)
            end = min(len(text), idx + len(query) + 120)
            snippet = ("..." if start > 0 else "") + text[start:end] + (
                "..." if end < len(text) else ""
            )
        else:
            snippet = text[:200] + ("..." if len(text) > 200 else "")
    return {
        "gene": gene,
        "full_name": full_name or "",
        "snippet": snippet,
    }


def list_round2_genes(rule: Optional[str] = None,
                      limit: int = 100) -> list[dict[str, Any]]:
    """List genes in `gene_round2`, optionally filtered to a rule (R1/R2/R3)."""
    limit = max(1, min(int(limit), 1000))
    with cursor() as cur:
        if rule:
            rule_like = f"%{rule}%"
            rows = cur.execute(
                "SELECT gene, triggered_at, rules_fired, n_disc_v1, n_disc_v2, "
                "corpus_v1_size, corpus_v2_size, corpus_v2_new, cost_usd, note "
                "FROM gene_round2 WHERE rules_fired LIKE ? "
                "ORDER BY gene LIMIT ?",
                (rule_like, limit),
            ).fetchall()
        else:
            rows = cur.execute(
                "SELECT gene, triggered_at, rules_fired, n_disc_v1, n_disc_v2, "
                "corpus_v1_size, corpus_v2_size, corpus_v2_new, cost_usd, note "
                "FROM gene_round2 ORDER BY gene LIMIT ?",
                (limit,),
            ).fetchall()
    return [dict(r) for r in rows]
