"""Writable store for community 'missed literature' submissions.

Separate from the read-only affinage.db. Lives on the Railway /data volume.
"""

from __future__ import annotations

import hashlib
import os
import sqlite3
from datetime import datetime, timedelta, timezone
from pathlib import Path

from affinage_web.doi import ResolvedDOI

_COLS = [
    "id",
    "gene",
    "submitter",
    "doi",
    "reason",
    "title",
    "citation",
    "year",
    "created_at",
    "hidden",
    "ip_hash",
]


class DuplicateError(Exception):
    pass


def db_path() -> Path:
    env = os.environ.get("AFFINAGE_SUBMISSIONS_DB_PATH")
    if env:
        return Path(env)
    main = os.environ.get("AFFINAGE_DB_PATH")
    if main:
        return Path(main).resolve().parent / "submissions.db"
    return Path("results/submissions.db").resolve()


def enabled() -> bool:
    return os.environ.get("AFFINAGE_SUBMISSIONS_ENABLED", "1") != "0"


def rate_per_hour() -> int:
    try:
        return int(os.environ.get("AFFINAGE_SUBMISSIONS_RATE_PER_HOUR", "5"))
    except ValueError:
        return 5


def global_per_hour() -> int:
    try:
        return int(os.environ.get("AFFINAGE_SUBMISSIONS_GLOBAL_PER_HOUR", "50"))
    except ValueError:
        return 50


def ip_hash(ip: str) -> str:
    salt = os.environ.get("AFFINAGE_SUBMISSIONS_SALT", "affinage")
    return hashlib.sha256(f"{salt}:{ip}".encode()).hexdigest()


def _conn(path: Path | None) -> sqlite3.Connection:
    p = path or db_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(p))
    conn.row_factory = sqlite3.Row
    return conn


def init_db(path: Path | None = None) -> None:
    with _conn(path) as conn:
        conn.execute(
            """CREATE TABLE IF NOT EXISTS missed_literature (
                 id INTEGER PRIMARY KEY,
                 gene TEXT NOT NULL, submitter TEXT NOT NULL, doi TEXT NOT NULL,
                 reason TEXT NOT NULL, title TEXT NOT NULL, citation TEXT NOT NULL,
                 year INTEGER, created_at TEXT NOT NULL,
                 hidden INTEGER NOT NULL DEFAULT 0, ip_hash TEXT)"""
        )
        conn.execute(
            "CREATE UNIQUE INDEX IF NOT EXISTS ux_gene_doi ON missed_literature(gene, doi)"
        )
        conn.commit()


def add(
    gene: str,
    submitter: str,
    reason: str,
    resolved: ResolvedDOI,
    ip_hash_val: str,
    *,
    path: Path | None = None,
) -> dict:
    init_db(path)
    now = datetime.now(timezone.utc).isoformat()
    with _conn(path) as conn:
        try:
            cur = conn.execute(
                """INSERT INTO missed_literature
                   (gene, submitter, doi, reason, title, citation, year,
                    created_at, hidden, ip_hash)
                   VALUES (?,?,?,?,?,?,?,?,0,?)""",
                (
                    gene,
                    submitter,
                    resolved.doi,
                    reason,
                    resolved.title,
                    resolved.citation,
                    resolved.year,
                    now,
                    ip_hash_val,
                ),
            )
            conn.commit()
        except sqlite3.IntegrityError:
            raise DuplicateError("That paper has already been submitted for this gene.")
        row = conn.execute(
            "SELECT * FROM missed_literature WHERE id=?", (cur.lastrowid,)
        ).fetchone()
        return dict(row)


def list_for_gene(gene: str, *, path: Path | None = None) -> list[dict]:
    init_db(path)
    with _conn(path) as conn:
        rows = conn.execute(
            "SELECT * FROM missed_literature WHERE gene=? AND hidden=0 ORDER BY id DESC", (gene,)
        ).fetchall()
        return [dict(r) for r in rows]


def recent_count(ip_hash_val: str, *, path: Path | None = None) -> int:
    init_db(path)
    cutoff = (datetime.now(timezone.utc) - timedelta(hours=1)).isoformat()
    with _conn(path) as conn:
        return conn.execute(
            "SELECT COUNT(*) FROM missed_literature WHERE ip_hash=? AND created_at>=?",
            (ip_hash_val, cutoff),
        ).fetchone()[0]


def recent_count_global(*, path: Path | None = None) -> int:
    init_db(path)
    cutoff = (datetime.now(timezone.utc) - timedelta(hours=1)).isoformat()
    with _conn(path) as conn:
        return conn.execute(
            "SELECT COUNT(*) FROM missed_literature WHERE created_at>=?", (cutoff,)
        ).fetchone()[0]


def hide(submission_id: int, *, path: Path | None = None) -> bool:
    with _conn(path) as conn:
        cur = conn.execute("UPDATE missed_literature SET hidden=1 WHERE id=?", (submission_id,))
        conn.commit()
        return cur.rowcount > 0
