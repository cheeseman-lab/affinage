"""Audit-flag lookup from the `gene_audit_flag` DB table.

The deterministic post-pass concordance rules R1–R10 (defined in
`affinage/audit_rules.py`) are denormalized into the read-only
`gene_audit_flag` table by `scripts/detect_audit_flags.py`. The web
service reads that table once at module import (it changes only when
the DB is replaced) and exposes a per-gene lookup so each flagged
gene's page carries an explicit revision banner.

The CSV at `results/audit_flags.csv` is kept as a debug-friendly export
but is no longer the source of truth for the live service — that way
the deploy story is just "push the DB → everything works."

Tiers:
  IDENTITY   — narrative concerns the wrong gene (paralog/alias collision,
               alt product, or a corpus ungrounded in the target symbol)
  GROUNDING  — narrative makes an uncited/fabricated claim not in the corpus
  BEHAVIOR   — model-behavior fault (e.g. API refusal at a synthesis stage)
"""

from __future__ import annotations

import logging
import sqlite3
from typing import Optional, TypedDict

from affinage_web import db as _db

log = logging.getLogger(__name__)


class AuditFlag(TypedDict):
    tier: str
    label: str  # short human-readable, e.g. "Wrong gene"
    severity: str  # "high" | "medium" — drives styling
    verdict: str  # adjudicated tier label
    subtype: str  # e.g. "alias_collision", "cross_species_homonym"
    issue: str  # one-line diagnostic


_TIER_LABELS = {
    "IDENTITY": ("Wrong gene", "high"),
    "GROUNDING": ("Ungrounded claim", "medium"),
    "BEHAVIOR": ("Model behavior", "medium"),
}

_FLAGS: dict[str, AuditFlag] = {}


def _load() -> None:
    """Read all audit-flag rows from the DB. Silently no-op if the table
    isn't present yet (e.g. against an older DB that hasn't been
    re-projected by `detect_audit_flags.py`)."""
    global _FLAGS
    try:
        with _db.cursor() as cur:
            try:
                rows = cur.execute(
                    "SELECT gene, tier, verdict, subtype, issue FROM gene_audit_flag"
                ).fetchall()
            except sqlite3.OperationalError as e:
                # Table absent on older DB snapshots — leave _FLAGS empty.
                log.info("audit_flags: gene_audit_flag table not present (%s).", e)
                return
    except FileNotFoundError:
        log.info("audit_flags: DB not present; flag lookup disabled.")
        return

    n = 0
    for r in rows:
        tier = (r["tier"] or "").strip()
        if not tier:
            continue
        gene = (r["gene"] or "").strip().upper()
        if not gene:
            continue
        # Unknown tiers still render — fall back to the raw tier string so a
        # taxonomy change in the detector never silently drops a flag.
        label, severity = _TIER_LABELS.get(tier, (tier, "medium"))
        _FLAGS[gene] = {
            "tier": tier,
            "label": label,
            "severity": severity,
            "verdict": (r["verdict"] or "").strip(),
            "subtype": (r["subtype"] or "").strip(),
            "issue": (r["issue"] or "").strip(),
        }
        n += 1
    log.info("audit_flags: loaded %d flags from gene_audit_flag.", n)


_load()


def get_flag(gene: str) -> Optional[AuditFlag]:
    """Return the audit flag for `gene`, or None if not flagged."""
    return _FLAGS.get((gene or "").upper())


def total_flagged() -> int:
    return len(_FLAGS)


def by_tier() -> dict[str, int]:
    out: dict[str, int] = {}
    for f in _FLAGS.values():
        out[f["tier"]] = out.get(f["tier"], 0) + 1
    return out
