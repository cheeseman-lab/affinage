"""Loads the deterministic audit flags written by
`scripts/detect_audit_flags.py` into `results/audit_flags.csv`.

The flags come from the post-pass concordance rules R4–R9
(`affinage/audit_rules.py`): regex- and SQL-based detectors that look
for paralog-drift openings, cross-species framing, alt-product
narratives, refusal-with-rich-UniProt, and narrative-corpus
disjointness. No LLM is invoked at any stage. Output is reproducible
from `results/affinage.db` plus the gene2pubmed cache.

Tiers:
  1_REWRITE          — narrative names a different gene (paralog or alias collision)
  2_RERUN            — refusal/parse failure where UniProt has substantive content
  3_ALT_PRODUCT      — narrative dominated by lncRNA/circRNA/antisense product
  5_MIXED            — narrative frames protein in a non-human organism

The web service reads the CSV once and exposes a per-gene lookup so
each flagged gene's page carries an explicit revision banner. We
treat this as honest disclosure: flagged narratives stay visible so
a reader can see what the model said, with the audit verdict made
explicit.
"""

from __future__ import annotations

import csv
import logging
import os
from pathlib import Path
from typing import Optional, TypedDict

log = logging.getLogger(__name__)

# Default path — the deterministic detector's output.
_REPO_ROOT = Path(__file__).resolve().parents[3]
_DEFAULT_PATH = _REPO_ROOT / "results" / "audit_flags.csv"
_AUDIT_PATH = Path(os.environ.get("AFFINAGE_AUDIT_FLAGS", _DEFAULT_PATH))


class AuditFlag(TypedDict):
    tier: str  # "1_REWRITE" | "2_RERUN" | "3_ALT_PRODUCT" | "4_ORTHOLOG_RECALL" | "5_MIXED"
    label: str  # short human-readable, e.g. "Wrong gene"
    severity: str  # "high" | "medium" — drives styling
    verdict: str  # operon's adjudicated category
    subtype: str  # e.g. "alias_collision", "cross_species_homonym"
    issue: str  # operon's prose explanation


_TIER_LABELS = {
    "1_REWRITE": ("Wrong gene", "high"),
    "2_RERUN": ("Refusal — re-run", "medium"),
    "3_ALT_PRODUCT": ("Alt product", "high"),
    "5_MIXED": ("Cross-species focus", "medium"),
}

_FLAGS: dict[str, AuditFlag] = {}


def _load() -> None:
    """Read the CSV once. Silently no-op if the file is absent (e.g. in
    minimal Docker images that don't ship the paper directory)."""
    global _FLAGS
    if not _AUDIT_PATH.exists():
        log.info("audit_flags: %s not present; flag lookup disabled.", _AUDIT_PATH)
        return
    n = 0
    with _AUDIT_PATH.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            gene = (row.get("Gene") or "").strip().upper()
            tier = (row.get("Tier") or "").strip()
            if not gene or tier not in _TIER_LABELS:
                continue
            label, severity = _TIER_LABELS[tier]
            _FLAGS[gene] = {
                "tier": tier,
                "label": label,
                "severity": severity,
                "verdict": (row.get("Verdict") or "").strip(),
                "subtype": (row.get("Subtype") or "").strip(),
                "issue": (row.get("Issue") or "").strip(),
            }
            n += 1
    log.info("audit_flags: loaded %d flags from %s", n, _AUDIT_PATH)


_load()


def get_flag(gene: str) -> Optional[AuditFlag]:
    """Return operon's audit flag for `gene`, or None if the gene was
    not flagged for action."""
    return _FLAGS.get((gene or "").upper())


def total_flagged() -> int:
    return len(_FLAGS)


def by_tier() -> dict[str, int]:
    out: dict[str, int] = {}
    for f in _FLAGS.values():
        out[f["tier"]] = out.get(f["tier"], 0) + 1
    return out
