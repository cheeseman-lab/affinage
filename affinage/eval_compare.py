"""Reusable, deterministic, $0 comparison of a candidate annotation DB
against the V0 reference (production) DB.

Narrative text + stored corpus only — no LLM, no judge, no network. The
same code runs on the 100-gene cohort now and the full V2 genome DB later;
only ``candidate_db`` differs.

Four signals, all gene-intrinsic or text-only:
  - audit_flag_rate  — R1-R6 concordance flags over the candidate narratives,
    borrowing gene-intrinsic context (UniProt length, aliases) from the
    reference DB because variant DBs lack those tables.
  - refusal_rate     — fraction of narratives that are refusal placeholders.
  - discovery_recovery — of genes V0 refused, fraction the candidate answers.
  - catalog_fraction_v0 — mean pan-gene-catalog contamination of the V0 corpus
    (``catalog_fraction_mean`` function; key ``catalog_fraction_v0`` in compare()).
"""

from __future__ import annotations

import contextlib
import json
import sqlite3
from collections import Counter
from collections.abc import Iterator
from pathlib import Path

from .audit_detect import detect_flags
from .corpus_filter import (
    build_catalog_denylist,
    catalog_fraction,
    papers_from_db,
)

# "nsufficient" catches "Insufficient on-target evidence." — synthesize.py's
# canonical refusal string and the same selector build_cohort.py uses (so the
# cohort probes and these metrics stay consistent). NOTE: synthesize.py's other,
# rare refusal "Parse failed — see logs" is NOT matched here; it is too infrequent
# to move cohort statistics, and the audit-flag path catches refusals via R5's
# separate regex. Keep this substring aligned with build_cohort.py if it changes.
REFUSAL_MARK = "nsufficient"


@contextlib.contextmanager
def _ro(db: Path) -> Iterator[sqlite3.Connection]:
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        yield con
    finally:
        con.close()


def narratives_of(db: Path) -> dict[str, str]:
    """gene -> mechanistic_narrative text (NULL text dropped)."""
    with _ro(db) as con:
        rows = con.execute(
            "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative"
        ).fetchall()
    return {r["gene"]: r["mechanistic_narrative"] for r in rows if r["mechanistic_narrative"]}


def _is_refusal(text: str) -> bool:
    return REFUSAL_MARK in (text or "").lower()


def refusal_rate(db: Path, genes: set[str] | None = None) -> float:
    """Fraction of (optionally gene-filtered) narratives that are refusals."""
    narr = narratives_of(db)
    if genes is not None:
        narr = {g: t for g, t in narr.items() if g in genes}
    if not narr:
        return 0.0
    return sum(1 for t in narr.values() if _is_refusal(t)) / len(narr)


def discovery_recovery(candidate_db: Path, reference_db: Path) -> float:
    """Of genes whose V0 (reference) narrative is a refusal AND that are
    present in the candidate, the fraction whose candidate narrative is NOT
    a refusal. 0.0 if no such genes."""
    ref = narratives_of(reference_db)
    cand = narratives_of(candidate_db)
    refused = [g for g, t in ref.items() if _is_refusal(t) and g in cand]
    if not refused:
        return 0.0
    return sum(1 for g in refused if not _is_refusal(cand[g])) / len(refused)


def audit_flag_rate(candidate_db: Path, reference_db: Path) -> dict:
    """R1-R6 flag rate over the CANDIDATE narratives, using reference_db as
    context_db so gene-intrinsic context (UniProt length, aliases) is
    supplied even when the candidate variant DB lacks those tables."""
    rows = detect_flags(candidate_db, context_db=reference_db)
    n = len(narratives_of(candidate_db))
    by_subtype = dict(Counter(r["Subtype"] for r in rows))
    return {
        "n": n,
        "flagged": len(rows),
        "rate": len(rows) / n if n else 0.0,
        "by_subtype": by_subtype,
    }


def _load_denylist(reference_db: Path, denylist_cache: Path) -> set[str]:
    """Catalog PMID denylist: load from cache if present (schema
    {"pmids": [...]}), else build from the reference DB corpus."""
    if denylist_cache.exists():
        try:
            return set(json.loads(denylist_cache.read_text())["pmids"])
        except (json.JSONDecodeError, OSError, KeyError):
            pass
    try:
        return build_catalog_denylist(reference_db)
    except sqlite3.OperationalError:
        return set()


def catalog_fraction_mean(
    genes: list[str],
    reference_db: Path,
    denylist_cache: Path = Path(".cache/catalog_denylist.json"),
) -> float:
    """Mean catalog_fraction over `genes`, using corpus papers from the
    reference DB and the cached/derived catalog denylist. 0.0 if no genes."""
    if not genes:
        return 0.0
    denylist = _load_denylist(reference_db, denylist_cache)

    def _frac(g: str) -> float:
        try:
            return catalog_fraction(papers_from_db(g, reference_db), denylist)
        except sqlite3.OperationalError:
            return 0.0  # reference DB has no corpus table → safe no-op

    fracs = [_frac(g) for g in genes]
    return sum(fracs) / len(fracs)


def compare(
    candidate_db: Path,
    reference_db: Path,
    denylist_cache: Path = Path(".cache/catalog_denylist.json"),
) -> dict:
    """Full deterministic comparison dict for a candidate vs the V0 reference."""
    cand_genes = set(narratives_of(candidate_db))
    return {
        "candidate": str(candidate_db),
        "reference": str(reference_db),
        "n_genes": len(cand_genes),
        "audit_flags": audit_flag_rate(candidate_db, reference_db),
        "refusal_rate_candidate": refusal_rate(candidate_db),
        "refusal_rate_v0_same_genes": refusal_rate(reference_db, genes=cand_genes),
        "discovery_recovery": discovery_recovery(candidate_db, reference_db),
        "catalog_fraction_v0": catalog_fraction_mean(
            sorted(cand_genes), reference_db, denylist_cache=denylist_cache
        ),
    }
