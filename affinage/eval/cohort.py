"""Shared cohort-loading primitives for the Prometheus eval scripts.

Single source of truth for the refusal filter and deterministic sampling that
every eval entrypoint (faithfulness, faithfulness-genome, pairwise) applied with
its own copy. Scripts compose these; the per-eval SQL/gene-file logic stays in
the scripts.
"""

from __future__ import annotations

import random
import re
import sqlite3
from pathlib import Path

# An Affinage narrative that opens with one of these is a refusal / parse
# placeholder, not an annotation — excluded from every eval cohort.
REFUSAL_RE = re.compile(r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I)


def is_refusal(narrative: str) -> bool:
    """True if the narrative is a refusal/parse placeholder, not a real annotation."""
    return bool(REFUSAL_RE.match(narrative or ""))


def read_narratives(db_path: Path, min_len: int = 100) -> list[tuple[str, str]]:
    """All (gene, narrative) with length > min_len that are not refusals."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        rows = con.execute(
            "SELECT gene, mechanistic_narrative FROM gene_mechanistic_narrative "
            "WHERE length(mechanistic_narrative) > ?",
            (min_len,),
        ).fetchall()
    finally:
        con.close()
    return [(g, n) for (g, n) in rows if not is_refusal(n)]


def sample_cohort(cohort: list, limit: int | None, seed: int) -> list:
    """Deterministically sample `limit` items (seeded), or return all if limit is
    falsy or >= cohort size."""
    if limit and limit < len(cohort):
        random.seed(seed)
        return random.sample(cohort, limit)
    return cohort
