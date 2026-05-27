"""Deterministic, LLM-free corpus precision layer.

Three responsibilities, all pure functions over the paper-dict shape:
  F1  drop pan-gene catalog papers (high gene fan-out)
  F2b drop cross-kingdom (plant/microbial) symbol collisions
  F4  rank survivors by gene-specificity, not raw citation count

gene2pubmed is deliberately absent here — precision is earned from the
corpus itself (fan-out), never borrowed from human curation.
"""

from __future__ import annotations

import re
import sqlite3
from pathlib import Path

from .db import DB_PATH

CATALOG_FANOUT_THRESHOLD = 50  # PMIDs in > this many gene corpora are pan-gene catalogs


def _ro(db_path: Path) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def load_fanout_map(db_path: Path = DB_PATH) -> dict[str, int]:
    """pmid -> number of distinct gene corpora it appears in."""
    with _ro(db_path) as con:
        return {
            r["pmid"]: r["n"]
            for r in con.execute(
                "SELECT pmid, COUNT(DISTINCT gene) AS n "
                "FROM gene_corpus_paper GROUP BY pmid"
            )
        }


def build_catalog_denylist(
    db_path: Path = DB_PATH, threshold: int = CATALOG_FANOUT_THRESHOLD
) -> set[str]:
    """PMIDs appearing in more than `threshold` distinct gene corpora."""
    with _ro(db_path) as con:
        return {
            r["pmid"]
            for r in con.execute(
                "SELECT pmid, COUNT(DISTINCT gene) AS n "
                "FROM gene_corpus_paper GROUP BY pmid HAVING n > ?",
                (threshold,),
            )
        }


# Plant / microbial collision markers. Deliberately NARROW: metazoan model
# organisms (yeast, fly, worm, fish, frog, mouse) are load-bearing ortholog
# sources and must NOT be filtered here. Only plant/cereal and storage-protein
# tokens, which are the observed cross-kingdom symbol collisions (e.g. GRID1's
# GluD1 alias pulling rice/wheat glutelin genes).
_NONHUMAN_COLLISION_RE = re.compile(
    r"\b("
    r"rice|wheat|maize|barley|sorghum|cereal|endosperm|glutelin|gliadin|"
    r"Arabidopsis|Oryza|Triticum|Zea\s+mays|Hordeum|"
    r"chloroplast|photosynth"
    r")\b",
    re.IGNORECASE,
)


def drop_nonhuman_collisions(papers: list[dict]) -> tuple[list[dict], list[dict]]:
    """Partition into (kept, dropped). Drops papers whose TITLE contains a
    plant/microbial collision marker. Conservative: title-only, no abstract,
    no metazoan organisms."""
    kept, dropped = [], []
    for p in papers:
        title = p.get("title", "") or ""
        (dropped if _NONHUMAN_COLLISION_RE.search(title) else kept).append(p)
    return kept, dropped


def drop_catalog_papers(
    papers: list[dict], denylist: set[str]
) -> tuple[list[dict], list[dict]]:
    """Partition into (kept, dropped). A paper is dropped iff it has a PMID
    in the denylist. Papers without a PMID are always kept."""
    kept, dropped = [], []
    for p in papers:
        pmid = p.get("pmid") or ""
        (dropped if pmid and pmid in denylist else kept).append(p)
    return kept, dropped
