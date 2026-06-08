"""Deterministic, LLM-free corpus precision layer.

Three responsibilities, all pure functions over the paper-dict shape:
  - drop pan-gene catalog papers (high gene fan-out)
  - drop cross-kingdom (plant/microbial) symbol collisions
  - rank survivors by gene-specificity, not raw citation count

gene2pubmed is deliberately absent here — precision is earned from the
corpus itself (fan-out), never borrowed from human curation.
"""

from __future__ import annotations

import contextlib
import json
import re
import sqlite3
from collections.abc import Iterator
from pathlib import Path

from .alias_filter import build_alias_owners
from .db import DB_PATH

DENYLIST_CACHE = Path(".cache/catalog_denylist.json")
HGNC_COMPLETE_SET = Path(".cache/hgnc_complete_set.json")

CATALOG_FANOUT_THRESHOLD = 50  # PMIDs in > this many gene corpora are pan-gene catalogs


def load_alias_owners(hgnc_path: Path = HGNC_COMPLETE_SET) -> dict[str, set[str]]:
    """Build the alias-owners collision map from the cached HGNC complete set.

    Returns {} if the HGNC dump is absent, leaving the alias filter a safe no-op.
    """
    if not hgnc_path.exists():
        return {}
    try:
        docs = json.loads(hgnc_path.read_text()).get("docs", [])
    except (json.JSONDecodeError, OSError):
        return {}
    return build_alias_owners(docs)


@contextlib.contextmanager
def _ro(db_path: Path) -> Iterator[sqlite3.Connection]:
    """Read-only connection that is always closed (sqlite3's own context
    manager commits but does not close, leaking a handle per call)."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        yield con
    finally:
        con.close()


def load_fanout_map(db_path: Path = DB_PATH) -> dict[str, int]:
    """pmid -> number of distinct gene corpora it appears in."""
    with _ro(db_path) as con:
        return {
            r["pmid"]: r["n"]
            for r in con.execute(
                "SELECT pmid, COUNT(DISTINCT gene) AS n FROM gene_corpus_paper GROUP BY pmid"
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


# Plant / microbial collision markers. Deliberately NARROW and PRECISION-FIRST:
# only tokens with no mammalian-biology usage. Metazoan model organisms (yeast,
# fly, worm, fish, frog, mouse) are load-bearing ortholog sources and must NOT
# be filtered. Bare crop words (rice, wheat, maize, barley, cereal) are also
# EXCLUDED because they appear in mammalian contexts — "wheat germ agglutinin"
# (a Golgi/nuclear-pore marker), "rice bran extract", "cereal"/gluten in celiac
# papers — which we must not drop. We keep only botanical genus names and
# cereal storage-protein terms; the LLM Stage-1 cross-kingdom rule catches the
# rest (e.g. GRID1's GluD1 alias pulling rice glutelin papers — caught by
# "glutelin"/"endosperm", not by the bare word "rice").
_NONHUMAN_COLLISION_RE = re.compile(
    r"\b("
    r"glutelin|glutenin|gliadin|prolamin|endosperm|"
    r"Arabidopsis|Oryza|Triticum|Zea\s+mays|Hordeum|"
    r"chloroplast|photosynth\w*"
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


def drop_catalog_papers(papers: list[dict], denylist: set[str]) -> tuple[list[dict], list[dict]]:
    """Partition into (kept, dropped). A paper is dropped iff it has a PMID
    in the denylist. Papers without a PMID are always kept."""
    kept, dropped = [], []
    for p in papers:
        pmid = p.get("pmid") or ""
        (dropped if pmid and pmid in denylist else kept).append(p)
    return kept, dropped


# Title patterns that mark a paper as a pan-gene catalog even if its DB
# fan-out is low (e.g. a brand-new catalog not yet widely co-occurring).
_CATALOG_TITLE_RE = re.compile(
    r"\b("
    r"interactome|proteome-scale|proteome scale|"
    r"full-length cDNA|full length cDNA|"
    r"atlas of|reference map of|census of|"
    r"genome-wide (?:map|association)|"
    r"protein[-\s]protein interaction network|"
    r"phylogenetic-based propagation"
    r")\b",
    re.IGNORECASE,
)


def _fanout_tier(fanout: int, title: str) -> int:
    """0 = gene-specific, 1 = moderate, 2 = catalog-like. A catalog-pattern
    title forces tier >= 1 regardless of fan-out."""
    if fanout <= 5:
        tier = 0
    elif fanout <= 20:
        tier = 1
    else:
        tier = 2
    if _CATALOG_TITLE_RE.search(title or ""):
        tier = max(tier, 1)
    return tier


def specificity_rank(papers: list[dict], fanout: dict[str, int]) -> list[dict]:
    """Rank by gene-specificity, NOT raw citations:
    1. peer-reviewed before preprint
    2. ascending fan-out tier (gene-specific first; catalogs sink)
    3. citation count as the within-tier tiebreak
    """

    def key(p: dict):
        pmid = p.get("pmid") or ""
        fo = fanout.get(pmid, 1)
        return (
            0 if not p.get("is_preprint") else 1,
            _fanout_tier(fo, p.get("title", "")),
            -p.get("citation_count", 0),
        )

    return sorted(papers, key=key)


def catalog_fraction(papers: list[dict], denylist: set[str]) -> float:
    """Fraction of papers whose PMID is in the catalog denylist."""
    if not papers:
        return 0.0
    n = sum(1 for p in papers if (p.get("pmid") or "") in denylist)
    return n / len(papers)


def load_precision_inputs(db_path: Path = DB_PATH, denylist_cache: Path = DENYLIST_CACHE) -> dict:
    """Load the three inputs the precision layer needs, ONCE per run, so the
    per-gene fetch can pass them down. Any piece that can't be loaded degrades
    to an empty set/dict, leaving that filter a safe no-op.

    - canonical_universe: the alias-owners collision map (token -> claiming HGNC
      symbols) when the HGNC dump is present, else the bare set of canonical
      symbols from the DB. Either form is accepted by `safe_query_terms`; the map
      additionally catches alias-vs-alias collisions (e.g. MCT4 shared by SLC16A3
      and SLC16A4), which the bare set cannot.
    - denylist: cached catalog PMIDs; rebuilt from the DB if the cache is absent
    - fanout: pmid -> gene-corpus count (for specificity ranking)
    """
    canonical: set[str] | dict[str, set[str]] = set()
    denylist: set[str] = set()
    fanout: dict[str, int] = {}
    canonical = load_alias_owners()  # full collision map from HGNC, or {} if absent
    if not canonical:
        try:
            with _ro(db_path) as con:
                canonical = {r["gene"] for r in con.execute("SELECT gene FROM genes")}
        except sqlite3.OperationalError:
            canonical = set()
    if denylist_cache.exists():
        try:
            denylist = set(json.loads(denylist_cache.read_text())["pmids"])
        except (json.JSONDecodeError, OSError, KeyError):
            denylist = set()
    if not denylist:
        try:
            denylist = build_catalog_denylist(db_path)
        except sqlite3.OperationalError:
            pass
    try:
        fanout = load_fanout_map(db_path)
    except sqlite3.OperationalError:
        pass
    return {"canonical_universe": canonical, "denylist": denylist, "fanout": fanout}


def papers_from_db(gene: str, db_path: Path = DB_PATH) -> list[dict]:
    """Reconstruct paper dicts for a gene from the stored corpus (no network,
    no abstracts — titles/citations/preprint flag are enough for inspection)."""
    with _ro(db_path) as con:
        rows = con.execute(
            "SELECT pmid, title, journal, year, citations, is_preprint "
            "FROM gene_corpus_paper WHERE gene = ? "
            "ORDER BY citations DESC, pmid",  # deterministic order → stable specificity_rank ties
            (gene.upper(),),
        ).fetchall()
    return [
        {
            "pmid": r["pmid"],
            "title": r["title"] or "",
            "source": r["journal"] or "",
            "date": str(r["year"] or ""),
            "citation_count": r["citations"] or 0,
            "is_preprint": bool(r["is_preprint"]),
        }
        for r in rows
    ]
