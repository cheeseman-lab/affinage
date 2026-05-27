"""Discrete, structural quality-control rules for the Affinage pipeline.

Each rule is a function that maps (database state, optional Stage 0 metadata)
to a set of gene symbols whose Stage 0 corpus must be replaced with the
gene2pubmed curated corpus and whose Stage 1+2 must be re-run.

All rules are deterministic and computable from inputs / structural failure
signals only — no LLM-derived quality grade may ever be a trigger.

Rule taxonomy:

  R1 — Zero-discovery + curated corpus exists
       Trigger: ``n_discoveries == 0`` AND ``gene2pubmed_pmids != ∅``

  R2 — Symmetric-alias preemptive corpus replacement
       Trigger: at least one HGNC alias of the gene is itself a current
       canonical HGNC symbol.

  R3 — Corpus-disjointness fallback
       Trigger: ``|title ∩ g2p| / |g2p| < 0.05`` AND ``|g2p| >= 5``.

The output-side concordance rules R4–R9 (paralog opener, alt-product, etc.)
live in `affinage/audit_rules.py` and run after Pass 2.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

from .db import DB_PATH

# R3 thresholds (kept here so they appear in code review and the paper)
R3_OVERLAP_FRAC = 0.05
R3_MIN_G2P = 5


def _ro(db_path: Path = DB_PATH) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def canonical_genes(db_path: Path = DB_PATH) -> set[str]:
    with _ro(db_path) as con:
        return {r["gene"] for r in con.execute("SELECT gene FROM genes")}


def already_retried(db_path: Path = DB_PATH) -> set[str]:
    """Genes that already went through R1 (gene2pubmed retry pass)."""
    with _ro(db_path) as con:
        return {r["gene"] for r in con.execute("SELECT gene FROM gene_retry")}


# ---------------------------------------------------------------------------
# R1 — already implemented; this returns the trigger set for documentation
# ---------------------------------------------------------------------------


def r1_trigger_set(db_path: Path = DB_PATH) -> set[str]:
    """Genes with ``n_discoveries == 0`` that have not yet been retried.

    The gene2pubmed-corpus-non-empty half of the trigger is checked at
    fetch time inside scripts/run_round2.py (NCBI elink call); this
    function returns only the structural half computable from the DB.
    """
    with _ro(db_path) as con:
        rows = con.execute(
            """
            SELECT g.gene FROM genes g
            LEFT JOIN gene_retry r ON g.gene = r.gene
            WHERE g.n_discoveries = 0 AND r.gene IS NULL
            """
        ).fetchall()
    return {r["gene"] for r in rows}


# ---------------------------------------------------------------------------
# R2 — symmetric-alias preemptive corpus replacement
# ---------------------------------------------------------------------------


def r2_trigger_set(db_path: Path = DB_PATH) -> set[str]:
    """Genes with at least one HGNC alias that is itself a canonical HGNC symbol.

    Computable from HGNC alone — no LLM, no PubMed call. Symmetric-alias
    contamination is the only failure mode we have evidence for that
    *cannot* be detected from Stage 1 output, so this rule is preemptive:
    the gene's [Title] corpus is replaced before any Stage 1 work happens.
    """
    canonical = canonical_genes(db_path)
    triggered: set[str] = set()
    with _ro(db_path) as con:
        for r in con.execute("SELECT gene, alias FROM gene_hgnc_alias"):
            g, a = r["gene"], r["alias"]
            if a and a != g and a in canonical:
                triggered.add(g)
    return triggered


# ---------------------------------------------------------------------------
# R3 — corpus-disjointness fallback
# ---------------------------------------------------------------------------


def title_corpus_pmids(db_path: Path = DB_PATH) -> dict[str, set[str]]:
    """Per-gene set of PMIDs from the [Title]-search corpus stored in DB."""
    out: dict[str, set[str]] = {}
    with _ro(db_path) as con:
        for r in con.execute("SELECT gene, pmid FROM gene_corpus_paper"):
            out.setdefault(r["gene"], set()).add(str(r["pmid"]))
    return out


def r3_trigger_from_corpora(
    title: dict[str, set[str]],
    g2p: dict[str, set[str]],
    overlap_frac: float = R3_OVERLAP_FRAC,
    min_g2p: int = R3_MIN_G2P,
) -> set[str]:
    """Apply R3 trigger to two corpus dicts.

    A gene fires R3 iff it has both a non-trivial g2p corpus (>= min_g2p
    PMIDs) AND its [Title] corpus shares strictly fewer than overlap_frac
    of the g2p corpus.

    Genes for which we have no g2p data are silently skipped — caller is
    responsible for ensuring g2p coverage where needed.
    """
    triggered: set[str] = set()
    for g, g2p_pmids in g2p.items():
        if len(g2p_pmids) < min_g2p:
            continue
        title_pmids = title.get(g, set())
        if not title_pmids:
            continue
        overlap = len(title_pmids & g2p_pmids) / len(g2p_pmids)
        if overlap < overlap_frac:
            triggered.add(g)
    return triggered


# ---------------------------------------------------------------------------
# F3 — gene2pubmed contamination tripwire (signal only; NEVER a corpus swap)
# ---------------------------------------------------------------------------


def contamination_signal(
    corpus_pmids: set[str],
    g2p_pmids: set[str],
    overlap_frac: float = R3_OVERLAP_FRAC,
    min_g2p: int = R3_MIN_G2P,
) -> dict:
    """Mirror of R3 as a *signal*, not a remediation trigger.

    gene2pubmed is human-curated; we use it only to detect that a [Title]
    corpus is suspiciously disjoint from what curators indexed. We never
    swap in, rank by, or filter to it. Returns {g2p_overlap, disjoint},
    where g2p_overlap is None when there is no usable signal (so callers
    aggregating overlap are not corrupted by a sentinel value).
    """
    g2p = {str(p) for p in g2p_pmids}
    corpus = {str(p) for p in corpus_pmids}
    # No usable signal: too few curated PMIDs, or an empty corpus to compare.
    # Mirror R3, which skips both cases rather than flagging them.
    if len(g2p) < min_g2p or not corpus:
        return {"g2p_overlap": None, "disjoint": False}
    overlap = len(corpus & g2p) / len(g2p)
    return {"g2p_overlap": overlap, "disjoint": overlap < overlap_frac}


# ---------------------------------------------------------------------------
# R4 — Stage 2 schema-validation failure
# ---------------------------------------------------------------------------


def r4_trigger_set(db_path: Path = DB_PATH) -> set[str]:
    """Genes whose Stage 2 narrative is the placeholder string written when
    Stage 2 schema validation failed. Currently the placeholder is a fixed
    short string written by affinage.synthesize / affinage.batch; we detect
    it heuristically as ``length(mechanistic_narrative) < 60`` for genes that
    DO have discoveries (so they should have produced a real narrative).
    """
    with _ro(db_path) as con:
        rows = con.execute(
            """
            SELECT g.gene FROM genes g
            JOIN gene_mechanistic_narrative o ON o.gene = g.gene
            WHERE g.n_discoveries > 0 AND length(o.mechanistic_narrative) < 60
            """
        ).fetchall()
    return {r["gene"] for r in rows}
