"""Compute trigger sets for QC rules R1–R4 and report counts.

Reports how many genes each rule would fire on, broken down by whether they
have already been retried under R1, whether they currently ship with a
narrative, and pairwise overlaps. Writes a per-gene CSV
(`results/qc_triggers.csv`) so we can decide the cost / scope of an
actual retry pass before submitting any batches.

R3 requires the gene2pubmed PMID set per gene. Two paths:

  * Default: use whatever cached g2p PMID sets we already have (from R1
    retry preps in ``results/.prep_retry/`` and from this script's own
    cache in ``results/.g2p_pmids/``). R3 trigger is computed on that
    subset only and the report flags the missing-coverage gap.

  * ``--fetch-missing`` (free, throttled): runs NCBI esearch+elink for every
    canonical gene that lacks a cached g2p PMID set, populates
    ``results/.g2p_pmids/``, and then computes R3 over the full genome.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

# Load .env so NCBI_API_KEY etc are visible
_env = REPO / ".env"
if _env.exists():
    for line in _env.read_text().splitlines():
        if line.strip() and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            os.environ.setdefault(k.strip(), v.strip())

from affinage.db import DB_PATH  # noqa: E402
from affinage.pubmed import lookup_entrez_id, search_gene2pubmed  # noqa: E402
from affinage.qc_rules import (  # noqa: E402
    R3_MIN_G2P,
    R3_OVERLAP_FRAC,
    already_retried,
    canonical_genes,
    r2_trigger_set,
    r3_trigger_from_corpora,
    r4_trigger_set,
    title_corpus_pmids,
)

G2P_CACHE = REPO / "results" / ".g2p_pmids"
PREP_RETRY = REPO / "results" / ".prep_retry"
OUT_CSV = REPO / "results" / "qc_triggers.csv"
OUT_SUMMARY = REPO / "results" / "qc_triggers_summary.json"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("compute_qc_triggers")


# ---------------------------------------------------------------------------
# Cached gene2pubmed PMID sets
# ---------------------------------------------------------------------------


def load_g2p_cache() -> dict[str, set[str]]:
    """Load gene2pubmed PMID sets from both R1 retry preps and own cache."""
    out: dict[str, set[str]] = {}

    # 1) reuse R1 retry preps
    if PREP_RETRY.exists():
        for p in PREP_RETRY.glob("*.json"):
            try:
                d = json.loads(p.read_text())
            except Exception:
                continue
            cm = d.get("corpus_meta_v2") or []
            pmids = {str(x.get("pmid")) for x in cm if x.get("pmid")}
            # The retry prep excludes v1 PMIDs from v2, so the cached set is
            # only the *new* PMIDs. We need to add back the v1 PMIDs that
            # were excluded — but those came from the original [Title] search,
            # not gene2pubmed. So this cache is a *lower bound* on the true
            # g2p PMID set. For R3 trigger purposes we err on the safe side
            # by treating cache misses as "unknown" rather than "fired."
            if pmids:
                out[p.stem] = pmids

    # 2) own cache (full g2p sets for genes we explicitly fetched)
    if G2P_CACHE.exists():
        for p in G2P_CACHE.glob("*.json"):
            try:
                pmids = set(json.loads(p.read_text()))
            except Exception:
                continue
            out[p.stem] = pmids

    return out


def fetch_one_g2p(gene: str) -> tuple[str, set[str] | None]:
    """Fetch entrez_id + g2p PMID set for one gene; cache to disk."""
    cache = G2P_CACHE / f"{gene}.json"
    if cache.exists() and cache.stat().st_size > 0:
        try:
            return gene, set(json.loads(cache.read_text()))
        except Exception:
            pass
    eid = lookup_entrez_id(gene)
    if not eid:
        # cache the negative so we don't retry
        cache.write_text("[]")
        return gene, set()
    pmids = set(search_gene2pubmed(eid))
    cache.write_text(json.dumps(sorted(pmids)))
    return gene, pmids


def fetch_missing_g2p(genes: list[str], workers: int = 4) -> dict[str, set[str]]:
    G2P_CACHE.mkdir(parents=True, exist_ok=True)
    out: dict[str, set[str]] = {}
    if not genes:
        return out
    logger.info(f"Fetching gene2pubmed for {len(genes):,} missing genes (workers={workers})...")
    n_done = 0
    n_log = max(1, len(genes) // 50)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(fetch_one_g2p, g): g for g in genes}
        for fut in as_completed(futs):
            n_done += 1
            try:
                gene, pmids = fut.result()
                out[gene] = pmids
            except Exception as e:
                logger.warning(f"  {futs[fut]}: fetch failed — {e}")
            if n_done % n_log == 0:
                logger.info(f"  progress: {n_done:,}/{len(genes):,}")
    return out


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------


def report(
    db_path: Path,
    r2: set[str],
    r3: set[str],
    r4: set[str],
    r1_already: set[str],
    canonical: set[str],
    g2p_coverage: int,
) -> dict:
    import sqlite3

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    n_disc = {
        r["gene"]: r["n_discoveries"] for r in con.execute("SELECT gene, n_discoveries FROM genes")
    }
    has_narr = {
        r["gene"]
        for r in con.execute(
            "SELECT gene FROM gene_mechanistic_narrative WHERE length(mechanistic_narrative) > 100"
        )
    }
    con.close()

    def _profile(name: str, s: set[str]) -> dict:
        new = s - r1_already
        with_narr = sum(1 for g in new if g in has_narr)
        with_disc = sum(1 for g in new if n_disc.get(g, 0) > 0)
        return {
            "rule": name,
            "trigger_total": len(s),
            "already_retried_under_R1": len(s & r1_already),
            "new_retries_needed": len(new),
            "of_new_with_current_narrative": with_narr,
            "of_new_with_current_discoveries": with_disc,
        }

    union_new = (r2 | r3 | r4) - r1_already

    summary = {
        "canonical_genes": len(canonical),
        "g2p_coverage_genes": g2p_coverage,
        "g2p_coverage_pct": round(100 * g2p_coverage / len(canonical), 1),
        "rules": [
            _profile("R2_symmetric_alias", r2),
            _profile("R3_corpus_disjoint", r3),
            _profile("R4_schema_failure", r4),
        ],
        "pairwise_overlap": {
            "R2_and_R3": len(r2 & r3),
            "R2_and_R4": len(r2 & r4),
            "R3_and_R4": len(r3 & r4),
            "R2_R3_R4_union_new": len(union_new),
        },
        "thresholds": {
            "R3_overlap_frac_lt": R3_OVERLAP_FRAC,
            "R3_min_g2p_size": R3_MIN_G2P,
        },
    }

    # Per-gene CSV
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "gene",
                "in_R1_already",
                "in_R2",
                "in_R3",
                "in_R4",
                "current_n_discoveries",
                "current_has_narrative",
            ]
        )
        rows_to_write = sorted(r2 | r3 | r4 | r1_already)
        for g in rows_to_write:
            w.writerow(
                [
                    g,
                    int(g in r1_already),
                    int(g in r2),
                    int(g in r3),
                    int(g in r4),
                    n_disc.get(g, 0),
                    int(g in has_narr),
                ]
            )
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2))
    return summary


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DB_PATH)
    ap.add_argument(
        "--fetch-missing",
        action="store_true",
        help="Fetch gene2pubmed PMID sets for any canonical gene "
        "missing from the cache (free, throttled). Required "
        "for full-genome R3 trigger computation.",
    )
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    canonical = canonical_genes(args.db)
    r1_done = already_retried(args.db)
    logger.info(f"canonical={len(canonical):,}  R1_already_retried={len(r1_done):,}")

    # R2 — instant, HGNC alone
    r2 = r2_trigger_set(args.db)
    logger.info(f"R2 trigger set: {len(r2):,}")

    # R4 — instant
    r4 = r4_trigger_set(args.db)
    logger.info(f"R4 trigger set: {len(r4):,}")

    # R3 — needs g2p coverage
    g2p = load_g2p_cache()
    logger.info(f"g2p cache covers {len(g2p):,}/{len(canonical):,} genes")

    if args.fetch_missing:
        missing = sorted(canonical - set(g2p))
        if missing:
            new = fetch_missing_g2p(missing, workers=args.workers)
            g2p.update(new)
        else:
            logger.info("g2p cache already covers all canonical genes")

    title = title_corpus_pmids(args.db)
    r3 = r3_trigger_from_corpora(title, g2p)
    logger.info(f"R3 trigger set: {len(r3):,} (over {len(g2p):,} g2p-covered genes)")

    summary = report(args.db, r2, r3, r4, r1_done, canonical, len(g2p))

    print("\n=== QC TRIGGER SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print(f"\nPer-gene CSV: {OUT_CSV}")
    print(f"Summary JSON: {OUT_SUMMARY}")


if __name__ == "__main__":
    main()
