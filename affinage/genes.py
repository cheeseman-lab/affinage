"""Stable list of all human protein-coding genes, sourced from HGNC."""

from __future__ import annotations

import csv
import io
import json
import logging
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

logger = logging.getLogger(__name__)

HGNC_TSV_URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
)
GENES_CACHE_PATH = Path(".cache/hgnc_protein_coding_genes.json")
CACHE_TTL_DAYS = 30
LOCUS_TYPE = "gene with protein product"


def _download_hgnc_tsv() -> str:
    """Download and return the HGNC complete set TSV as a string."""
    logger.info(f"Downloading HGNC complete set from {HGNC_TSV_URL} ...")
    with urllib.request.urlopen(HGNC_TSV_URL, timeout=60) as resp:
        return resp.read().decode("utf-8")


def _parse_protein_coding(tsv_text: str) -> list[str]:
    """Parse HGNC TSV, return approved symbols for protein-coding genes only."""
    reader = csv.DictReader(io.StringIO(tsv_text), delimiter="\t")
    genes = []
    for row in reader:
        if row.get("locus_type", "").strip() == LOCUS_TYPE:
            symbol = row.get("symbol", "").strip()
            if symbol:
                genes.append(symbol)
    return sorted(genes)


def _cache_is_fresh() -> bool:
    if not GENES_CACHE_PATH.exists():
        return False
    data = json.loads(GENES_CACHE_PATH.read_text())
    fetched_at = datetime.fromisoformat(data.get("fetched_at", "2000-01-01"))
    if fetched_at.tzinfo is None:
        fetched_at = fetched_at.replace(tzinfo=timezone.utc)
    age_days = (datetime.now(timezone.utc) - fetched_at).days
    return age_days < CACHE_TTL_DAYS


def get_protein_coding_genes(force: bool = False) -> list[str]:
    """Return sorted list of approved HGNC symbols for human protein-coding genes.

    Uses a 30-day disk cache in .cache/hgnc_protein_coding_genes.json.
    Pass force=True to bypass the cache and re-download.
    """
    if not force and _cache_is_fresh():
        data = json.loads(GENES_CACHE_PATH.read_text())
        genes = data["genes"]
        logger.info(f"HGNC cache hit: {len(genes)} protein-coding genes")
        return genes

    tsv_text = _download_hgnc_tsv()
    genes = _parse_protein_coding(tsv_text)
    logger.info(f"HGNC download: {len(genes)} protein-coding genes")

    GENES_CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    GENES_CACHE_PATH.write_text(
        json.dumps(
            {
                "fetched_at": datetime.now(timezone.utc).isoformat(),
                "genes": genes,
            }
        )
    )
    return genes
