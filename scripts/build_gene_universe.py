#!/usr/bin/env python3
"""One-time / periodic refresh of the HGNC protein-coding gene universe.

Usage:
    python scripts/build_gene_universe.py           # use cache if fresh
    python scripts/build_gene_universe.py --force   # force re-download
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

from affinage.genes import GENES_CACHE_PATH, get_protein_coding_genes  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build / refresh the HGNC protein-coding gene list"
    )
    parser.add_argument("--force", action="store_true", help="Re-download even if cache is fresh")
    args = parser.parse_args()

    genes = get_protein_coding_genes(force=args.force)

    print("\nHGNC protein-coding gene universe")
    print(f"  Genes : {len(genes):,}")
    print(f"  Cache : {GENES_CACHE_PATH}")
    print(f"  Sample: {', '.join(genes[:5])} ... {', '.join(genes[-5:])}")


if __name__ == "__main__":
    main()
