#!/usr/bin/env python3
"""
Annotate a single gene (no viewer rebuild). For multi-gene + viewer, use run.py.

Usage:
    python scripts/annotate_gene.py CDCA3
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_env_file = Path(__file__).parent.parent / ".env"
if _env_file.exists():
    from dotenv import load_dotenv

    load_dotenv(_env_file)

import logging  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from scripts.run import annotate  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description="Annotate a single gene")
    parser.add_argument("gene", help="Gene symbol (e.g. CDCA3)")
    args = parser.parse_args()

    record = annotate(gene=args.gene.upper())

    print(f"\n{'=' * 50}")
    print(f"Gene:        {record.gene}")
    print(f"Discoveries: {len(record.timeline.discoveries)}")
    if record.narrative:
        print(f"Teleology:   {len(record.narrative.teleology)} steps")
    print(f"Total cost:  ${record.cost.get('total_usd', 0):.4f}")


if __name__ == "__main__":
    main()
