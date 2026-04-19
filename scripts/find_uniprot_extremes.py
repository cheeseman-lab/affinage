#!/usr/bin/env python3
"""One-time script: find human genes with longest and shortest UniProt function text.

Bulk-fetches UniProt Swiss-Prot human entries (reviewed:true), ranks by
cc_function text length, picks top N and bottom N excluding genes already
in a provided baseline list.

Saves the merged gene list to genes/benchmark_40.txt.

Usage:
    python scripts/find_uniprot_extremes.py
    python scripts/find_uniprot_extremes.py --top 11 --bottom 11
    python scripts/find_uniprot_extremes.py --top 11 --bottom 11 --baseline genes/current_18.txt
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import urllib.parse
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).parent.parent))

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"

CURRENT_18 = [
    "C18ORF21", "CBX1", "CDC20", "CDCA3", "CENPT", "CKAP2L",
    "ECT2", "EIF1", "GPATCH8", "HJURP", "KCTD10", "MARS1",
    "PML", "PRR12", "RHOA", "TRIM11", "TRIP12", "UBE2M",
]


def fetch_uniprot_functions() -> dict[str, int]:
    """Bulk-fetch all UniProt Swiss-Prot human entries via streaming endpoint.

    Returns {gene_symbol: fn_text_length}.
    """
    params = {
        "query": "organism_id:9606 AND reviewed:true",
        "fields": "gene_names,cc_function",
        "format": "tsv",
        "compressed": "false",
    }
    url = f"{UNIPROT_STREAM}?{urllib.parse.urlencode(params)}"
    logger.info(f"Streaming UniProt Swiss-Prot human entries...")

    session = requests.Session()
    session.headers.update({"User-Agent": "affinage/0.1"})

    resp = session.get(url, timeout=180, stream=True)
    resp.raise_for_status()

    gene_fn_len: dict[str, int] = {}
    gene_idx = 0
    fn_idx = 1
    header_parsed = False

    for raw_line in resp.iter_lines(decode_unicode=True):
        if not raw_line:
            continue
        cols = raw_line.split("\t")
        if not header_parsed:
            header = [h.lower() for h in cols]
            gene_idx = next((i for i, h in enumerate(header) if "gene" in h), 0)
            fn_idx = next((i for i, h in enumerate(header) if "function" in h), 1)
            header_parsed = True
            continue
        if len(cols) <= max(gene_idx, fn_idx):
            continue
        raw_genes = cols[gene_idx].strip()
        fn_text = cols[fn_idx].strip()
        primary = raw_genes.split()[0].upper() if raw_genes else ""
        if primary:
            existing = gene_fn_len.get(primary, -1)
            gene_fn_len[primary] = max(existing, len(fn_text))

    logger.info(f"UniProt stream complete: {len(gene_fn_len)} unique gene symbols")
    return gene_fn_len


def main() -> None:
    parser = argparse.ArgumentParser(description="Find UniProt annotation extremes")
    parser.add_argument("--top", type=int, default=11, help="Number of well-annotated genes")
    parser.add_argument("--bottom", type=int, default=11, help="Number of poorly-annotated genes")
    parser.add_argument(
        "--baseline",
        default=None,
        help="Path to baseline gene list to exclude (default: built-in 18 genes)",
    )
    parser.add_argument(
        "--output", default="genes/benchmark_40.txt",
        help="Output path for the merged gene list",
    )
    args = parser.parse_args()

    # Load baseline
    if args.baseline:
        baseline = [
            l.strip().upper()
            for l in Path(args.baseline).read_text().splitlines()
            if l.strip() and not l.startswith("#")
        ]
    else:
        baseline = CURRENT_18
    baseline_set = set(baseline)
    logger.info(f"Baseline: {len(baseline)} genes to exclude")

    # Load HGNC universe
    from affinage.genes import get_protein_coding_genes
    hgnc_genes = set(get_protein_coding_genes())
    logger.info(f"HGNC universe: {len(hgnc_genes)} protein-coding genes")

    # Fetch UniProt function lengths
    logger.info("Fetching UniProt Swiss-Prot human function text (this takes ~1–2 min)...")
    fn_lens = fetch_uniprot_functions()

    # Restrict to HGNC protein-coding, exclude baseline
    candidates = {
        g: l for g, l in fn_lens.items()
        if g in hgnc_genes and g not in baseline_set
    }
    logger.info(f"Candidates after filtering: {len(candidates)}")

    # Rank
    ranked = sorted(candidates.items(), key=lambda x: x[1])
    bottom = ranked[:args.bottom]
    top = ranked[-args.top:][::-1]  # longest first

    print(f"\n{'='*60}")
    print(f"TOP {args.top} (longest UniProt function text — well characterized):")
    for gene, length in top:
        print(f"  {gene:<12}  {length:>6} chars")

    print(f"\nBOTTOM {args.bottom} (shortest UniProt function text — poorly characterized):")
    for gene, length in bottom:
        print(f"  {gene:<12}  {length:>6} chars")

    # Assemble final 40-gene list
    top_genes = [g for g, _ in top]
    bottom_genes = [g for g, _ in bottom]
    final_genes = sorted(baseline) + sorted(top_genes) + sorted(bottom_genes)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        f.write("# Affinage benchmark gene list\n")
        f.write(f"# {len(baseline)} baseline + {args.top} well-characterized + {args.bottom} poorly-characterized\n")
        f.write("#\n")
        f.write("# --- baseline (existing 18) ---\n")
        for g in sorted(baseline):
            f.write(f"{g}\n")
        f.write("#\n")
        f.write(f"# --- top {args.top} UniProt function length ---\n")
        for g, l in top:
            f.write(f"{g}  # {l} chars\n")
        f.write("#\n")
        f.write(f"# --- bottom {args.bottom} UniProt function length ---\n")
        for g, l in bottom:
            f.write(f"{g}  # {l} chars\n")

    print(f"\nSaved {len(final_genes)} genes → {out_path}")
    print(f"{'='*60}\n")

    # Also save a clean JSON summary for programmatic use
    json_path = out_path.with_suffix(".json")
    json_path.write_text(json.dumps({
        "baseline": sorted(baseline),
        "well_characterized": [{"gene": g, "uniprot_fn_chars": l} for g, l in top],
        "poorly_characterized": [{"gene": g, "uniprot_fn_chars": l} for g, l in bottom],
        "all_genes": final_genes,
    }, indent=2))
    print(f"JSON summary → {json_path}")


if __name__ == "__main__":
    main()
