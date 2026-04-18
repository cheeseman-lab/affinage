#!/usr/bin/env python3
"""
Report token usage and cost for Affinage batch runs.

Usage:
    python scripts/batch_costs.py                          # latest batch run in results/
    python scripts/batch_costs.py --date 2026-04-17        # specific date
    python scripts/batch_costs.py --s1 msgbatch_... --s2 msgbatch_...  # explicit IDs
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

_env_file = Path(__file__).parent.parent / ".env"
if _env_file.exists():
    from dotenv import load_dotenv
    load_dotenv(_env_file)

sys.path.insert(0, str(Path(__file__).parent.parent))

import anthropic

# Batch pricing per MTok: (base_in, cache_write, cache_read, out)
PRICING = {
    "claude-sonnet-4-6": (1.50, 1.875, 0.15, 7.50),
    "claude-opus-4-6":   (7.50, 9.375, 0.75, 37.50),
    "claude-haiku-4-5":  (0.40, 0.500, 0.04,  2.00),
}

RESULTS_DIR = Path(__file__).parent.parent / "results"


def find_latest_batch_ids() -> tuple[str, str] | None:
    """Scan results/ for the most recent pair of batch IDs."""
    jsons = sorted(RESULTS_DIR.glob("*.json"), reverse=True)
    for f in jsons:
        try:
            data = json.loads(f.read_text())
            cost = data.get("cost", {})
            s1 = cost.get("stage1_batch_id", "")
            s2 = cost.get("stage2_batch_id", "")
            if s1 and s2:
                return s1, s2
        except Exception:
            continue
    return None


def find_batch_ids_by_date(date_prefix: str) -> tuple[str, str] | None:
    """Find batch IDs from results files matching a date prefix (e.g. '2026-04-17')."""
    for f in sorted(RESULTS_DIR.glob(f"*_{date_prefix}*.json"), reverse=True):
        try:
            data = json.loads(f.read_text())
            cost = data.get("cost", {})
            s1 = cost.get("stage1_batch_id", "")
            s2 = cost.get("stage2_batch_id", "")
            if s1 and s2:
                return s1, s2
        except Exception:
            continue
    return None


def get_batch_model(client: anthropic.Anthropic, batch_id: str) -> str:
    """Infer model from first succeeded result in a batch."""
    for item in client.messages.batches.results(batch_id):
        if item.result.type == "succeeded":
            return item.result.message.model
    return "unknown"


def report_batch(
    client: anthropic.Anthropic,
    batch_id: str,
    label: str,
    pricing_key: str | None = None,
) -> float:
    """Print per-gene usage table. Returns total cost."""
    if pricing_key is None:
        pricing_key = get_batch_model(client, batch_id)

    pricing = None
    for key, p in PRICING.items():
        if key in pricing_key:
            pricing = p
            break
    if pricing is None:
        print(f"  Warning: unknown model '{pricing_key}', defaulting to Sonnet pricing")
        pricing = PRICING["claude-sonnet-4-6"]

    base_in, cache_write, cache_read, out_price = pricing

    rows = []
    for item in client.messages.batches.results(batch_id):
        if item.result.type == "succeeded":
            u = item.result.message.usage
            i  = u.input_tokens or 0
            cw = getattr(u, "cache_creation_input_tokens", 0) or 0
            cr = getattr(u, "cache_read_input_tokens", 0) or 0
            o  = u.output_tokens or 0
            cost = (
                i  / 1e6 * base_in
                + cw / 1e6 * cache_write
                + cr / 1e6 * cache_read
                + o  / 1e6 * out_price
            )
            rows.append((item.custom_id, i, cw, cr, o, cost))
        else:
            rows.append((item.custom_id, 0, 0, 0, 0, 0.0))

    tot_in  = sum(r[1] for r in rows)
    tot_cw  = sum(r[2] for r in rows)
    tot_cr  = sum(r[3] for r in rows)
    tot_out = sum(r[4] for r in rows)
    total   = sum(r[5] for r in rows)

    # Only show cache columns if any non-zero values
    show_cache = tot_cw > 0 or tot_cr > 0

    print(f"\n{'─'*60}")
    print(f"  {label}  [{pricing_key}]")
    print(f"  Batch: {batch_id}")
    print(f"{'─'*60}")

    if show_cache:
        print(f"  {'Gene':<12} {'In':>8} {'CacheW':>8} {'CacheR':>8} {'Out':>8} {'Cost':>9}")
        for gene, i, cw, cr, o, c in sorted(rows):
            print(f"  {gene:<12} {i:>8,} {cw:>8,} {cr:>8,} {o:>8,} ${c:>8.4f}")
        print(f"  {'TOTAL':<12} {tot_in:>8,} {tot_cw:>8,} {tot_cr:>8,} {tot_out:>8,} ${total:>8.4f}")
    else:
        print(f"  {'Gene':<12} {'In tok':>8} {'Out tok':>8} {'Cost':>9}")
        for gene, i, cw, cr, o, c in sorted(rows):
            print(f"  {gene:<12} {i:>8,} {o:>8,} ${c:>8.4f}")
        print(f"  {'TOTAL':<12} {tot_in:>8,} {tot_out:>8,} ${total:>8.4f}")

    return total


def main():
    parser = argparse.ArgumentParser(description="Report Affinage batch run costs")
    parser.add_argument("--s1", help="Stage 1 batch ID")
    parser.add_argument("--s2", help="Stage 2 batch ID")
    parser.add_argument("--date", help="Date prefix to find batch IDs (e.g. 2026-04-17)")
    args = parser.parse_args()

    client = anthropic.Anthropic(api_key=os.environ.get("ANTHROPIC_API_KEY", ""))

    if args.s1 and args.s2:
        s1_id, s2_id = args.s1, args.s2
    elif args.date:
        ids = find_batch_ids_by_date(args.date)
        if not ids:
            print(f"No batch IDs found for date: {args.date}")
            sys.exit(1)
        s1_id, s2_id = ids
    else:
        ids = find_latest_batch_ids()
        if not ids:
            print("No batch IDs found in results/. Use --s1/--s2 to specify explicitly.")
            sys.exit(1)
        s1_id, s2_id = ids
        print("Using latest batch IDs from results/")

    c1 = report_batch(client, s1_id, "Stage 1 — Sonnet")
    c2 = report_batch(client, s2_id, "Stage 2 — Opus")

    n_genes = len([f for f in RESULTS_DIR.glob("*.json") if "viewer" not in f.name])
    print(f"\n{'═'*60}")
    print(f"  Stage 1:    ${c1:.4f}")
    print(f"  Stage 2:    ${c2:.4f}")
    print(f"  TOTAL:      ${c1+c2:.4f}")
    print(f"  Per gene:   ${(c1+c2)/max(1, n_genes):.4f}  (across {n_genes} genes in results/)")
    print(f"{'═'*60}")


if __name__ == "__main__":
    main()
