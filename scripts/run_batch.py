#!/usr/bin/env python3
"""
Default annotation entry point — uses Anthropic Message Batches API (50% cheaper).

Usage:
    python scripts/run_batch.py CDCA3 CKAP2L RHOA           # specific genes
    python scripts/run_batch.py                              # re-annotate all in results/
    python scripts/run_batch.py --file genes.txt              # from file
    python scripts/run_batch.py --poll-s1 BATCH_ID            # resume Stage 1 polling
    python scripts/run_batch.py --poll-s2 BATCH_ID --s1 S1_ID # resume Stage 2 polling
"""

from __future__ import annotations

import argparse
import logging
import sys
from datetime import datetime
from pathlib import Path

_env_file = Path(__file__).parent.parent / ".env"
if _env_file.exists():
    from dotenv import load_dotenv
    load_dotenv(_env_file)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from affinage.batch import (
    assemble_records,
    collect_stage1_results,
    collect_stage2_results,
    poll_batch,
    prefetch_all,
    retry_zero_discoveries,
    submit_stage1_batch,
    submit_stage2_batch,
)
from affinage.diff import RunDecision, compute_diff, copy_forward

RESULTS_DIR = Path(__file__).parent.parent / "results"


def discover_genes() -> list[str]:
    """Return sorted unique gene symbols from the database."""
    from affinage.db import get_all_records, init_db
    init_db()
    return [r.gene for r in get_all_records()]


def main():
    parser = argparse.ArgumentParser(description="Affinage — batch annotation (50% cheaper)")
    parser.add_argument("genes", nargs="*", help="Gene symbols")
    parser.add_argument("--file", "-f", help="File with one gene per line")
    parser.add_argument("--source", choices=["pubmed", "paperclip", "both"],
                        default="pubmed", help="Paper source (default: pubmed)")
    parser.add_argument("--poll-s1", help="Resume polling an existing Stage 1 batch")
    parser.add_argument("--poll-s2", help="Resume polling an existing Stage 2 batch")
    parser.add_argument("--s1", help="Stage 1 batch ID (for --poll-s2)")
    parser.add_argument(
        "--incremental", action="store_true",
        help="Skip genes with no new papers since last run; copy forward existing results",
    )
    args = parser.parse_args()

    # Collect genes
    genes: list[str] = []
    if args.genes:
        genes.extend(g.upper() for g in args.genes)
    if args.file:
        with open(args.file) as f:
            genes.extend(
                line.split("#")[0].strip().upper()
                for line in f
                if line.split("#")[0].strip()
            )

    # Resume modes
    if args.poll_s2:
        print(f"Resuming Stage 2 polling: {args.poll_s2}")
        poll_batch(args.poll_s2)
        if args.s1:
            s1_results = collect_stage1_results(args.s1)
            s2_results = collect_stage2_results(args.poll_s2, stage1_results=s1_results)
            from affinage.batch import PREP_DIR
            prep_paths = {g: PREP_DIR / f"{g}.json" for g in s1_results}
            records = assemble_records(s1_results, s2_results, prep_paths, args.s1, args.poll_s2)
            _save_records(records)
            _print_cost_summary(records)
            _rebuild_indexes()
        else:
            s2_results = collect_stage2_results(args.poll_s2)
            print(f"Stage 2 complete: {len(s2_results)} genes. Use --s1 to assemble records.")
        return

    if args.poll_s1:
        print(f"Resuming Stage 1 polling: {args.poll_s1}")
        poll_batch(args.poll_s1)
        s1_results = collect_stage1_results(args.poll_s1)
        from affinage.batch import PREP_DIR
        prep_paths = {g: PREP_DIR / f"{g}.json" for g in s1_results}
        print(f"Stage 1 complete: {len(s1_results)} genes. Submitting Stage 2...")
        s2_id = submit_stage2_batch(s1_results, prep_paths)
        print(f"Stage 2 batch: {s2_id}. Polling...")
        poll_batch(s2_id)
        s2_results = collect_stage2_results(s2_id, stage1_results=s1_results)
        records = assemble_records(s1_results, s2_results, prep_paths, args.poll_s1, s2_id)
        _save_records(records)
        _print_cost_summary(records)
        _rebuild_indexes()
        return

    if not genes:
        genes = discover_genes()
        if not genes:
            print("No genes specified and none found in results/.")
            print("Usage: python scripts/run_batch.py CDCA3 CKAP2L")
            sys.exit(1)
        print(f"Re-annotating {len(genes)} genes from results/")

    mode = "incremental" if args.incremental else "full"
    print(f"\nBatch annotating {len(genes)} genes [{mode}]: {', '.join(genes[:10])}{'...' if len(genes) > 10 else ''}")

    # Phase 1: Prefetch (all genes — needed to compute diff even for skipped genes)
    print(f"\n{'='*50}")
    print("Phase 1 — Prefetch")
    prep_paths = prefetch_all(genes, source=args.source)
    print(f"Prefetch complete: {len(prep_paths)}/{len(genes)} genes\n")

    # Incremental diff: decide which genes to run vs skip
    skipped_records = []
    genes_to_run = list(prep_paths.keys())

    if args.incremental:
        print(f"{'='*50}")
        print("Incremental diff — checking for new papers...")
        to_run = []
        for gene, prep_path in sorted(prep_paths.items()):
            import json as _json
            prep = _json.loads(prep_path.read_text())
            diff = compute_diff(gene, prep.get("corpus_meta", []))
            if diff.decision == RunDecision.SKIP:
                print(f"  SKIP  {gene}: {diff.reason}")
                skipped_records.append(copy_forward(diff.prior_record))
            else:
                print(f"  RUN   {gene}: {diff.reason}")
                to_run.append(gene)
        genes_to_run = to_run
        skipped_prep = {g: p for g, p in prep_paths.items() if g not in genes_to_run}
        prep_paths = {g: prep_paths[g] for g in genes_to_run}
        print(f"\nSkipping {len(skipped_records)} genes, running {len(genes_to_run)} genes\n")

        if not genes_to_run:
            print("All genes are up to date. Nothing to run.")
            _save_records(skipped_records)
            _build_viewer()
            return

    # Phase 2: Stage 1 batch
    print(f"{'='*50}")
    print("Phase 2 — Stage 1 batch (Sonnet)")
    s1_id = submit_stage1_batch(prep_paths)
    print(f"Stage 1 batch: {s1_id}")
    print("Polling (this may take minutes)...")
    poll_batch(s1_id)
    s1_results = collect_stage1_results(s1_id)
    disc_total = sum(len(t.discoveries) for t, _, _ in s1_results.values())
    print(f"Stage 1 complete: {len(s1_results)} genes, {disc_total} total discoveries")

    # Retry zero-discovery genes synchronously
    retry_zero_discoveries(s1_results, prep_paths)
    disc_total_after = sum(len(t.discoveries) for t, _, _ in s1_results.values())
    if disc_total_after > disc_total:
        print(f"After retry: {disc_total_after} total discoveries (+{disc_total_after - disc_total})")
    print()

    # Phase 3: Stage 2 batch
    print(f"{'='*50}")
    print("Phase 3 — Stage 2 batch (Opus)")
    s2_id = submit_stage2_batch(s1_results, prep_paths)
    print(f"Stage 2 batch: {s2_id}")
    print("Polling...")
    poll_batch(s2_id)
    s2_results = collect_stage2_results(s2_id, stage1_results=s1_results)
    print(f"Stage 2 complete: {len(s2_results)} genes\n")

    # Assemble new records + merge with skipped
    new_records = assemble_records(s1_results, s2_results, prep_paths, s1_id, s2_id)
    all_records_to_save = new_records + skipped_records
    _save_records(all_records_to_save)
    _print_cost_summary(new_records)  # cost only for genes that actually ran

    _rebuild_indexes()
    _build_viewer()


def _rebuild_indexes() -> None:
    """Materialize derived index tables from raw JSON columns. Idempotent."""
    try:
        import subprocess
        subprocess.run(
            [sys.executable, str(Path(__file__).parent / "rebuild_indexes.py")],
            check=True,
        )
    except Exception as e:
        print(f"WARN: rebuild_indexes failed: {e}")


def _build_viewer() -> None:
    print("Building viewer...")
    sys.path.insert(0, str(Path(__file__).parent))
    from build_viewer import build_html, load_records
    all_records = load_records()
    html = build_html(all_records)
    ts = datetime.now().strftime("%Y-%m-%dT%H%M%S")
    viewer_path = RESULTS_DIR / f"viewer_{ts}.html"
    viewer_path.write_text(html, encoding="utf-8")
    (RESULTS_DIR / "viewer.html").write_text(html, encoding="utf-8")
    print(f"Viewer: {viewer_path}")
    print(f"{'='*50}\n")


def _print_cost_summary(records: list) -> None:
    if not records:
        return
    s1_in = sum(r.cost.get("stage1", {}).get("input_tokens", 0) for r in records)
    s1_out = sum(r.cost.get("stage1", {}).get("output_tokens", 0) for r in records)
    s2_in = sum(r.cost.get("stage2", {}).get("input_tokens", 0) for r in records)
    s2_out = sum(r.cost.get("stage2", {}).get("output_tokens", 0) for r in records)
    s1_usd = sum(r.cost.get("stage1", {}).get("usd", 0.0) for r in records)
    s2_usd = sum(r.cost.get("stage2", {}).get("usd", 0.0) for r in records)
    total = s1_usd + s2_usd
    n = len(records)
    print(f"\n{'='*50}")
    print("Cost summary (batch rates, 50% of standard)")
    print(f"  Stage 1 (Sonnet): {s1_in:>9,} in / {s1_out:>6,} out → ${s1_usd:.4f}")
    print(f"  Stage 2 (Opus):   {s2_in:>9,} in / {s2_out:>6,} out → ${s2_usd:.4f}")
    print(f"  Total: ${total:.4f}  ({n} genes, ${total/n:.4f}/gene)")


def _save_records(records: list) -> None:
    from affinage.db import init_db, upsert_record
    RESULTS_DIR.mkdir(exist_ok=True)
    init_db()
    for record in records:
        upsert_record(record)
        disc = len(record.timeline.discoveries)
        telo = len(record.narrative.teleology) if record.narrative else 0
        print(f"  {record.gene}: {disc} disc, {telo} telo")
    print(f"Saved {len(records)} records")


if __name__ == "__main__":
    main()
