"""Run a cohort of genes through the single production pipeline into a target DB.

Re-running re-annotates every gene (INSERT OR REPLACE, no skip-if-done),
so an interrupted run re-spends on already-completed genes.

    python scripts/run_cohort.py                               # all genes → results/100_gene.db
    python scripts/run_cohort.py --limit 5 --db results/smoke_5.db  # 5-gene smoke

Workers default to 4. SQLite's default busy-wait handles the concurrent writes
at this concurrency; much higher risks "database is locked" under fast LLM
responses.
"""

from __future__ import annotations

import argparse
import logging
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

from affinage.annotate import mine_timeline
from affinage.batch import PREP_DIR, prefetch_all
from affinage.db import init_db, upsert_record
from affinage.eval_faithfulness import load_corpus
from affinage.schemas import GeneRecord
from affinage.synthesize import OPUS_MODEL, synthesize_narrative

logger = logging.getLogger(__name__)

# Stage 1 default model — matches mine_timeline's signature default
SONNET = "claude-sonnet-4-6"
# Stage 2 default model — imported from synthesize so it stays in sync
OPUS = OPUS_MODEL

OUT_DIR = Path("results/cohort")
DEFAULT_DB = Path("results/100_gene.db")


def _read_cohort() -> list[str]:
    return [g.strip() for g in (OUT_DIR / "cohort.txt").read_text().splitlines() if g.strip()]


def run_pipeline(genes: list[str], db: Path, workers: int) -> dict:
    """Annotate *genes* with the production pipeline and upsert into *db*.

    Returns a summary dict with keys: db, ok, failed, n, seconds.
    """
    init_db(db)

    # Load the alias-collision map once: ambiguous aliases (e.g. MCT4, shared with
    # SLC16A3) are kept out of the generation prompt so the model is never told a
    # wrong-gene token "refers to the same gene". {} if HGNC absent → no filtering.
    from affinage.alias_filter import unambiguous_aliases
    from affinage.corpus_filter import load_alias_owners

    _alias_owners = load_alias_owners()

    def _one(gene: str) -> bool:
        corpus = load_corpus(gene, prep_dir=PREP_DIR)
        if not corpus:
            return False
        prep_path = PREP_DIR / f"{gene}.json"
        aliases: list[str] = []
        if prep_path.exists():
            import json as _json_inner

            _prep = _json_inner.loads(prep_path.read_text())
            hgnc = _prep.get("prefetch_data", {}).get("hgnc", {})
            raw_aliases = hgnc.get("alias_symbol", []) + hgnc.get("prev_symbol", [])
            aliases = unambiguous_aliases(gene, raw_aliases, _alias_owners)
        timeline, c1, s1 = mine_timeline(
            gene, corpus, model=SONNET, system_prompt=None, aliases=aliases or None
        )
        # Stage-1 zero-discovery retry: a single Sonnet sample may miss a on-target
        # paper in a noisy corpus. If we got nothing from a non-empty corpus, resample
        # once. (Universal — applies to any gene; mirrors retry_zero_discoveries in
        # affinage/batch.py for the batch pipeline.)
        if not timeline.discoveries and corpus.strip():
            logger.info(f"{gene}: 0 discoveries on first Stage-1 sample; retrying once")
            t2, c1b, s1b = mine_timeline(
                gene, corpus, model=SONNET, system_prompt=None, aliases=aliases or None
            )
            if t2.discoveries:
                timeline, s1 = t2, s1b
            for k in ("sonnet_input_tokens", "sonnet_output_tokens"):
                c1[k] = c1.get(k, 0) + c1b.get(k, 0)
            c1["sonnet_usd"] = round(c1.get("sonnet_usd", 0.0) + c1b.get("sonnet_usd", 0.0), 4)
            c1["sonnet_elapsed_seconds"] = round(
                c1.get("sonnet_elapsed_seconds", 0.0) + c1b.get("sonnet_elapsed_seconds", 0.0), 1
            )
            c1["stage1_retried"] = True
        narrative, c2, s2 = synthesize_narrative(gene, timeline, model=OPUS, system_prompt=None)
        total_usd = round(c1.get("sonnet_usd", 0.0) + c2.get("opus_usd", 0.0), 6)
        upsert_record(
            GeneRecord(
                gene=gene,
                timeline=timeline,
                narrative=narrative,
                # viewer bundle is comparison-irrelevant and never seen by the LLM — omit it
                prefetch_data={},
                corpus_meta=[],
                cost={
                    "stage1": c1,
                    "stage2": c2,
                    "total_usd": total_usd,
                },
                run_date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                stage1_raw=s1,
                stage2_raw=s2,
            ),
            db,
        )
        return True

    t0, ok, n_failed = time.time(), 0, 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(_one, g): g for g in genes}
        for fut in as_completed(futures):
            gene = futures[fut]
            try:
                ok += int(fut.result())
            except Exception as exc:  # one bad gene must not kill the run
                n_failed += 1
                print(f"  [ERROR] {gene}: {exc}", flush=True)
    return {
        "db": str(db),
        "ok": ok,
        "failed": n_failed,
        "n": len(genes),
        "seconds": round(time.time() - t0),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument(
        "--refresh-prefetch",
        action="store_true",
        help="Re-fetch every gene's corpus through the current precision/alias filter, "
        "overwriting the on-disk cache. Required to pick up alias-filter fixes; the "
        "default reuses the cached corpus.",
    )
    args = ap.parse_args()

    # Load ANTHROPIC_API_KEY from the repo-root .env before the first API call.
    _env_file = Path(__file__).parent.parent / ".env"
    if _env_file.exists():
        from dotenv import load_dotenv

        load_dotenv(_env_file)
    if not os.environ.get("ANTHROPIC_API_KEY"):
        raise SystemExit("ANTHROPIC_API_KEY not set")

    genes = _read_cohort()
    if args.limit:
        genes = genes[: args.limit]
    prefetch_all(genes, refresh=args.refresh_prefetch)
    print(run_pipeline(genes, args.db, args.workers))


if __name__ == "__main__":
    main()
