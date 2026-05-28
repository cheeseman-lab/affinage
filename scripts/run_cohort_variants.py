"""Run the cohort's new-spend variants into per-variant DBs (results/cohort/{name}.db).

V0 is NOT here — it is the existing production DB (results/affinage.db), read by
the comparison harness. This script only produces the three knockout variants.
Two corpus fetches are shared: .prep_v0 (precision off) and .prep_v2 (F1-F4 on).

Re-running a variant re-annotates every gene (INSERT OR REPLACE, no skip-if-done),
so an interrupted run re-spends on already-completed genes.

    python scripts/run_cohort_variants.py                       # all three variants
    python scripts/run_cohort_variants.py --variants v2_full    # one variant
    python scripts/run_cohort_variants.py --limit 2             # smoke test
"""

from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from affinage.annotate import mine_timeline
from affinage.batch import prefetch_all
from affinage.db import init_db, upsert_record
from affinage.eval_faithfulness import load_corpus
from affinage.schemas import GeneRecord
from affinage.synthesize import OPUS_MODEL, synthesize_narrative
from affinage.v0_prompts import STAGE1_V0, STAGE2_V0

# Stage 1 default model — matches mine_timeline's signature default "claude-sonnet-4-6"
SONNET = "claude-sonnet-4-6"
# Stage 2 default model — imported from synthesize so it stays in sync with the live pipeline
OPUS = OPUS_MODEL

PREP_V0 = Path("results/.prep_v0")
PREP_V2 = Path("results/.prep_v2")
OUT_DIR = Path("results/cohort")


@dataclass
class Variant:
    name: str
    prep_dir: Path
    s1_prompt: str | None  # None -> current module prompt
    s2_prompt: str | None


VARIANTS: dict[str, Variant] = {
    "k_retrieval": Variant("k_retrieval", PREP_V2, STAGE1_V0, STAGE2_V0),
    "k_prompt": Variant("k_prompt", PREP_V0, None, None),
    "v2_full": Variant("v2_full", PREP_V2, None, None),
}


def _read_cohort() -> list[str]:
    return [g.strip() for g in (OUT_DIR / "cohort.txt").read_text().splitlines() if g.strip()]


def _ensure_corpus(genes: list[str]) -> None:
    """Fetch both retrieval modes once (cached on disk; cheap to re-call)."""
    prefetch_all(genes, prep_dir=PREP_V0, use_precision=False)
    prefetch_all(genes, prep_dir=PREP_V2, use_precision=True)


def run_variant(v: Variant, genes: list[str], workers: int) -> dict:
    out_db = OUT_DIR / f"{v.name}.db"
    init_db(out_db)

    def _one(gene: str) -> bool:
        corpus = load_corpus(gene, prep_dir=v.prep_dir)
        if not corpus:
            return False
        timeline, c1, s1 = mine_timeline(gene, corpus, model=SONNET, system_prompt=v.s1_prompt)
        narrative, c2, s2 = synthesize_narrative(
            gene, timeline, model=OPUS, system_prompt=v.s2_prompt
        )
        total_usd = round(
            c1.get("sonnet_usd", 0.0) + c2.get("opus_usd", 0.0), 6
        )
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
                    "variant": v.name,
                },
                run_date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                stage1_raw=s1,
                stage2_raw=s2,
            ),
            out_db,
        )
        return True

    # Each variant writes to its OWN db, so the default workers=4 is safe under
    # SQLite's busy-wait given LLM calls are slow/staggered; much higher risks "database is locked".
    t0, ok, n_failed = time.time(), 0, 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(_one, g): g for g in genes}
        for fut in as_completed(futures):
            gene = futures[fut]
            try:
                ok += int(fut.result())
            except Exception as exc:  # one bad gene must not kill the variant
                n_failed += 1
                print(f"  [ERROR] {gene}: {exc}", flush=True)
    return {
        "variant": v.name,
        "db": str(out_db),
        "ok": ok,
        "failed": n_failed,
        "n": len(genes),
        "seconds": round(time.time() - t0),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", nargs="+", default=list(VARIANTS), choices=list(VARIANTS))
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    # Load ANTHROPIC_API_KEY from the repo-root .env (like run_batch.py) before the
    # first API call; the Anthropic client reads it from os.environ at call time.
    _env_file = Path(__file__).parent.parent / ".env"
    if _env_file.exists():
        from dotenv import load_dotenv

        load_dotenv(_env_file)
    if not os.environ.get("ANTHROPIC_API_KEY"):
        raise SystemExit("ANTHROPIC_API_KEY not set")

    genes = _read_cohort()
    if args.limit:
        genes = genes[: args.limit]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    _ensure_corpus(genes)
    for name in args.variants:
        print(f"\n=== variant {name} ===")
        print(run_variant(VARIANTS[name], genes, args.workers))


if __name__ == "__main__":
    main()
