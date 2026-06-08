"""Master orchestrator for the camera-ready 100-gene cohort, in three uniform
layers (see COHORT_RERUN_PLAN.md):

  Layer 1  ACQUIRE corpus → ANNOTATE (uniform S1→S2) → standard .db   [annotate]
  Layer 1b deterministic R1--R10 audit per bucket DB                  [audit]
  Layer 2  Prometheus(.db, prep_dir) — GPU, submitted via sbatch      [eval]
  Layer 3  make_paper_figs cohort aggregator over the manifest        [aggregate]

Every "run all the way" emits a standard-schema DB; Prometheus is a pure
function of (.db, prep_dir); the aggregator iterates the bucket manifest. The
only thing that varies between buckets is how the corpus is acquired.

ORDERING IS LOAD-BEARING: ``run_cohort --refresh-prefetch`` MUST run first — the
ablation variants read the SAME refreshed ``results/.prep`` and never re-fetch.
Skipping/failing prefetch silently runs the variants on a stale corpus.

The GPU eval is asynchronous (sbatch). The default phases run Layers 1, 1b and
submit Layer 2; run ``--phase aggregate`` once the GPU job has finished. Nothing
here auto-launches the expensive run without being invoked — use ``--dry-run`` to
print the exact command plan first.

    python scripts/run_cohort_paper.py --dry-run            # print the plan
    python scripts/run_cohort_paper.py                      # L1 + L1b + submit L2
    python scripts/run_cohort_paper.py --with-fulltext      # + the full-text bucket
    python scripts/run_cohort_paper.py --phase aggregate    # L3, after the GPU job
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import namedtuple
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
SBATCH = SCRIPTS / "eval_prometheus_all_a6000.sbatch"

WINNING_DB = "results/100_gene.db"
COHORT_TXT = "results/cohort/cohort.txt"

# Deterministic-direct variants kept for fig3's "Stage-1 is load-bearing" panel;
# they are NOT in the Prometheus manifest (no narrative quality to judge).
_DIRECT_VARIANTS = ["direct_o48", "direct_s46"]

PHASES = ("annotate", "audit", "eval", "aggregate")

Step = namedtuple("Step", "label phase argv")


def _py(script: str, *args: str) -> list[str]:
    return [sys.executable, str(SCRIPTS / script), *args]


def build_plan(
    *,
    with_fulltext: bool = False,
    skip_prefetch: bool = False,
    limit: int | None = None,
    workers: int = 4,
) -> list[Step]:
    """Return the ordered list of steps for the full cohort run.

    Pure (no side effects) so the plan can be inspected/tested before anything
    runs. ``run_plan`` filters by the selected phases and executes."""
    from affinage.bucket_manifest import ABLATION_VARIANTS, cohort_manifest

    lim = [] if limit is None else ["--limit", str(limit)]
    wrk = ["--workers", str(workers)]
    steps: list[Step] = []

    # ---- Layer 1: annotate → standard dbs --------------------------------
    # Winning combo FIRST — refreshes results/.prep through the alias filter.
    prefetch_flag = [] if skip_prefetch else ["--refresh-prefetch"]
    steps.append(
        Step(
            "winning (run_cohort, refreshes .prep)",
            "annotate",
            _py("run_cohort.py", *prefetch_flag, "--db", WINNING_DB, *wrk, *lim),
        )
    )
    # Ablation sweep — 9 judged variants + 2 direct (load-bearing panel),
    # explicitly excluding s46_o48 (== winning, already produced).
    variants = list(ABLATION_VARIANTS) + _DIRECT_VARIANTS
    steps.append(
        Step(
            "ablation sweep (9 variants + 2 direct)",
            "annotate",
            _py(
                "run_ablation.py", "--variants", *variants, *wrk, *(lim or ["--limit", "100"])
            ),
        )
    )
    # Memorization probes → winning DB's gene_memorization_probe.
    mem_limit = ["--limit", str(limit)] if limit is not None else ["--limit", "5"]
    steps.append(
        Step(
            "memorization probes",
            "annotate",
            _py(
                "run_memorization_probes.py",
                "--db",
                WINNING_DB,
                "--genes",
                COHORT_TXT,
                "--out",
                "results/memorization",
                *wrk,
                *mem_limit,
            ),
        )
    )
    if with_fulltext:
        steps.append(
            Step(
                "full-text run (standard fulltext.db)",
                "annotate",
                _py("run_fulltext_cohort.py", "--run-llm", *lim),
            )
        )

    # ---- Layer 1b: deterministic audit per bucket DB ---------------------
    manifest = cohort_manifest(with_fulltext=with_fulltext)
    for b in manifest:
        steps.append(
            Step(
                f"audit R1--R10 ({b.label})",
                "audit",
                _py(
                    "detect_audit_flags.py",
                    "--db",
                    str(b.db),
                    "--prep-dir",
                    str(b.prep_dir),
                    "--out",
                    f"results/audit/{b.label}.csv",
                ),
            )
        )

    # ---- Layer 2: Prometheus (GPU, async) --------------------------------
    steps.append(
        Step(
            "submit Prometheus eval (GPU sbatch)",
            "eval",
            ["sbatch", str(SBATCH), *lim],
        )
    )

    # ---- Layer 3: aggregate ----------------------------------------------
    steps.append(
        Step(
            "aggregate cohort (make_paper_figs --only cohort)",
            "aggregate",
            _py("make_paper_figs.py", "--only", "cohort"),
        )
    )
    return steps


def run_plan(plan: list[Step], phases: set[str], dry_run: bool) -> int:
    """Execute the steps whose phase is selected, in order. Returns an exit code
    (0 ok, non-zero on the first failing step)."""
    selected = [s for s in plan if s.phase in phases]
    print(
        f"=== run_cohort_paper: {len(selected)} step(s), phases={sorted(phases)}"
        f"{', DRY-RUN' if dry_run else ''} ===\n"
    )
    for i, s in enumerate(selected, 1):
        print(f"[{i}/{len(selected)}] ({s.phase}) {s.label}")
        print("    " + " ".join(s.argv))
        if dry_run:
            print()
            continue
        rc = subprocess.run(s.argv, cwd=str(REPO)).returncode
        if rc != 0:
            print(f"\n[FAILED] step '{s.label}' exited {rc} — stopping.", file=sys.stderr)
            return rc
        print()
    if not dry_run and "eval" in phases:
        print(
            "Prometheus submitted (GPU). After the job completes, run:\n"
            "    python scripts/run_cohort_paper.py --phase aggregate"
        )
    return 0


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--phase",
        nargs="+",
        choices=PHASES,
        default=["annotate", "audit", "eval"],
        help="which layers to run (default: annotate audit eval; run 'aggregate' "
        "after the GPU job finishes)",
    )
    ap.add_argument(
        "--with-fulltext",
        action="store_true",
        help="include the full-text bucket (expensive, slow) — default off",
    )
    ap.add_argument(
        "--skip-prefetch",
        action="store_true",
        help="reuse the already-clean corpus cache (run_cohort without "
        "--refresh-prefetch); ONLY safe if .prep was already refreshed",
    )
    ap.add_argument("--limit", type=int, default=None, help="cap genes per step (smoke test)")
    ap.add_argument(
        "--workers",
        type=int,
        default=4,
        help="annotation concurrency per pass, threaded into run_cohort/run_ablation/"
        "memorization (default 4; 8 is safe given sqlite3's 5s busy-timeout and the "
        "sub-second write windows amid ~50s API calls)",
    )
    ap.add_argument("--dry-run", action="store_true", help="print the command plan and exit")
    args = ap.parse_args()

    plan = build_plan(
        with_fulltext=args.with_fulltext,
        skip_prefetch=args.skip_prefetch,
        limit=args.limit,
        workers=args.workers,
    )
    rc = run_plan(plan, set(args.phase), args.dry_run)
    sys.exit(rc)


if __name__ == "__main__":
    main()
