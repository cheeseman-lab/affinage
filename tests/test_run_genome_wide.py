"""Tests for scripts/run_genome_wide.py — the --from-scratch de-novo guard.

--from-scratch archives the genome DB, so it must only run from chunk 1; pairing
it with --start-at>1 (a resume) must hard-error before any side effects. Run via
subprocess so we exercise the real CLI without importing its module-level paths."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "run_genome_wide.py"


def _run(args, tmp_path):
    genes = tmp_path / "g.txt"
    genes.write_text("ATR\nBRCA1\nTP53\n")
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--file", str(genes), *args],
        capture_output=True,
        text=True,
        cwd=str(REPO),
    )


def test_from_scratch_with_start_at_errors(tmp_path):
    # the guard fires before read_genes/write_chunks, so no results/ pollution
    r = _run(["--from-scratch", "--start-at", "3"], tmp_path)
    assert r.returncode != 0
    assert "must start at chunk 1" in (r.stdout + r.stderr)


def test_from_scratch_dry_run_announces_denovo(tmp_path):
    r = _run(["--from-scratch", "--dry-run"], tmp_path)
    assert r.returncode == 0
    out = r.stdout + r.stderr
    assert "from-scratch" in out
    assert "full re-annotation + prefetch refresh" in out
