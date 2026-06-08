"""Tests for the cohort (Layer-3) additions to scripts/make_paper_figs.py.

Uses the non-interactive matplotlib Agg backend; no genome figdata CSVs needed."""
# ruff: noqa: I001 — the Agg backend must be selected before make_paper_figs
# imports pyplot, so the import order here is deliberate.

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import scripts.make_paper_figs as mpf  # noqa: E402
from affinage.db import init_db  # noqa: E402


def _write_summary(d: Path, data: dict) -> None:
    d.mkdir(parents=True, exist_ok=True)
    (d / "summary.json").write_text(json.dumps(data))


def test_render_pairwise_writes_png(tmp_path):
    out = tmp_path / "fig_pairwise.png"
    mpf.render_pairwise({"n": 59, "counts": {"win": 48, "tie": 8, "loss": 3}}, out)
    assert out.exists() and out.stat().st_size > 0


def test_render_cohort_no_dbs_is_graceful(tmp_path, capsys):
    # empty results root → no bucket DBs → skip without raising
    mpf.render_cohort(tmp_path, results_root=tmp_path, cohort_dir=tmp_path / "cohort")
    assert "no bucket DBs found" in capsys.readouterr().out


def test_render_cohort_happy_path(tmp_path):
    results = tmp_path / "results"
    (results).mkdir()
    # winning db must exist for the bucket to be included
    win_db = results / "100_gene.db"
    init_db(win_db)
    cohort = results / "cohort"
    _write_summary(
        cohort / "faithfulness_abstract",
        {"judged_claims": 100, "counts": {"supported": 90}, "faithfulness_rate": 0.9},
    )
    _write_summary(
        cohort / "pairwise_abstract_vs_uniprot",
        {"n": 59, "counts": {"win": 48, "tie": 8, "loss": 3}},
    )

    mpf.render_cohort(tmp_path, results_root=results, cohort_dir=cohort)

    assert (cohort / "variant_judge.tex").exists()
    assert (cohort / "cohort_stats.json").exists()
    assert (tmp_path / "fig_pairwise.png").exists()
