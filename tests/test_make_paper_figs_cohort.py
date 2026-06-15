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


def test_render_evaluation_megapanel_writes_png(tmp_path):
    faith = {"counts": {"supported": 374, "unsupported": 11, "contradicted": 0}}
    pair = {"n": 59, "counts": {"win": 53, "tie": 4, "loss": 2}}
    mem = {
        "empty_refused": 5,
        "empty_total": 5,
        "wrong_total": 5,
        "wrong_no_memorization": 5,
        "wrong_grounded": 1,
        "wrong_refused": 4,
        "wrong_memorized": 0,
        "mean_grounded_fraction": 1.0,
    }
    rows = [
        {"label": "winning", "supp_pct": 97.1, "vs_up": "53/4/2"},
        {"label": "s46_o45", "supp_pct": 96.7, "vs_up": "55/7/6"},
    ]
    out = tmp_path / "fig2_evaluation.png"
    mpf.render_evaluation(faith, pair, mem, rows, out)
    assert out.exists() and out.stat().st_size > 0


def test_render_evaluation_degrades_when_inputs_missing(tmp_path):
    # all panels None/empty -> still writes a figure with 'pending' placeholders
    out = tmp_path / "fig2_evaluation.png"
    mpf.render_evaluation(None, None, None, [], out)
    assert out.exists()


def test_render_ablation_quality_writes_png(tmp_path):
    rows = [
        {"label": "winning", "supp_pct": 97.1, "vs_up": "53/4/2"},
        {"label": "s46_o45", "supp_pct": 96.7, "vs_up": "55/7/6"},
    ]
    out = tmp_path / "fig_ablation_quality.png"
    mpf.render_ablation_quality(rows, out)
    assert out.exists() and out.stat().st_size > 0


def test_render_ablation_quality_no_data_skips(tmp_path, capsys):
    out = tmp_path / "fig_ablation_quality.png"
    mpf.render_ablation_quality([{"label": "x", "supp_pct": None, "vs_up": None}], out)
    assert not out.exists()
    assert "no per-config" in capsys.readouterr().out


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
