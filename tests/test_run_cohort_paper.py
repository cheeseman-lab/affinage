"""Tests for scripts/run_cohort_paper.py — the master orchestrator plan.

Pure plan-building + phase filtering; no subprocess actually runs (dry-run)."""

from __future__ import annotations

import sys

import scripts.run_cohort_paper as rcp

from affinage.bucket_manifest import ABLATION_VARIANTS


def _labels(plan):
    return [s.label for s in plan]


def test_winning_runs_first_with_refresh_prefetch():
    plan = rcp.build_plan()
    first = plan[0]
    assert first.phase == "annotate"
    assert "run_cohort.py" in " ".join(first.argv)
    assert "--refresh-prefetch" in first.argv  # ordering + freshness is load-bearing


def test_skip_prefetch_drops_the_flag():
    plan = rcp.build_plan(skip_prefetch=True)
    assert "--refresh-prefetch" not in plan[0].argv


def test_ablation_excludes_winning_includes_directs():
    plan = rcp.build_plan()
    abl = next(s for s in plan if "ablation sweep" in s.label)
    assert "s46_o48" not in abl.argv  # winning is produced by run_cohort, not duplicated
    for v in ABLATION_VARIANTS:
        assert v in abl.argv
    assert "direct_o48" in abl.argv and "direct_s46" in abl.argv


def test_default_plan_has_no_fulltext():
    plan = rcp.build_plan()
    assert not any("full-text" in s.label for s in plan)
    # audit covers winning + 9 variants only (no fulltext bucket)
    audit = [s for s in plan if s.phase == "audit"]
    assert len(audit) == 1 + len(ABLATION_VARIANTS)


def test_with_fulltext_adds_bucket_and_audit():
    plan = rcp.build_plan(with_fulltext=True)
    assert any("full-text run" in s.label for s in plan)
    audit = [s for s in plan if s.phase == "audit"]
    assert len(audit) == 1 + len(ABLATION_VARIANTS) + 1
    assert any("fulltext" in s.label for s in audit)


def test_eval_is_sbatch_and_async():
    plan = rcp.build_plan()
    ev = next(s for s in plan if s.phase == "eval")
    assert ev.argv[0] == "sbatch"
    assert "eval_prometheus_all_a6000.sbatch" in ev.argv[1]


def test_aggregate_is_cohort_target():
    plan = rcp.build_plan()
    agg = next(s for s in plan if s.phase == "aggregate")
    assert "make_paper_figs.py" in " ".join(agg.argv)
    assert agg.argv[-2:] == ["--only", "cohort"]


def test_limit_threads_through():
    plan = rcp.build_plan(limit=3)
    win = plan[0]
    assert "--limit" in win.argv and "3" in win.argv


def test_workers_threads_into_annotate_steps():
    plan = rcp.build_plan(workers=8)
    annotate = [s for s in plan if s.phase == "annotate"]
    assert annotate, "expected annotate steps"
    for s in annotate:
        assert "--workers" in s.argv and "8" in s.argv


def test_phase_ordering_is_annotate_audit_eval_aggregate():
    plan = rcp.build_plan(with_fulltext=True)
    seen_order = []
    for s in plan:
        if s.phase not in seen_order:
            seen_order.append(s.phase)
    assert seen_order == ["annotate", "audit", "eval", "aggregate"]


def test_run_plan_dry_run_filters_phases(capsys):
    plan = rcp.build_plan()
    rc = rcp.run_plan(plan, {"aggregate"}, dry_run=True)
    assert rc == 0
    out = capsys.readouterr().out
    assert "make_paper_figs.py" in out
    assert "run_cohort.py" not in out  # annotate phase filtered out


def test_main_dry_run_exits_zero(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run_cohort_paper.py", "--dry-run"])
    try:
        rcp.main()
    except SystemExit as e:
        assert e.code == 0
