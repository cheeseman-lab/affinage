"""Tests for the model-sweep variant generation in scripts/run_ablation.py."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "run_ablation", Path(__file__).parent.parent / "scripts" / "run_ablation.py"
)
run_ablation = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = run_ablation  # register so dataclass annotation resolution works
_spec.loader.exec_module(run_ablation)


def test_make_variant_two_stage_naming():
    v = run_ablation.make_variant("s46", "o48")
    assert v.name == "s46_o48"
    assert v.stage1_model == "claude-sonnet-4-6"
    assert v.stage2_model == "claude-opus-4-8"


def test_make_variant_direct_naming():
    v = run_ablation.make_variant("direct", "o48")
    assert v.name == "direct_o48"
    assert v.stage1_model is None
    assert v.stage2_model == "claude-opus-4-8"


def test_build_sweep_covers_both_axes_and_dedupes():
    sweep = run_ablation.build_sweep()
    # Stage-2 sweep (S1=s46): one variant per stage-2 model
    for s2 in ("o45", "o46", "o47", "o48", "s46", "h45"):
        assert f"s46_{s2}" in sweep, f"missing stage-2 sweep point s46_{s2}"
    # Stage-1 sweep (S2=o48): one variant per stage-1 model
    for s1 in ("s45", "s46", "h45", "o48"):
        assert f"{s1}_o48" in sweep, f"missing stage-1 sweep point {s1}_o48"
    # canonical SO appears once (it's the intersection of both axes)
    names = list(sweep)
    assert names.count("s46_o48") == 1, "canonical s46_o48 must not be duplicated"
    # direct variants present
    assert "direct_o48" in sweep and "direct_s46" in sweep
    # the classic model-pairing square is complete: SO/SS/OO/OS
    assert {"s46_o48", "s46_s46", "o48_o48", "o48_s46"} <= set(sweep)


def test_build_sweep_can_exclude_direct():
    sweep = run_ablation.build_sweep(include_direct=False)
    assert not any(n.startswith("direct_") for n in sweep)


def test_all_swept_models_have_pricing_entries():
    """Every model used in the sweep must have a PRICING entry so cost reporting works."""
    from affinage.annotate import PRICING

    sweep = run_ablation.build_sweep()
    used = {v.stage2_model for v in sweep.values()} | {
        v.stage1_model for v in sweep.values() if v.stage1_model
    }
    missing = [m for m in used if m not in PRICING]
    assert not missing, f"models missing from PRICING: {missing}"
