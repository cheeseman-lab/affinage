"""Tests for the Tier-1 deterministic ablation comparison (scripts/compare_ablation.py)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "compare_ablation", Path(__file__).parent.parent / "scripts" / "compare_ablation.py"
)
compare_ablation = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = compare_ablation
_spec.loader.exec_module(compare_ablation)


def test_common_pass_set_is_intersection_of_substantive_genes():
    """The fair Tier-2 evaluation set is the intersection of substantive genes across
    every variant — a variant that refuses more must not be judged only on easy genes."""
    per_variant_substantive = {
        "A": {"G1", "G2", "G3"},
        "B": {"G1", "G2"},       # B refused G3
        "C": {"G1", "G2", "G4"},  # C refused G3, annotated G4
    }
    common = compare_ablation.common_pass_set(per_variant_substantive)
    assert common == {"G1", "G2"}


def test_common_pass_set_empty_when_no_overlap():
    assert compare_ablation.common_pass_set({"A": {"G1"}, "B": {"G2"}}) == set()


def test_coverage_ratio_from_raw_index_markers():
    """Coverage = distinct in-range [#idx] markers in the raw Stage-2 output / n_disc."""
    raw = "Claim one [#0, #2]. Claim two [#5]. Out of range [#99]."
    assert compare_ablation.coverage_from_raw(raw, n_disc=6) == 3 / 6  # idx 0,2,5 in range; 99 not


def test_coverage_ratio_zero_discoveries_is_none():
    assert compare_ablation.coverage_from_raw("[#0]", n_disc=0) is None
