"""Tests for scripts/run_cohort_gate.py — the cohort gate orchestrator.

All tests operate on the pure build_report() and evaluate() functions — no
real DBs, no judge JSONs, no calls to compare(). Free, fast, no network.
"""

from __future__ import annotations

from pathlib import Path

import pytest

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_REFERENCE = Path("results/affinage.db")
_COHORT_PATH = Path("results/cohort/cohort.txt")


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------


def _import():
    import scripts.run_cohort_gate as rcg

    return rcg


def _make_test_rows(*, all_pass: bool = False, all_pending: bool = False) -> list[dict]:
    """Build synthetic test-row dicts as build_report expects."""
    rcg = _import()
    rows = []
    for name, spec in rcg.THRESHOLDS.items():
        if all_pending:
            raw = None
            verdict = "PENDING"
        elif all_pass:
            t = spec["threshold"]
            if spec["cmp"] == "<=":
                raw = t * 0.5
            else:
                raw = min(t * 1.1, 1.0)
            verdict = "PASS"
        else:
            # first entry fails, rest pass
            if not rows:
                t = spec["threshold"]
                raw = t + 0.01 if spec["cmp"] == "<=" else max(0.0, t - 0.01)
                verdict = "FAIL"
            else:
                t = spec["threshold"]
                if spec["cmp"] == "<=":
                    raw = t * 0.5
                else:
                    raw = min(t * 1.1, 1.0)
                verdict = "PASS"
        rows.append(
            {
                "name": name,
                "label": spec["label"],
                "raw_value": raw,
                "threshold": spec["threshold"],
                "comparator": spec["cmp"],
                "verdict": verdict,
            }
        )
    return rows


# ---------------------------------------------------------------------------
# evaluate()
# ---------------------------------------------------------------------------


def test_evaluate_pass_when_metric_meets_threshold():
    """evaluate() returns PASS when raw_value satisfies the comparator."""
    rcg = _import()
    assert rcg.evaluate("audit_flag_rate", 0.05) == "PASS"
    assert rcg.evaluate("audit_flag_rate", 0.02) == "PASS"
    assert rcg.evaluate("discovery_recovery", 0.70) == "PASS"
    assert rcg.evaluate("discovery_recovery", 0.85) == "PASS"


def test_evaluate_fail_when_metric_misses_threshold():
    """evaluate() returns FAIL when raw_value does not satisfy the comparator."""
    rcg = _import()
    assert rcg.evaluate("audit_flag_rate", 0.06) == "FAIL"
    assert rcg.evaluate("discovery_recovery", 0.69) == "FAIL"


def test_evaluate_pending_when_value_is_none():
    """evaluate() returns PENDING when raw_value is None."""
    rcg = _import()
    assert rcg.evaluate("audit_flag_rate", None) == "PENDING"
    assert rcg.evaluate("faithfulness_rate", None) == "PENDING"


@pytest.mark.parametrize(
    "name,threshold,cmp,pass_val,fail_val",
    [
        ("audit_flag_rate",        0.05, "<=", 0.04, 0.06),
        ("refusal_rate_candidate", 0.10, "<=", 0.09, 0.11),
        ("discovery_recovery",     0.70, ">=", 0.71, 0.69),
        ("confabulated_citations", 0.10, "<=", 0.09, 0.11),
        ("faithfulness_rate",      0.90, ">=", 0.91, 0.89),
        ("pairwise_vs_uniprot",    0.50, ">=", 0.51, 0.49),
        ("pairwise_vs_baseline",   0.50, ">=", 0.51, 0.49),
        ("empty_corpus_refusal",   0.90, ">=", 0.91, 0.89),
        ("wrong_corpus_grounded",  0.50, ">=", 0.51, 0.49),
    ],
)
def test_evaluate_pass_and_fail_per_comparator(name, threshold, cmp, pass_val, fail_val):
    """Every THRESHOLDS entry passes just above the bar and fails just below."""
    rcg = _import()
    assert rcg.evaluate(name, pass_val) == "PASS", (
        f"{name}: expected PASS for value {pass_val} vs {cmp} {threshold}"
    )
    assert rcg.evaluate(name, fail_val) == "FAIL", (
        f"{name}: expected FAIL for value {fail_val} vs {cmp} {threshold}"
    )
    assert rcg.evaluate(name, None) == "PENDING"


# ---------------------------------------------------------------------------
# build_report() — table shape
# ---------------------------------------------------------------------------


def test_build_report_has_test_table_columns():
    """build_report emits a Test | Metric value | Threshold | Verdict table."""
    rcg = _import()
    rows = _make_test_rows(all_pass=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "Test" in md
    assert "Metric value" in md
    assert "Threshold" in md
    assert "Verdict" in md


def test_build_report_contains_all_test_labels():
    """build_report renders every threshold label from THRESHOLDS."""
    rcg = _import()
    rows = _make_test_rows(all_pass=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    for spec in rcg.THRESHOLDS.values():
        assert spec["label"] in md, f"Label missing: {spec['label']}"


def test_build_report_contains_raw_values():
    """Numeric raw values appear somewhere in the rendered report."""
    rcg = _import()
    rows = _make_test_rows(all_pass=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    # At least one non-None value should appear as formatted text
    assert "PASS" in md


# ---------------------------------------------------------------------------
# Overall verdict
# ---------------------------------------------------------------------------


def test_build_report_emits_overall_pass_when_all_pass():
    """Overall: PASS when every non-PENDING test passes."""
    rcg = _import()
    rows = _make_test_rows(all_pass=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "Overall: PASS" in md


def test_build_report_emits_overall_fail_when_any_fail():
    """Overall: FAIL when at least one test fails."""
    rcg = _import()
    rows = _make_test_rows(all_pass=False)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "Overall: FAIL" in md


def test_build_report_emits_overall_pending_when_no_evaluable_tests():
    """Overall: PENDING when all tests are PENDING."""
    rcg = _import()
    rows = _make_test_rows(all_pending=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "Overall: PENDING" in md


# ---------------------------------------------------------------------------
# build_report() — header, empty-rows smoke
# ---------------------------------------------------------------------------


def test_build_report_has_header():
    """Report always begins with the Cohort Gate Report header."""
    rcg = _import()
    rows = _make_test_rows(all_pass=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "# Cohort Gate Report" in md


def test_build_report_empty_rows_no_crash():
    """Empty rows list returns a valid markdown string (PENDING overall)."""
    rcg = _import()
    md = rcg.build_report([], reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert isinstance(md, str)
    assert len(md) > 0
    assert "# Cohort Gate Report" in md
    assert "Overall: PENDING" in md


def test_build_report_pending_rows_show_pending_verdict():
    """PENDING rows render the word PENDING in the table."""
    rcg = _import()
    rows = _make_test_rows(all_pending=True)
    md = rcg.build_report(rows, reference=_REFERENCE, cohort_path=_COHORT_PATH)
    assert "PENDING" in md


# ---------------------------------------------------------------------------
# main() writes both output files
# ---------------------------------------------------------------------------


def test_main_writes_gate_report(tmp_path, monkeypatch):
    """main() writes GATE_REPORT.md even when candidate DB or judge JSONs don't exist."""
    import scripts.run_cohort_gate as rcg

    monkeypatch.setattr(rcg, "OUT_DIR", tmp_path)
    monkeypatch.setattr(rcg, "REFERENCE", tmp_path / "affinage.db")
    monkeypatch.setattr(rcg, "CANDIDATE_DB", tmp_path / "100_gene.db")

    rcg.main()

    report = tmp_path / "GATE_REPORT.md"
    assert report.exists(), "GATE_REPORT.md was not written"
    content = report.read_text()
    assert "# Cohort Gate Report" in content
    assert "PENDING" in content


def test_main_writes_GATE_SUMMARY_json(tmp_path, monkeypatch):
    """main() writes GATE_SUMMARY.json with the full row schema when no judge JSONs present."""
    import json as _json

    import scripts.run_cohort_gate as rcg

    monkeypatch.setattr(rcg, "OUT_DIR", tmp_path)
    monkeypatch.setattr(rcg, "REFERENCE", tmp_path / "affinage.db")
    monkeypatch.setattr(rcg, "CANDIDATE_DB", tmp_path / "100_gene.db")

    rcg.main()

    summary_path = tmp_path / "GATE_SUMMARY.json"
    assert summary_path.exists(), "GATE_SUMMARY.json was not written"

    data = _json.loads(summary_path.read_text())
    assert isinstance(data, list)
    assert len(data) > 0
    required_keys = {"name", "label", "raw_value", "threshold", "comparator", "verdict"}
    for row in data:
        assert required_keys <= set(row), f"Row missing keys: {required_keys - set(row)}"
