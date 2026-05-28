"""Tests for scripts/run_cohort_gate.py — the cohort gate orchestrator.

All tests operate on the pure build_report() function — no real DBs, no judge
JSONs, no calls to compare(). Free, fast, no network.
"""

from __future__ import annotations

from pathlib import Path

# ---------------------------------------------------------------------------
# Canned fixtures
# ---------------------------------------------------------------------------

_REFERENCE = Path("results/affinage.db")
_COHORT_PATH = Path("results/cohort/cohort.txt")

_ONE_ROW = [
    (
        "candidate",
        {
            "n_genes": 100,
            "audit_flags": {
                "n": 100,
                "flagged": 2,
                "rate": 0.02,
                "by_subtype": {"recall_miss": 2},
            },
            "refusal_rate_candidate": 0.03,
            "refusal_rate_v0_same_genes": 0.08,
            "discovery_recovery": 0.75,
            "catalog_fraction_v0": 0.07,
        },
    )
]

_FAITH = {"faithfulness_rate": 0.93, "n": 50, "faithful": 47, "unfaithful": 3}

_PAIR_UNIPROT = {
    "affinage_win_rate_over_decided": 0.72,
    "counts": {"win": 36, "loss": 14, "tie": 0},
}

_PAIR_BASELINE = {
    "affinage_win_rate_over_decided": 0.61,
    "counts": {"win": 31, "loss": 19, "tie": 0},
}


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------


def _import():
    import scripts.run_cohort_gate as rcg

    return rcg


# ---------------------------------------------------------------------------
# Test: build_report with all data present
# ---------------------------------------------------------------------------


def test_build_report_has_candidate_row():
    """Deterministic table row contains formatted percentages for the candidate."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        _PAIR_UNIPROT,
        _PAIR_BASELINE,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "candidate" in md
    # n_genes
    assert "100" in md
    # audit flagged/n
    assert "2/100" in md
    # audit rate 0.02 -> 2.0%
    assert "2.0%" in md
    # refusal_rate_candidate 0.03 -> 3.0%
    assert "3.0%" in md
    # refusal_rate_v0_same_genes 0.08 -> 8.0%
    assert "8.0%" in md
    # discovery_recovery 0.75 -> 75.0%
    assert "75.0%" in md
    # catalog_fraction_v0 0.07 -> 7.0%
    assert "7.0%" in md


def test_build_report_faithfulness_present():
    """Faithfulness line shows the value when faith dict is provided."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        _PAIR_UNIPROT,
        _PAIR_BASELINE,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "0.93" in md  # value appears literally


def test_build_report_faithfulness_pending_when_none():
    """Faithfulness shows 'pending' when faith=None."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW, None, None, None, reference=_REFERENCE, cohort_path=_COHORT_PATH
    )

    assert "pending" in md


def test_build_report_faithfulness_na_when_key_missing():
    """Non-None faith dict missing the key renders 'N/A', never the literal None.

    A schema mismatch (judge JSON present but wrong shape) must be an obvious
    reader signal in the gate doc, not a literal `None`.
    """
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        {"foo": 1},
        None,
        None,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "- Faithfulness: N/A" in md
    assert "- Faithfulness: None" not in md


def test_build_report_pairwise_uniprot_present():
    """Pairwise vs UniProt line appears when pair_uniprot is provided."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        _PAIR_UNIPROT,
        _PAIR_BASELINE,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "UniProt" in md or "uniprot" in md.lower()
    assert "0.72" in md


def test_build_report_pairwise_baseline_present():
    """Pairwise vs baseline line appears when pair_baseline is provided."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        _PAIR_UNIPROT,
        _PAIR_BASELINE,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "0.61" in md


def test_build_report_pairwise_na_when_key_missing():
    """Non-None pairwise dict missing the win-rate key renders 'N/A', never None."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        {"other": 1},
        {"other": 2},
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "Pairwise vs UniProt: N/A" in md
    assert "Pairwise vs baseline: N/A" in md
    assert "None" not in md


def test_build_report_pairwise_omitted_when_none():
    """Pairwise lines are absent (no KeyError) when both pair dicts are None."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW, None, None, None, reference=_REFERENCE, cohort_path=_COHORT_PATH
    )

    # Should not raise and should NOT contain the win-rate values from the canned dicts
    assert "0.72" not in md
    assert "0.61" not in md


def test_build_report_gate_checklist_present():
    """All gate checklist bullets are in the report."""
    rcg = _import()
    md = rcg.build_report(
        _ONE_ROW,
        _FAITH,
        _PAIR_UNIPROT,
        _PAIR_BASELINE,
        reference=_REFERENCE,
        cohort_path=_COHORT_PATH,
    )

    assert "audit-flag rate" in md
    assert "discovery-recovery" in md
    assert "over-refusal" in md
    assert "pairwise" in md
    assert "faithfulness" in md
    assert "clean-control" in md


# ---------------------------------------------------------------------------
# Test: build_report with empty rows and no judges -> still valid
# ---------------------------------------------------------------------------


def test_build_report_empty_rows_no_crash():
    """With rows=[], faith=None, pair_uniprot=None, pair_baseline=None, build_report
    returns a valid markdown string with header + empty table + pending."""
    rcg = _import()
    md = rcg.build_report(
        [], None, None, None, reference=_REFERENCE, cohort_path=_COHORT_PATH
    )

    assert isinstance(md, str)
    assert len(md) > 0
    # Header must be present
    assert "# Cohort Gate Report" in md
    # Deterministic table header row must be present (empty body is fine)
    assert "Variant" in md
    # Prometheus section must be present
    assert "Prometheus" in md
    assert "pending" in md
    # Gate checklist must be present
    assert "Gate" in md


# ---------------------------------------------------------------------------
# Test: main() writes GATE_REPORT.md to OUT_DIR (optional integration check)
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
    assert "pending" in content
    assert "Gate" in content
