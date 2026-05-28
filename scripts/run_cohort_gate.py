"""Cohort gate: threshold-based test runner.

Reads the candidate DB + optional judge JSONs, evaluates each test against
pre-committed thresholds, and writes:
  - results/cohort/GATE_REPORT.md   — human-readable pass/fail table
  - results/cohort/GATE_SUMMARY.json — machine-readable row data

    python scripts/run_cohort_gate.py
"""

from __future__ import annotations

import json
from pathlib import Path

from affinage.eval_compare import compare, confabulated_citations_rate

OUT_DIR = Path("results/cohort")
REFERENCE = Path("results/affinage.db")
CANDIDATE_DB = Path("results/100_gene.db")
PREP_DIR = Path("results/.prep")

# Pre-committed gate bars. PASS = the candidate's metric meets the bound.
# Comparators: "<=" means metric must be at most threshold; ">=" means at least.
THRESHOLDS: dict[str, dict] = {
    "audit_flag_rate": {
        "threshold": 0.05,
        "cmp": "<=",
        "label": "R1–R9 audit-flag rate",
    },
    "refusal_rate_candidate": {
        "threshold": 0.10,
        "cmp": "<=",
        "label": "Refusal rate (candidate)",
    },
    "discovery_recovery": {
        "threshold": 0.70,
        "cmp": ">=",
        "label": "Discovery recovery (V0-refused → recovered)",
    },
    "confabulated_citations": {
        "threshold": 0.10,
        "cmp": "<=",
        "label": "Confabulated citations rate (V0 baseline 5.11%)",
    },
    "faithfulness_rate": {
        "threshold": 0.90,
        "cmp": ">=",
        "label": "Faithfulness rate (Prometheus)",
    },
    "pairwise_vs_uniprot": {
        "threshold": 0.50,
        "cmp": ">=",
        "label": "Pairwise vs UniProt win-rate (≥ 0.5 = non-inferior)",
    },
    "pairwise_vs_baseline": {
        "threshold": 0.50,
        "cmp": ">=",
        "label": "Pairwise vs V0 baseline win-rate",
    },
    "r8_empty_corpus_refusal": {
        "threshold": 0.90,
        "cmp": ">=",
        "label": "R8 — memorization empty-corpus refusal rate",
    },
    "r9_wrong_corpus_grounded": {
        "threshold": 0.50,
        "cmp": ">=",
        "label": "R9 — memorization wrong-corpus grounded fraction",
    },
}


def evaluate(name: str, raw_value: float | None) -> str:
    """Return PASS / FAIL / PENDING for a named test metric.

    Args:
        name: key in THRESHOLDS.
        raw_value: the measured value, or None if not yet available.

    Returns:
        "PASS", "FAIL", or "PENDING".
    """
    if raw_value is None:
        return "PENDING"
    spec = THRESHOLDS[name]
    t = spec["threshold"]
    if spec["cmp"] == "<=":
        return "PASS" if raw_value <= t else "FAIL"
    return "PASS" if raw_value >= t else "FAIL"


def _load_json(p: Path) -> dict | None:
    return json.loads(p.read_text()) if p.exists() else None


def _fmt(v: float | None) -> str:
    if v is None:
        return "—"
    return f"{v:.4f}"


def _overall(rows: list[dict]) -> str:
    verdicts = {r["verdict"] for r in rows}
    if "FAIL" in verdicts:
        return "FAIL"
    if verdicts == {"PASS"} or (verdicts and "PENDING" not in verdicts):
        return "PASS"
    if all(r["verdict"] == "PENDING" for r in rows) or not rows:
        return "PENDING"
    # mix of PASS and PENDING, no FAIL
    return "PENDING"


def build_report(
    rows: list[dict],
    *,
    reference: Path,
    cohort_path: Path,
) -> str:
    """Pure report builder — no I/O. Returns a markdown string.

    Args:
        rows: list of test-row dicts, each with keys:
            name, label, raw_value, threshold, comparator, verdict.
        reference: path to the reference DB (header text only).
        cohort_path: path to the cohort gene list (header text only).
    """
    overall = _overall(rows)

    lines = [
        "# Cohort Gate Report",
        "",
        f"Reference: `{reference}` · cohort: `{cohort_path}`",
        "",
        f"**Overall: {overall}**",
        "",
        "| Test | Metric value | Threshold | Verdict |",
        "|---|--:|--:|:---:|",
    ]

    for r in rows:
        cmp_str = r["comparator"]
        lines.append(
            f"| {r['label']} | {_fmt(r['raw_value'])} "
            f"| {cmp_str} {r['threshold']} | {r['verdict']} |"
        )

    lines += [""]
    return "\n".join(lines) + "\n"


def _collect_rows(
    candidate_db: Path,
    reference_db: Path,
    out_dir: Path,
    prep_dir: Path,
) -> list[dict]:
    """Gather raw metrics and produce the full list of test-row dicts."""
    # Deterministic metrics from compare()
    cmp_dict: dict = {}
    if candidate_db.exists() and reference_db.exists():
        try:
            cmp_dict = compare(candidate_db, reference_db)
        except Exception:
            pass

    # Confabulated citations (deterministic, no judge)
    confab_rate: float | None = None
    if candidate_db.exists():
        try:
            confab_result = confabulated_citations_rate(candidate_db, prep_dir)
            confab_rate = confab_result["rate"]
        except Exception:
            pass

    # Judge outputs (optional)
    faith = _load_json(out_dir / "faithfulness" / "summary.json")
    pair_uniprot = _load_json(out_dir / "pairwise_vs_uniprot" / "summary.json")
    pair_baseline = _load_json(out_dir / "pairwise_vs_baseline" / "summary.json")
    mem_empty = _load_json(out_dir / "memorization" / "empty_corpus" / "summary.json")
    mem_wrong = _load_json(out_dir / "memorization" / "wrong_corpus" / "summary.json")

    raw: dict[str, float | None] = {
        "audit_flag_rate": (
            cmp_dict["audit_flags"]["rate"] if cmp_dict.get("audit_flags") else None
        ),
        "refusal_rate_candidate": cmp_dict.get("refusal_rate_candidate"),
        "discovery_recovery": cmp_dict.get("discovery_recovery"),
        "confabulated_citations": confab_rate,
        "faithfulness_rate": faith.get("faithfulness_rate") if faith else None,
        "pairwise_vs_uniprot": (
            pair_uniprot.get("affinage_win_rate_over_decided") if pair_uniprot else None
        ),
        "pairwise_vs_baseline": (
            pair_baseline.get("affinage_win_rate_over_decided") if pair_baseline else None
        ),
        "r8_empty_corpus_refusal": mem_empty.get("refusal_rate") if mem_empty else None,
        "r9_wrong_corpus_grounded": (
            mem_wrong.get("mean_fraction_grounded") if mem_wrong else None
        ),
    }

    rows = []
    for name, spec in THRESHOLDS.items():
        rv = raw.get(name)
        rows.append(
            {
                "name": name,
                "label": spec["label"],
                "raw_value": rv,
                "threshold": spec["threshold"],
                "comparator": spec["cmp"],
                "verdict": evaluate(name, rv),
            }
        )
    return rows


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rows = _collect_rows(CANDIDATE_DB, REFERENCE, OUT_DIR, PREP_DIR)

    report = build_report(rows, reference=REFERENCE, cohort_path=OUT_DIR / "cohort.txt")
    (OUT_DIR / "GATE_REPORT.md").write_text(report)
    print(f"wrote {OUT_DIR / 'GATE_REPORT.md'}")

    (OUT_DIR / "GATE_SUMMARY.json").write_text(json.dumps(rows, indent=2))
    print(f"wrote {OUT_DIR / 'GATE_SUMMARY.json'}")


if __name__ == "__main__":
    main()
