"""Assemble the cohort gate report: deterministic compare() for the candidate
pipeline run (results/100_gene.db) vs the reference DB, plus Prometheus
faithfulness/pairwise numbers if present.
Writes results/cohort/GATE_REPORT.md for review before the genome rerun.

    python scripts/run_cohort_gate.py
"""

from __future__ import annotations

import json
from pathlib import Path

from affinage.eval_compare import compare

OUT_DIR = Path("results/cohort")
REFERENCE = Path("results/affinage.db")
CANDIDATE_DB = Path("results/100_gene.db")


def _load_json(p: Path) -> dict | None:
    return json.loads(p.read_text()) if p.exists() else None


def build_report(
    rows: list[tuple[str, dict]],
    faith: dict | None,
    pair_uniprot: dict | None,
    pair_baseline: dict | None,
    *,
    reference: Path,
    cohort_path: Path,
) -> str:
    """Pure report builder — no I/O. Returns a markdown string.

    Args:
        rows: list of (name, compare_dict) from compare().
        faith: faithfulness judge JSON dict, or None if not yet produced.
        pair_uniprot: pairwise-vs-UniProt judge JSON dict, or None.
        pair_baseline: pairwise-vs-baseline judge JSON dict, or None.
        reference: path to the reference DB (header text only).
        cohort_path: path to the cohort gene list (header text only).
    """
    lines = [
        "# Cohort Gate Report",
        "",
        f"Reference: `{reference}` · cohort: `{cohort_path}`",
        "",
        "## Deterministic comparison (candidate vs reference)",
        "",
        "| Variant | n | audit-flag rate | refusal (cand) | refusal (V0 same) "
        "| discovery-recovery | catalog-frac V0 |",
        "|---|--:|--:|--:|--:|--:|--:|",
    ]
    for name, c in rows:
        a = c["audit_flags"]
        lines.append(
            f"| {name} | {c['n_genes']} | {a['flagged']}/{a['n']} ({a['rate']:.1%}) | "
            f"{c['refusal_rate_candidate']:.1%} | {c['refusal_rate_v0_same_genes']:.1%} | "
            f"{c['discovery_recovery']:.1%} | {c['catalog_fraction_v0']:.1%} |"
        )

    lines += ["", "## Prometheus", ""]
    lines.append(
        f"- Faithfulness: {faith.get('faithfulness_rate', 'N/A') if faith else 'pending'}"
    )
    if pair_uniprot:
        lines.append(
            f"- Pairwise vs UniProt: "
            f"{pair_uniprot.get('affinage_win_rate_over_decided', 'N/A')} "
            f"(counts {pair_uniprot.get('counts', 'N/A')})"
        )
    if pair_baseline:
        lines.append(
            f"- Pairwise vs baseline: "
            f"{pair_baseline.get('affinage_win_rate_over_decided', 'N/A')} "
            f"(counts {pair_baseline.get('counts', 'N/A')})"
        )

    lines += [
        "",
        "## Gate (review, not auto-enforced)",
        "",
        "- [ ] audit-flag rate ≈ 0 on failure slices",
        "- [ ] discovery-recovery ≥ 70% (zero-discovery)",
        "- [ ] over-refusal → 0 on probes (ATR not refused)",
        "- [ ] pairwise non-inferior to UniProt AND ≥ baseline",
        "- [ ] faithfulness ≥ 90% faithful/cited",
        "- [ ] clean-control regression ≤ 1 gene",
    ]

    return "\n".join(lines) + "\n"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rows = []
    if CANDIDATE_DB.exists():
        rows.append(("candidate", compare(CANDIDATE_DB, REFERENCE)))

    faith = _load_json(OUT_DIR / "faithfulness" / "summary.json")
    pair_uniprot = _load_json(OUT_DIR / "pairwise_vs_uniprot" / "summary.json")
    pair_baseline = _load_json(OUT_DIR / "pairwise_vs_baseline" / "summary.json")

    report = build_report(
        rows,
        faith,
        pair_uniprot,
        pair_baseline,
        reference=REFERENCE,
        cohort_path=OUT_DIR / "cohort.txt",
    )
    (OUT_DIR / "GATE_REPORT.md").write_text(report)
    print(f"wrote {OUT_DIR / 'GATE_REPORT.md'}")


if __name__ == "__main__":
    main()
