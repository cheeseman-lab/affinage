"""Assemble the cohort gate report: deterministic compare() for each variant vs
V0, plus the Prometheus faithfulness/pairwise numbers on v2_full (if present).
Writes results/cohort/GATE_REPORT.md for review before the genome rerun.

    python scripts/run_cohort_gate.py
"""

from __future__ import annotations

import json
from pathlib import Path

from affinage.eval_compare import compare

OUT_DIR = Path("results/cohort")
REFERENCE = Path("results/affinage.db")
VARIANTS = ["k_retrieval", "k_prompt", "v2_full"]


def _load_json(p: Path) -> dict | None:
    return json.loads(p.read_text()) if p.exists() else None


def build_report(
    rows: list[tuple[str, dict]],
    faith: dict | None,
    pair_uniprot: dict | None,
    pair_v0: dict | None,
    *,
    reference: Path,
    cohort_path: Path,
) -> str:
    """Pure report builder — no I/O. Returns a markdown string.

    Args:
        rows: list of (variant_name, compare_dict) from compare().
        faith: faithfulness judge JSON dict, or None if not yet produced.
        pair_uniprot: pairwise-vs-UniProt judge JSON dict, or None.
        pair_v0: pairwise-vs-V0 judge JSON dict, or None.
        reference: path to the V0 reference DB (header text only).
        cohort_path: path to the cohort gene list (header text only).
    """
    lines = [
        "# Cohort Gate Report",
        "",
        f"Reference (V0): `{reference}` · cohort: `{cohort_path}`",
        "",
        "## Deterministic comparison (per variant vs V0)",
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

    lines += ["", "## Prometheus (v2_full)", ""]
    lines.append(
        f"- Faithfulness: {faith.get('faithfulness_rate', 'N/A') if faith else 'pending'}"
    )
    if pair_uniprot:
        lines.append(
            f"- Pairwise vs UniProt: "
            f"{pair_uniprot.get('affinage_win_rate_over_decided', 'N/A')} "
            f"(counts {pair_uniprot.get('counts', 'N/A')})"
        )
    if pair_v0:
        lines.append(
            f"- Pairwise vs V0: {pair_v0.get('affinage_win_rate_over_decided', 'N/A')} "
            f"(counts {pair_v0.get('counts', 'N/A')})"
        )

    lines += [
        "",
        "## Gate (review, not auto-enforced)",
        "",
        "- [ ] audit-flag rate ≈ 0 on v2_full failure slices",
        "- [ ] discovery-recovery ≥ 70% (zero-discovery)",
        "- [ ] over-refusal → 0 on probes (ATR not refused in v2_full)",
        "- [ ] v2_full pairwise non-inferior to UniProt AND ≥ V0",
        "- [ ] faithfulness ≥ 90% faithful/cited",
        "- [ ] clean-control regression ≤ 1 gene",
    ]

    return "\n".join(lines) + "\n"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rows = []
    for name in VARIANTS:
        db = OUT_DIR / f"{name}.db"
        if db.exists():
            rows.append((name, compare(db, REFERENCE)))

    faith = _load_json(OUT_DIR / "faithfulness_v2_full" / "summary.json")
    pair_uniprot = _load_json(OUT_DIR / "pairwise_v2_full_vs_uniprot" / "summary.json")
    pair_v0 = _load_json(OUT_DIR / "pairwise_v2_full_vs_v0" / "summary.json")

    report = build_report(
        rows,
        faith,
        pair_uniprot,
        pair_v0,
        reference=REFERENCE,
        cohort_path=OUT_DIR / "cohort.txt",
    )
    (OUT_DIR / "GATE_REPORT.md").write_text(report)
    print(f"wrote {OUT_DIR / 'GATE_REPORT.md'}")


if __name__ == "__main__":
    main()
