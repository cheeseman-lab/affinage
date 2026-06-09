"""Layer-3 cohort aggregator.

Reads, for each bucket in the manifest, the Prometheus ``summary.json`` outputs
(faithfulness + pairwise) plus the deterministic per-DB outputs (R1--R10 audit
flags, memorization probes) and produces the camera-ready cohort tables and
headline statistics:

  * ``tab:variant-judge`` — per-configuration Supp.% / vs-UniProt / Win-vs
  * winning-config headline numbers (faithfulness, pairwise, audit, memorization)
  * machine-readable ``cohort_stats.json`` + ``variant_judge.csv``

This module is pure (no matplotlib, no network); ``make_paper_figs`` calls it
for the data and renders the pairwise figure. Genome-scale figures are gated
elsewhere on the presence of the genome DB/CSVs.

Comparison-directory names come from ``affinage.bucket_manifest`` — the same
single source of truth the Prometheus matrix builder uses — so the aggregator
always reads the exact dirs the judge wrote.
"""

from __future__ import annotations

import csv
import json
import sqlite3
from pathlib import Path

from .bucket_manifest import (
    Bucket,
    cohort_manifest,
    faithfulness_comparison_name,
    uniprot_comparison_name,
    winning_bucket,
    winning_vs_comparison_name,
)

COHORT_DIR = Path("results/cohort")

# Per-stage model display names matching the paper's table notation.
_STAGE_DISPLAY = {
    "s45": "S4.5",
    "s46": "S4.6",
    "h45": "H4.5",
    "o45": "O4.5",
    "o46": "O4.6",
    "o47": "O4.7",
    "o48": "O4.8",
}

# A gene's wrong-corpus narrative counts as "grounded in B" at/above this fraction.
_GROUNDED_THRESHOLD = 0.5


# ---------------------------------------------------------------------------
# Display + summary readers
# ---------------------------------------------------------------------------


def config_display(b: Bucket) -> str:
    r"""Render a bucket as the paper's ``S1 $\to$ S2`` configuration label."""
    if b.role == "winning":
        return r"S4.6 $\to$ O4.8 (winning)"
    if b.role == "fulltext":
        return "full-text"
    s1, _, s2 = b.label.partition("_")
    return f"{_STAGE_DISPLAY.get(s1, s1)} " + r"$\to$" + f" {_STAGE_DISPLAY.get(s2, s2)}"


def load_summary(comparison_dir: Path) -> dict | None:
    """Read a Prometheus ``summary.json`` from a comparison dir; None if absent."""
    f = Path(comparison_dir) / "summary.json"
    if not f.exists():
        return None
    try:
        return json.loads(f.read_text())
    except Exception:
        return None


def wtl(pairwise_summary: dict | None) -> str | None:
    """Format a pairwise summary as ``win/tie/loss`` (None if no summary)."""
    if not pairwise_summary:
        return None
    c = pairwise_summary.get("counts", {}) or {}
    return f"{c.get('win', 0)}/{c.get('tie', 0)}/{c.get('loss', 0)}"


def supp_pct(faith_summary: dict | None) -> float | None:
    """Prometheus supported-rate screen as a percentage (None if no summary)."""
    if not faith_summary:
        return None
    r = faith_summary.get("faithfulness_rate")
    return round(r * 100, 1) if r is not None else None


# ---------------------------------------------------------------------------
# Deterministic per-DB readers
# ---------------------------------------------------------------------------


def audit_tier_counts(db: Path) -> dict:
    """Count flagged genes per audit tier from ``gene_audit_flag``.

    assign_tier writes one row per flagged gene (the highest-severity tier), so
    ``total`` is the number of flagged genes. Missing DB/table → all zeros."""
    out = {"IDENTITY": 0, "GROUNDING": 0, "BEHAVIOR": 0, "total": 0}
    if not Path(db).exists():
        return out
    con = sqlite3.connect(str(db))
    try:
        for tier, n in con.execute("SELECT tier, COUNT(*) FROM gene_audit_flag GROUP BY tier"):
            out[tier] = out.get(tier, 0) + n
            out["total"] += n
    except sqlite3.OperationalError:
        pass
    finally:
        con.close()
    return out


def narrative_outcomes(db: Path) -> dict:
    """Per-bucket narrative outcome counts via the shared discovery-aware classifier
    (substantive / refusal / parse_fail / api_refusal). A 0-discovery narrative is a
    refusal even when paraphrased into prose — see affinage.narrative_status."""
    from .narrative_status import (
        API_REFUSAL,
        PARSE_FAIL,
        REFUSAL,
        SUBSTANTIVE,
        classify_narrative,
    )

    out = {SUBSTANTIVE: 0, REFUSAL: 0, PARSE_FAIL: 0, API_REFUSAL: 0}
    if not Path(db).exists():
        return out
    con = sqlite3.connect(str(db))
    con.row_factory = sqlite3.Row
    try:
        rows = con.execute(
            """SELECT g.gene, g.cost_json, m.mechanistic_narrative AS narr,
                      (SELECT COUNT(*) FROM gene_discovery d WHERE d.gene=g.gene) AS nd
               FROM genes g JOIN gene_mechanistic_narrative m ON g.gene=m.gene"""
        ).fetchall()
    except sqlite3.OperationalError:
        return out
    finally:
        con.close()
    for r in rows:
        cj = json.loads(r["cost_json"]) if r["cost_json"] else {}
        s1 = (cj.get("stage1") or {}).get("stage1_stop_reason")
        s2 = (cj.get("stage2") or {}).get("stage2_stop_reason")
        out[classify_narrative(r["narr"], r["nd"], stage1_stop=s1, stage2_stop=s2)] += 1
    return out


def memorization_summary(db: Path) -> dict:
    """Summarize ``gene_memorization_probe`` rows.

    The wrong-corpus probe pairs gene A's identity with gene B's papers; the
    grounded fraction is (cited PMIDs that ARE in the supplied corpus)/(all cited
    PMIDs), or None when the narrative cites nothing (the model refused the
    mismatched corpus). The anti-memorization condition is *no citation outside
    the supplied corpus* --- i.e. fraction is None (refused) OR fraction == 1.0
    (fully grounded); any fraction < 1.0 means the model pulled a PMID from
    parametric memory. We therefore report ``wrong_no_memorization`` (the real
    pass) alongside the grounded/refused breakdown. Missing DB/table → zeros."""
    out = {
        "empty_refused": 0,
        "empty_total": 0,
        "wrong_total": 0,
        "wrong_no_memorization": 0,
        "wrong_memorized": 0,
        "wrong_grounded": 0,
        "wrong_refused": 0,
        "mean_grounded_fraction": None,
    }
    if not Path(db).exists():
        return out
    con = sqlite3.connect(str(db))
    try:
        rows = con.execute(
            "SELECT empty_corpus_refused, wrong_corpus_corpus_gene, "
            "wrong_corpus_grounded_fraction FROM gene_memorization_probe"
        ).fetchall()
    except sqlite3.OperationalError:
        return out
    finally:
        con.close()

    fractions: list[float] = []
    for refused, wrong_gene, frac in rows:
        if refused is not None:
            out["empty_total"] += 1
            out["empty_refused"] += int(refused)
        if wrong_gene is None:
            continue
        out["wrong_total"] += 1
        if frac is None:
            out["wrong_refused"] += 1
            out["wrong_no_memorization"] += 1  # refused → cited nothing → no memorization
        else:
            fractions.append(float(frac))
            if float(frac) >= 1.0:
                out["wrong_grounded"] += 1
                out["wrong_no_memorization"] += 1  # all citations in supplied corpus
            else:
                out["wrong_memorized"] += 1  # some cited PMID outside the corpus
    if fractions:
        out["mean_grounded_fraction"] = round(sum(fractions) / len(fractions), 3)
    return out


# ---------------------------------------------------------------------------
# tab:variant-judge
# ---------------------------------------------------------------------------


def build_variant_judge_rows(manifest: list[Bucket], cohort_dir: Path = COHORT_DIR) -> list[dict]:
    """One row per non-full-text bucket: config, Supp.%, vs-UniProt, Win-vs.

    The winning row has ``win_vs == "---"`` (it is the candidate, not an
    opponent). Full-text is excluded — it is a quality-only comparison reported
    separately, not a faithfulness configuration."""
    rows: list[dict] = []
    for b in manifest:
        if b.role == "fulltext":
            continue
        faith = load_summary(cohort_dir / faithfulness_comparison_name(b))
        vs_up = load_summary(cohort_dir / uniprot_comparison_name(b))
        win_vs = (
            None
            if b.role == "winning"
            else load_summary(cohort_dir / winning_vs_comparison_name(b))
        )
        rows.append(
            {
                "label": b.label,
                "config": config_display(b),
                "supp_pct": supp_pct(faith),
                "vs_up": wtl(vs_up),
                "win_vs": "---" if b.role == "winning" else wtl(win_vs),
            }
        )
    return rows


def _cell(v) -> str:
    return "---" if v is None else str(v)


def variant_judge_latex(rows: list[dict]) -> str:
    r"""Render the rows as the body of the ``tab:variant-judge`` tabular
    (``\toprule`` … ``\bottomrule``), ready to paste into the paper."""
    lines = [
        r"\toprule",
        r"\textbf{Stage~1 $\to$ Stage~2} & \textbf{Supp.\,\%} & "
        r"\textbf{vs.\ UP} & \textbf{Win-vs}\\",
        r"\midrule",
    ]
    for r in rows:
        supp = "---" if r["supp_pct"] is None else f"{r['supp_pct']:.1f}"
        lines.append(f"{r['config']} & {supp} & {_cell(r['vs_up'])} & {_cell(r['win_vs'])} \\\\")
    lines.append(r"\bottomrule")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Headline numbers + report writer
# ---------------------------------------------------------------------------


def winning_headline(manifest: list[Bucket], cohort_dir: Path = COHORT_DIR) -> dict:
    """Headline statistics for the winning configuration."""
    w = winning_bucket(manifest)
    faith = load_summary(cohort_dir / faithfulness_comparison_name(w))
    vs_up = load_summary(cohort_dir / uniprot_comparison_name(w))

    faith_out = None
    if faith:
        judged = faith.get("judged_claims", 0)
        counts = faith.get("counts", {}) or {}
        supported = counts.get("supported", 0)
        faith_out = {
            "judged_claims": judged,
            "supported": supported,
            "flagged": judged - supported,
            "supp_pct": supp_pct(faith),
            "defect_rate": faith.get("defect_rate"),
        }
    pair_out = None
    if vs_up:
        c = vs_up.get("counts", {}) or {}
        pair_out = {
            "n": vs_up.get("n"),
            "win": c.get("win", 0),
            "tie": c.get("tie", 0),
            "loss": c.get("loss", 0),
            "wtl": wtl(vs_up),
            "win_rate_over_decided": vs_up.get("affinage_win_rate_over_decided"),
        }
    return {
        "faithfulness": faith_out,
        "pairwise_vs_uniprot": pair_out,
        "audit": audit_tier_counts(w.db),
        "memorization": memorization_summary(w.db),
    }


def write_cohort_report(
    manifest: list[Bucket] | None = None,
    cohort_dir: Path = COHORT_DIR,
    out_dir: Path | None = None,
) -> dict:
    """Write variant_judge.csv, variant_judge.tex and cohort_stats.json into
    *out_dir* (default ``cohort_dir``). Returns the assembled stats dict."""
    if manifest is None:
        manifest = cohort_manifest()
    out_dir = Path(out_dir) if out_dir is not None else Path(cohort_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    rows = build_variant_judge_rows(manifest, cohort_dir)
    stats = {
        "winning": winning_headline(manifest, cohort_dir),
        "variant_judge": rows,
        "audit_by_bucket": {b.label: audit_tier_counts(b.db) for b in manifest},
        "outcomes_by_bucket": {b.label: narrative_outcomes(b.db) for b in manifest},
    }

    (out_dir / "variant_judge.tex").write_text(variant_judge_latex(rows))
    with (out_dir / "variant_judge.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["config", "label", "supp_pct", "vs_uniprot_wtl", "win_vs_wtl"])
        for r in rows:
            w.writerow([r["config"], r["label"], r["supp_pct"], r["vs_up"], r["win_vs"]])
    (out_dir / "cohort_stats.json").write_text(json.dumps(stats, indent=2))
    return stats
