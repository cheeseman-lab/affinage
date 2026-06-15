"""Tier-1 deterministic comparison across model-sweep variants — free, no GPU.

Reads each variant DB (results/ablation/*.db, plus the canonical results/100_gene.db
as s46_o48) and emits a per-variant table: outcome taxonomy (substantive / refusal /
parse-fail), R1-R10 flag counts (with R7 broken out), coverage ratio, median length,
and cost. Also computes the COMMON pass-set (intersection of substantive genes across
variants) — the fair set on which the Tier-2 Prometheus comparator should be run.

This tier screens the field for $0; only the variants that pass it go to GPU judging.

  python scripts/compare_ablation.py                       # all results/ablation/*.db + canonical
  python scripts/compare_ablation.py --dbs a.db b.db       # explicit set
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import re
import sqlite3
import statistics
from pathlib import Path

from affinage.audit_detect import detect_flags

from affinage.narrative_status import (
    API_REFUSAL,
    PARSE_FAIL,
    SUBSTANTIVE,
    classify_narrative,
)


def coverage_from_raw(stage2_raw: str, n_disc: int) -> float | None:
    """Distinct in-range [#idx] discovery citations in the raw Stage-2 output / n_disc.
    None when there are no discoveries (coverage undefined)."""
    if n_disc <= 0:
        return None
    idxs = {int(x) for x in re.findall(r"#\s*(\d+)", stage2_raw or "") if 0 <= int(x) < n_disc}
    return len(idxs) / n_disc


def common_pass_set(per_variant_substantive: dict[str, set[str]]) -> set[str]:
    """Intersection of the substantive-narrative gene sets across all variants."""
    sets = list(per_variant_substantive.values())
    if not sets:
        return set()
    out = set(sets[0])
    for s in sets[1:]:
        out &= s
    return out


def _variant_label(db: Path) -> str:
    if db.name == "100_gene.db":
        return "s46_o48"  # the canonical run is the Sonnet 4.6 → Opus 4.8 variant
    return db.stem


def summarize_variant(db: Path) -> dict:
    """Per-variant deterministic summary + the set of substantive genes."""
    con = sqlite3.connect(db)
    con.row_factory = sqlite3.Row
    subst, refusal, parsefail, api = 0, 0, 0, 0
    lengths, covs, total_usd = [], [], 0.0
    substantive_genes: set[str] = set()
    for r in con.execute(
        """SELECT g.gene, g.cost_json, g.stage2_raw, m.mechanistic_narrative AS narr,
                  LENGTH(m.mechanistic_narrative) AS n,
                  (SELECT COUNT(*) FROM gene_discovery d WHERE d.gene=g.gene) AS nd
           FROM genes g JOIN gene_mechanistic_narrative m ON g.gene=m.gene"""
    ).fetchall():
        cj = json.loads(r["cost_json"]) if r["cost_json"] else {}
        total_usd += cj.get("total_usd") or 0.0
        s1stop = (cj.get("stage1") or {}).get("stage1_stop_reason")
        s2stop = (cj.get("stage2") or {}).get("stage2_stop_reason")
        # Shared, discovery-aware classifier: a narrative resting on 0 discoveries
        # is a refusal even when a weaker Stage-2 model paraphrases the canonical
        # refusal stub into prose (see affinage/narrative_status).
        status = classify_narrative(r["narr"], r["nd"], stage1_stop=s1stop, stage2_stop=s2stop)
        if status == API_REFUSAL:
            api += 1
        elif status == SUBSTANTIVE:
            subst += 1
            substantive_genes.add(r["gene"])
            lengths.append(r["n"])
            c = coverage_from_raw(r["stage2_raw"], r["nd"])
            if c is not None and r["nd"] >= 10:
                covs.append(c)
        elif status == PARSE_FAIL:
            parsefail += 1
        else:
            refusal += 1
    con.close()

    # Audit each variant exactly as scripts/detect_audit_flags.py does — prep-based
    # context only, NO genome UniProt DB. Using the genome DB as context lets R5
    # (refusal-but-UniProt-rich) fire on the sparse-gene refusals, which inflated
    # the per-variant flag counts (~12 for the winning combo) far above the real
    # cohort audit (3) and made fig3 Panel B inconsistent with the audit elsewhere.
    flags = detect_flags(db)
    rule_counts: collections.Counter = collections.Counter()
    for f in flags:
        for rule in f["Rules_Fired"].split(","):
            rule_counts[rule] += 1

    return {
        "variant": _variant_label(db),
        "n": subst + refusal + parsefail + api,
        "substantive": subst,
        "refusal": refusal,
        "parse_fail": parsefail,
        "api_refusal": api,
        "flagged": len(flags),
        "R7": rule_counts.get("R7", 0),
        "rule_counts": dict(sorted(rule_counts.items())),
        "median_len": int(statistics.median(lengths)) if lengths else 0,
        "median_coverage": round(statistics.median(covs), 3) if covs else None,
        "cost_usd": round(total_usd, 2),
        "substantive_genes": substantive_genes,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dbs", nargs="+", type=Path, help="explicit variant DBs")
    ap.add_argument("--ablation-dir", type=Path, default=Path("results/ablation"))
    ap.add_argument("--include-canonical", action="store_true", default=True)
    ap.add_argument("--out", type=Path, default=Path("results/ablation/comparison.csv"))
    args = ap.parse_args()

    dbs = list(args.dbs) if args.dbs else sorted(args.ablation_dir.glob("*.db"))
    canonical = Path("results/100_gene.db")
    if args.include_canonical and canonical.exists() and canonical not in dbs:
        dbs.append(canonical)
    if not dbs:
        raise SystemExit("no variant DBs found")

    summaries = [summarize_variant(db) for db in dbs]
    summaries.sort(key=lambda s: (s["flagged"], -s["substantive"]))

    hdr = (
        f"{'variant':12s} {'subst':>5} {'refus':>5} {'pfail':>5} {'flag':>4} "
        f"{'R7':>3} {'cov':>5} {'len':>5} {'$':>7}  rules"
    )
    print(hdr)
    print("-" * len(hdr))
    for s in summaries:
        cov = f"{s['median_coverage']:.0%}" if s["median_coverage"] is not None else "—"
        rules = ",".join(f"{k}:{v}" for k, v in s["rule_counts"].items())
        print(
            f"{s['variant']:12s} {s['substantive']:>5} {s['refusal']:>5} "
            f"{s['parse_fail']:>5} {s['flagged']:>4} {s['R7']:>3} {cov:>5} "
            f"{s['median_len']:>5} {s['cost_usd']:>7.2f}  {rules}"
        )

    common = common_pass_set({s["variant"]: s["substantive_genes"] for s in summaries})
    print(
        f"\nCommon pass-set (substantive in ALL {len(summaries)} variants): "
        f"{len(common)} genes — the fair Tier-2 evaluation set"
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "variant",
                "n",
                "substantive",
                "refusal",
                "parse_fail",
                "api_refusal",
                "flagged",
                "R7",
                "median_coverage",
                "median_len",
                "cost_usd",
                "rule_counts",
            ]
        )
        for s in summaries:
            w.writerow(
                [
                    s["variant"],
                    s["n"],
                    s["substantive"],
                    s["refusal"],
                    s["parse_fail"],
                    s["api_refusal"],
                    s["flagged"],
                    s["R7"],
                    s["median_coverage"],
                    s["median_len"],
                    s["cost_usd"],
                    json.dumps(s["rule_counts"]),
                ]
            )
    (args.out.parent / "common_pass_set.txt").write_text("\n".join(sorted(common)) + "\n")
    print(f"wrote {args.out} + common_pass_set.txt")


if __name__ == "__main__":
    main()
