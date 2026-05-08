"""Run the deterministic post-pass concordance rules (R4–R9) across
every gene in the database and write the result to:
  - the `gene_audit_flag` table in `results/affinage.db`
    (read by the live web service to render audit-flag chips + banners)
  - `results/audit_flags.csv` as a debug-friendly export

This is a pure-Python, regex- and SQL-only detector. It uses no LLM at
any stage. Output is fully reproducible from `results/affinage.db` plus
the `results/.g2p_pmids/` cache populated by the structural-QC layer.

Output columns:
  Gene,Tier,Verdict,Subtype,UniProt_Band,Issue,Rules_Fired

  Tier        ∈ {1_REWRITE, 2_RERUN, 3_ALT_PRODUCT, 5_MIXED}
  Verdict     human-readable tier label
  Subtype     ∈ {alias_collision, cross_species_homonym, paralog,
                 alt_product, recall_miss}
  UniProt_Band ∈ {empty, sparse, medium, rich}
  Rules_Fired ; -separated list of R-rule IDs that triggered

Run:
  python scripts/detect_audit_flags.py [--db results/affinage.db]
"""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
from pathlib import Path

from affinage import audit_rules
from affinage.db import replace_audit_flags

REPO = Path(__file__).resolve().parents[1]
DEFAULT_DB = REPO / "results" / "affinage.db"
DEFAULT_OUT = REPO / "results" / "audit_flags.csv"
G2P_DIR = REPO / "results" / ".g2p_pmids"
HGNC_LIST = REPO / "genes.txt"


def _band(n: int) -> str:
    if n == 0:
        return "empty"
    if n < 200:
        return "sparse"
    if n < 1000:
        return "medium"
    return "rich"


def _load_g2p(gene: str) -> set[str]:
    """Read the curated gene2pubmed PMID set for a gene from the disk
    cache populated by the structural-QC layer. Returns an empty set
    if the gene was not probed."""
    f = G2P_DIR / f"{gene}.json"
    if not f.exists():
        return set()
    try:
        return set(map(str, json.loads(f.read_text())))
    except Exception:
        return set()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    con.row_factory = sqlite3.Row

    # Two universes:
    #   `annotated`  — genes Affinage produced a mechanistic_narrative for
    #   `hgnc`       — full HGNC protein-coding symbol list (genes.txt)
    # R4/R6 use `hgnc` so we can tell whether a "named" symbol denotes
    # a real different gene (paralog drift) or a non-canonical synonym
    # of the same gene (e.g. previous symbol).
    annotated = {r["gene"] for r in con.execute("SELECT gene FROM gene_mechanistic_narrative").fetchall()}
    if HGNC_LIST.exists():
        hgnc = {ln.strip().upper() for ln in HGNC_LIST.read_text().splitlines() if ln.strip()}
    else:
        hgnc = annotated

    # Aliases per gene — used for R4.
    aliases_by_gene: dict[str, list[str]] = {}
    for r in con.execute("SELECT gene, alias FROM gene_hgnc_alias").fetchall():
        aliases_by_gene.setdefault(r["gene"], []).append(r["alias"])

    # Per-gene narrative-cited PMID set — used for R9.
    narrative_pmids: dict[str, set[str]] = {}
    for r in con.execute("SELECT gene, pmid FROM discovery_pmid").fetchall():
        narrative_pmids.setdefault(r["gene"], set()).add(str(r["pmid"]))

    rows_out: list[dict[str, str]] = []
    n_scanned = 0

    for gene_row in con.execute(
        """
        SELECT n.gene AS gene,
               n.mechanistic_narrative AS narrative,
               COALESCE(LENGTH(u.function_text), 0) AS up_chars
        FROM gene_mechanistic_narrative n
        LEFT JOIN gene_uniprot u ON u.gene = n.gene
        ORDER BY n.gene
        """
    ).fetchall():
        n_scanned += 1
        gene = gene_row["gene"]
        text = gene_row["narrative"] or ""
        up_chars = gene_row["up_chars"]

        flags: list[audit_rules.Flag] = []
        for f in (
            audit_rules.r4_alias_collision(gene, text, aliases_by_gene.get(gene, []), hgnc),
            audit_rules.r5_cross_species(gene, text),
            audit_rules.r6_paralog_opener(gene, text, aliases_by_gene.get(gene, []), hgnc),
            audit_rules.r7_alt_product(gene, text),
            audit_rules.r8_refusal_missed(gene, text, up_chars),
            audit_rules.r9_narrative_corpus_disjoint(
                gene, narrative_pmids.get(gene, set()), _load_g2p(gene)
            ),
        ):
            if f is not None:
                flags.append(f)

        tier, label, subtype = audit_rules.assign_tier(flags)
        if not tier:
            continue

        # Build a one-line issue summary from the firing rules.
        issue = "; ".join(f"{f.rule}: {f.detail}" for f in flags)
        rules_fired = ",".join(sorted({f.rule for f in flags}))

        rows_out.append(
            {
                "Gene": gene,
                "Tier": tier,
                "Verdict": label,
                "Subtype": subtype,
                "UniProt_Band": _band(up_chars),
                "Rules_Fired": rules_fired,
                "Issue": issue,
            }
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "Gene",
                "Tier",
                "Verdict",
                "Subtype",
                "UniProt_Band",
                "Rules_Fired",
                "Issue",
            ],
        )
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    db_rows = [
        {
            "gene": r["Gene"],
            "tier": r["Tier"],
            "verdict": r["Verdict"],
            "subtype": r["Subtype"],
            "uniprot_band": r["UniProt_Band"],
            "rules_fired": r["Rules_Fired"],
            "issue": r["Issue"],
        }
        for r in rows_out
    ]
    replace_audit_flags(db_rows, db_path=args.db)

    by_tier: dict[str, int] = {}
    for r in rows_out:
        by_tier[r["Tier"]] = by_tier.get(r["Tier"], 0) + 1

    print(f"Scanned {n_scanned:,} genes; flagged {len(rows_out):,} for review.")
    for t in sorted(by_tier):
        print(f"  {t:20s}  {by_tier[t]}")
    print(f"Wrote {args.out}")
    print(f"Refreshed gene_audit_flag in {args.db} ({len(db_rows):,} rows)")


if __name__ == "__main__":
    main()
