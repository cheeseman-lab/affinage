"""The cohort bucket manifest — single source of truth for which annotation
DBs participate in the camera-ready evaluation.

A *bucket* is one "run all the way" experiment: a standard-schema annotation DB
plus the prep dir holding the corpus the model actually read. The only thing
that varies between buckets is *how the corpus was acquired* — everything
downstream (DB schema, Prometheus, figures) is identical. The manifest is read
by both the Prometheus matrix builder (``scripts/run_prometheus_all.py``) and the
Layer-3 cohort aggregator (``affinage/cohort_report.py``).

Roles
-----
``winning``   the abstract-corpus production combo (Sonnet 4.6 → Opus 4.8).
``variant``   an ablation variant (different Stage-1/Stage-2 model pairing).
``fulltext``  the full-text-corpus run (OOD: full-text cascade + 1M context).

The ``fulltext`` role is what the faithfulness axis filters out (its references
parse to paper intros, which confounds claim-level scoring); it is kept on the
pairwise-quality axis only. That filtering is a consumer decision driven by the
``role`` field — the manifest itself just enumerates buckets.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

RESULTS_ROOT = Path("results")

# UniProt function text is sourced from the genome-wide DB (the cohort/variant
# DBs do not carry gene_uniprot rows). Used as the reference for the
# pairwise-vs-UniProt axis; it is a global source, not a bucket.
UNIPROT_SOURCE_DB = RESULTS_ROOT / "affinage.db"

# The 9 ablation variants. Excludes the winning combo (s46_o48 → 100_gene.db,
# already the `winning` bucket) and the degenerate direct_* variants (no
# Stage 1, used only for the "Stage-1 load-bearing" counts).
ABLATION_VARIANTS = [
    "s46_o45",
    "s46_o46",
    "s46_o47",
    "s46_s46",
    "s46_h45",
    "s45_o48",
    "h45_o48",
    "o48_o48",
    "o48_s46",
]


@dataclass(frozen=True)
class Bucket:
    label: str
    db: Path
    prep_dir: Path
    role: str  # "winning" | "variant" | "fulltext"


def cohort_manifest(
    results_root: Path = RESULTS_ROOT,
    *,
    with_fulltext: bool = True,
    variants: list[str] = ABLATION_VARIANTS,
) -> list[Bucket]:
    """Return the ordered bucket list: winning, then variants, then (optionally)
    full-text. Paths are derived from *results_root* so tests can point at a
    temp dir."""
    prep = results_root / ".prep"
    buckets: list[Bucket] = [Bucket("winning", results_root / "100_gene.db", prep, "winning")]
    for v in variants:
        buckets.append(Bucket(v, results_root / "ablation" / f"{v}.db", prep, "variant"))
    if with_fulltext:
        buckets.append(
            Bucket(
                "fulltext",
                results_root / "cohort" / "fulltext.db",
                results_root / ".prep_fulltext",
                "fulltext",
            )
        )
    return buckets


def winning_bucket(manifest: list[Bucket]) -> Bucket:
    """The single winning bucket (raises if absent — it always must be present)."""
    return next(b for b in manifest if b.role == "winning")


def faithfulness_buckets(manifest: list[Bucket]) -> list[Bucket]:
    """Buckets eligible for the faithfulness axis — everything except full-text."""
    return [b for b in manifest if b.role != "fulltext"]


def non_winning_buckets(manifest: list[Bucket]) -> list[Bucket]:
    """Buckets that act as the opponent on the winning-vs-X pairwise axis."""
    return [b for b in manifest if b.role != "winning"]


def existing_buckets(manifest: list[Bucket]) -> list[Bucket]:
    """Buckets whose annotation DB exists on disk — for the aggregator, which
    must tolerate a partially-run cohort (e.g. full-text skipped)."""
    return [b for b in manifest if b.db.exists()]


# ---------------------------------------------------------------------------
# Comparison-directory names (single source of truth, shared by the Prometheus
# matrix builder and the Layer-3 aggregator)
# ---------------------------------------------------------------------------
# The bucket labels ("winning", "s46_o45", "fulltext") map to the established
# results/cohort/<name>/ directory names. The winning bucket's corpus is
# "abstract", hence the asymmetry in its names.


def faithfulness_comparison_name(b: Bucket) -> str:
    return "faithfulness_abstract" if b.role == "winning" else f"faithfulness_variant_{b.label}"


def uniprot_comparison_name(b: Bucket) -> str:
    if b.role == "winning":
        return "pairwise_abstract_vs_uniprot"
    if b.role == "fulltext":
        return "pairwise_fulltext_vs_uniprot"
    return f"pairwise_variant_{b.label}_vs_uniprot"


def winning_vs_comparison_name(b: Bucket) -> str:
    return (
        "pairwise_winning_vs_fulltext" if b.role == "fulltext" else f"pairwise_winning_vs_{b.label}"
    )
