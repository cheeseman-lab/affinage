"""Render the two-stage pipeline schematic (paper Fig 0).

Disambiguates the two LLM *stages* (extraction vs synthesis) from the QC
structure, by making the per-gene flow and the artifact that passes BETWEEN the
stages (the timeline) explicit. Writes paper/fig0_pipeline.png to match the
paper's ../figN_*.png include convention.

    python scripts/make_pipeline_fig.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "paper" / "fig0_pipeline.png"

# (label, sublabel, facecolor, edgecolor) — color encodes kind:
#   blue = deterministic retrieval, orange/green = the two LLM stages,
#   grey = deterministic QC, slate = output.
STAGES = [
    ("Literature", "PubMed +\nEurope PMC", "#eef2f7", "#9aa7b5"),
    (
        "Stage 0 · Retrieval",
        "[Title] search → precision layer:\ncatalog drop · alias filter ·\nspecificity rank",
        "#dbeafe",
        "#3b82f6",
    ),
    ("Stage 1 · Extraction", "Sonnet\ncorpus → timeline", "#ffedd5", "#f97316"),
    ("Stage 2 · Synthesis", "Opus\ntimeline → narrative", "#dcfce7", "#22c55e"),
    (
        "R1–R10 audit",
        "deterministic concordance\n(regression tripwire,\nnot a quality gate)",
        "#f3f4f6",
        "#9ca3af",
    ),
    ("Record", "SQLite ·\nREST/MCP API ·\nviewer", "#e2e8f0", "#64748b"),
]

# Artifact flowing along each arrow (between box i and i+1).
ARTIFACTS = [
    "",
    "corpus:\nranked abstracts",
    "TIMELINE:\nPMID-anchored\ndiscoveries + confidence",
    "NARRATIVE\n+ teleology\n+ mechanism profile",
    "",
]


def main() -> None:
    n = len(STAGES)
    fig, ax = plt.subplots(figsize=(13.5, 3.6))
    ax.set_xlim(0, n)
    ax.set_ylim(0, 3)
    ax.axis("off")

    bw, bh, y = 0.86, 1.15, 1.55  # box width, height, vertical center
    centers = []
    for i, (label, sub, fc, ec) in enumerate(STAGES):
        x = i + 0.5
        centers.append(x)
        ax.add_patch(
            FancyBboxPatch(
                (x - bw / 2, y - bh / 2),
                bw,
                bh,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                linewidth=1.8,
                facecolor=fc,
                edgecolor=ec,
            )
        )
        ax.text(x, y + 0.30, label, ha="center", va="center", fontsize=9.5, fontweight="bold")
        ax.text(x, y - 0.18, sub, ha="center", va="center", fontsize=7.2, color="#334155")

    # arrows + artifact labels between consecutive boxes
    for i in range(n - 1):
        x0, x1 = centers[i] + bw / 2, centers[i + 1] - bw / 2
        ax.add_patch(
            FancyArrowPatch(
                (x0, y),
                (x1, y),
                arrowstyle="-|>",
                mutation_scale=16,
                linewidth=1.6,
                color="#475569",
            )
        )
        if ARTIFACTS[i]:
            ax.text(
                (x0 + x1) / 2,
                y - bh / 2 - 0.42,
                ARTIFACTS[i],
                ha="center",
                va="top",
                fontsize=6.6,
                style="italic",
                color="#64748b",
            )

    # bracket over the two LLM stages (the source of the stage-vs-pass confusion)
    lo, hi = centers[2] - bw / 2, centers[3] + bw / 2
    yb = y + bh / 2 + 0.22
    ax.plot([lo, lo, hi, hi], [yb - 0.08, yb, yb, yb - 0.08], color="#475569", linewidth=1.2)
    ax.text(
        (lo + hi) / 2,
        yb + 0.08,
        "two-stage LLM annotation (single pass)",
        ha="center",
        va="bottom",
        fontsize=8,
        fontweight="bold",
        color="#334155",
    )

    fig.tight_layout()
    fig.savefig(OUT, dpi=200, bbox_inches="tight")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
