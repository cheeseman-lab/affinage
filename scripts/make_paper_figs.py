"""Regenerate ICML 2026 paper figures from results/affinage.db.

Rebuilds fig1_length, fig2_recency, fig3_activities, fig4_concordance.
"""

from __future__ import annotations

import argparse
import sqlite3
from collections import Counter
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["axes.spines.top"] = False
mpl.rcParams["axes.spines.right"] = False

REPO = Path(__file__).resolve().parents[1]
DB = REPO / "results" / "affinage.db"
OUT = REPO / "paper"


def _ro(db_path: Path) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


# ---------------------------------------------------------------------------
# Fig 1 — Per-gene UniProt vs Affinage description lengths
# ---------------------------------------------------------------------------


def render_length(db_path: Path, out: Path) -> None:
    con = _ro(db_path)
    up_len = {
        r["gene"]: r["L"]
        for r in con.execute(
            "SELECT gene, COALESCE(LENGTH(function_text), 0) AS L FROM gene_uniprot"
        )
    }
    af_len = {
        r["gene"]: r["L"]
        for r in con.execute(
            "SELECT gene, COALESCE(LENGTH(mechanistic_narrative), 0) AS L FROM gene_mechanistic_narrative"
        )
    }
    n_disc = {r["gene"]: r["n"] for r in con.execute("SELECT gene, n_discoveries AS n FROM genes")}
    con.close()

    genes = sorted(set(n_disc) | set(af_len) | set(up_len))
    up = np.array([up_len.get(g, 0) for g in genes])
    af = np.array([af_len.get(g, 0) for g in genes])
    nd = np.array([n_disc.get(g, 0) for g in genes])
    # Floor zero-discovery placeholder to 0 so "no info" cases align across
    # both axes — Affinage's 47-char "No mechanistic discoveries found..."
    # placeholder is semantically equivalent to UniProt's empty function field.
    af = np.where(nd == 0, 0, af)

    no_disc_mask = nd == 0
    n_no_disc = int(no_disc_mask.sum())
    n_upgrade = int(((up < 200) & (af >= 500)).sum())
    pct_no_disc = 100 * n_no_disc / len(genes)
    pct_upgrade = 100 * n_upgrade / len(genes)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
    ax = axes[0]
    bins = np.logspace(0, 4, 50)
    ax.hist(up[up > 0], bins=bins, color="#888", alpha=0.7, label="UniProt function")
    ax.hist(af[af > 0], bins=bins, color="#3D6FB1", alpha=0.7, label="Affinage narrative")
    ax.set_xscale("log")
    ax.set_xlabel("Description length (characters)")
    ax.set_ylabel("Number of genes")
    ax.set_title("A. Per-gene description length", loc="left", fontweight="bold")
    ax.legend(frameon=False)

    ax = axes[1]
    # Map zeros to the y=1 / x=1 floor on log axes; jitter on log scale
    jit_up = np.maximum(up, 1) * (1 + 0.04 * np.random.RandomState(0).randn(len(up)))
    af_floor = np.where(af == 0, 1, af)
    jit_af = af_floor * np.exp(
        np.where(af == 0, 0.15, 0.04) * np.random.RandomState(1).randn(len(af))
    )
    ax.scatter(jit_up[~no_disc_mask], jit_af[~no_disc_mask], s=2, c="#222", alpha=0.20)
    ax.scatter(
        jit_up[no_disc_mask],
        jit_af[no_disc_mask],
        s=4,
        c="#b22222",
        alpha=0.55,
        label=f"No discoveries (n={n_no_disc:,})",
    )
    xx = np.array([1, 1e4])
    ax.plot(xx, xx, "--", color="#b22222", lw=1, label="y = x")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.5, 1e4)
    ax.set_ylim(0.5, 5e3)
    ax.set_xlabel("UniProt function length (chars)")
    ax.set_ylabel("Affinage narrative length (chars)")
    ax.set_title("B. Coverage gap relative to UniProt", loc="left", fontweight="bold")

    # Upgrade band annotation
    ax.axhspan(500, 5e3, xmin=0, xmax=np.log10(200) / np.log10(2e4), color="#f4b942", alpha=0.20)
    ax.text(
        1.3,
        2200,
        f"{n_upgrade:,} genes ({pct_upgrade:.0f}%)\nUniProt < 200 ch &\nAffinage ≥ 500 ch",
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#a07a1f", lw=0.8),
    )

    # No-discovery floor band — both Affinage and UniProt-empty land at the
    # same y=1 floor (placeholder length floored to 0).
    ax.axhspan(0.5, 1.6, color="#b22222", alpha=0.10)
    ax.text(
        35,
        0.7,
        f"{n_no_disc:,} genes ({pct_no_disc:.1f}%)\nno discoveries returned",
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#b22222", lw=0.8),
    )

    ax.legend(frameon=False, loc="lower right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(
        f"wrote {out}  (no_disc={n_no_disc} {pct_no_disc:.1f}%, "
        f"upgrade={n_upgrade} {pct_upgrade:.0f}%)"
    )


# ---------------------------------------------------------------------------
# Fig 2 — Discovery year distribution
# ---------------------------------------------------------------------------


def render_recency(db_path: Path, out: Path) -> tuple[int, int, float]:
    con = _ro(db_path)
    years: Counter[int] = Counter()
    for r in con.execute("SELECT year FROM gene_discovery WHERE year IS NOT NULL"):
        y = r["year"]
        if 1900 < y < 2100:
            years[y] += 1
    con.close()

    total = sum(years.values())
    recent = sum(c for y, c in years.items() if y >= 2020)
    pct = 100 * recent / total if total else 0.0

    yrs = sorted(years)
    yrs = [y for y in yrs if 1990 <= y <= 2026]
    counts = [years[y] for y in yrs]
    colors = ["#7f7f7f" if y < 2020 else "#b22222" for y in yrs]

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.bar(yrs, counts, color=colors, width=0.85)
    ax.set_xlim(1989, 2027)
    ax.set_xlabel("Discovery publication year")
    ax.set_ylabel("Discoveries (genome-wide)")
    ax.set_title("Distribution of discovery years", fontweight="bold")
    ax.text(
        0.97,
        0.93,
        f"≥ 2020:\n{recent:,} ({pct:.0f}%)",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=10.5,
        bbox=dict(boxstyle="round,pad=0.5", fc="white", ec="#b22222", lw=1),
    )
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (total={total:,}, ≥2020={recent:,} {pct:.1f}%)")
    return total, recent, pct


# ---------------------------------------------------------------------------
# Fig 3 — Top molecular-activity assignments
# ---------------------------------------------------------------------------


def render_activities(db_path: Path, out: Path, top_n: int = 12) -> None:
    con = _ro(db_path)
    rows = list(
        con.execute(
            """SELECT term_label, COUNT(DISTINCT gene) AS n
           FROM gene_term
           WHERE axis = 'molecular_activity' AND term_label != ''
           GROUP BY term_label ORDER BY n DESC"""
        )
    )
    con.close()

    rows = rows[:top_n]
    labels = [r["term_label"] for r in rows][::-1]
    counts = [r["n"] for r in rows][::-1]

    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    bars = ax.barh(labels, counts, color="#3D6FB1")
    for bar, c in zip(bars, counts):
        ax.text(
            bar.get_width() + max(counts) * 0.01,
            bar.get_y() + bar.get_height() / 2,
            f"{c:,}",
            va="center",
            fontsize=9.5,
        )
    ax.set_xlabel("Genes with assignment")
    ax.set_title("Top molecular-activity assignments", fontweight="bold")
    ax.set_xlim(0, max(counts) * 1.15)
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (top label: {labels[-1]} = {counts[-1]:,})")


# ---------------------------------------------------------------------------
# Fig 4 — UniProt × Affinage concordance (with proper heatmap)
# ---------------------------------------------------------------------------


def load_concordance(db_path: Path) -> dict[tuple[str, str], int]:
    con = _ro(db_path)
    discoveries = {
        row["gene"]: row["n_discoveries"]
        for row in con.execute("SELECT gene, n_discoveries FROM genes")
    }
    uniprot_len: dict[str, int] = {}
    for row in con.execute(
        "SELECT gene, COALESCE(LENGTH(function_text), 0) AS L FROM gene_uniprot"
    ):
        uniprot_len[row["gene"]] = row["L"]
    con.close()

    counts: dict[tuple[str, str], int] = {}
    for gene, n_disc in discoveries.items():
        L = uniprot_len.get(gene, 0)
        bucket = "empty" if L == 0 else ("sparse" if L < 200 else "rich")
        outcome = "narrative" if (n_disc or 0) > 0 else "no_disc"
        counts[(bucket, outcome)] = counts.get((bucket, outcome), 0) + 1
    return counts


def render_concordance(counts: dict[tuple[str, str], int], out: Path) -> None:
    rows = ["empty", "sparse", "rich"]
    cols = ["no_disc", "narrative"]
    grid = np.array([[counts.get((r, c), 0) for c in cols] for r in rows])
    total = grid.sum()
    pct = grid / total * 100

    row_labels = ["UP empty\n(0 ch)", "UP sparse\n(<200 ch)", "UP rich\n(≥200 ch)"]
    col_labels = ["Affinage:\nno discoveries", "Affinage:\nnarrative produced"]

    fig, ax = plt.subplots(figsize=(7, 5))

    # sqrt-scaled magnitude background so big cells read big
    norm_vals = np.sqrt(grid)
    vmax = norm_vals.max()
    ax.imshow(norm_vals, cmap="Blues", vmin=0, vmax=vmax)

    # Choose text color for contrast against the heat
    for i in range(len(rows)):
        for j in range(len(cols)):
            shade = norm_vals[i, j] / vmax if vmax > 0 else 0
            color = "white" if shade > 0.55 else "#1a1a1a"
            ax.text(
                j,
                i,
                f"{grid[i, j]:,}\n({pct[i, j]:.1f}%)",
                ha="center",
                va="center",
                fontsize=14,
                color=color,
                fontweight="bold",
            )

    # Highlight key cells
    ax.add_patch(
        plt.Rectangle((0.5, -0.5), 1, 1, fill=False, edgecolor="#2ca02c", linewidth=3)
    )  # win
    ax.add_patch(
        plt.Rectangle((-0.5, 1.5), 1, 1, fill=False, edgecolor="#b22222", linewidth=3)
    )  # limitation

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(col_labels, fontsize=12)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(row_labels, fontsize=12)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Concordance with UniProt curated function", fontsize=15, pad=14, weight="bold")

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DB)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument("--only", nargs="+", choices=["fig1", "fig2", "fig3", "fig4"], default=None)
    args = ap.parse_args()

    targets = set(args.only or ["fig1", "fig2", "fig3", "fig4"])
    if "fig1" in targets:
        render_length(args.db, args.out_dir / "fig1_length.png")
    if "fig2" in targets:
        render_recency(args.db, args.out_dir / "fig2_recency.png")
    if "fig3" in targets:
        render_activities(args.db, args.out_dir / "fig3_activities.png")
    if "fig4" in targets:
        counts = load_concordance(args.db)
        rows = ["empty", "sparse", "rich"]
        cols = ["no_disc", "narrative"]
        print("Concordance crosstab (UniProt length × Affinage outcome):")
        for r in rows:
            for c in cols:
                print(f"  {r:>6s} × {c:>10s}: {counts.get((r, c), 0):,}")
        print(f"  total: {sum(counts.values()):,}")
        render_concordance(counts, args.out_dir / "fig4_concordance.png")


if __name__ == "__main__":
    main()
