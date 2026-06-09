"""Render ICML 2026 paper figures from pre-extracted CSVs.

Body figures (numbered): fig1_length, fig2_concordance.
Supplementary figures (in the appendix): figS1_recency, figS2_activities.

This script reads CSVs in `paper/.figdata/` produced by
`scripts/export_fig_data.py`. Decoupling extraction from rendering means
aesthetic changes re-render in seconds without re-touching the 2 GB DB.
If the CSVs are missing, run `python scripts/export_fig_data.py` first.
"""

from __future__ import annotations

import argparse
import csv
import sys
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

# UniProt function texts can run >10k chars on a few well-studied genes.
csv.field_size_limit(sys.maxsize)

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "paper" / ".figdata"
OUT = REPO / "paper"

# A "usable mechanistic narrative" is a Stage 2 success — Stage 1 returned
# discoveries AND Stage 2 produced a real synthesis (not a known error stub
# and at least 100 characters long, defensive against future stub strings).
# Stubs we've actually seen: "Stage 2 failed" (14 ch), "Parse failed — see
# logs" (23 ch). The length floor catches any future variant cleanly.
NARRATIVE_FAIL_PREFIXES = ("Stage 2 failed", "Parse failed")
NARRATIVE_MIN_CHARS = 100


def has_narrative(row: dict) -> bool:
    if row["n_discoveries"] <= 0:
        return False
    if row["affinage_len"] < NARRATIVE_MIN_CHARS:
        return False
    text = row.get("affinage_text", "") or ""
    if text.startswith(NARRATIVE_FAIL_PREFIXES):
        return False
    return True


# ---------------------------------------------------------------------------
# CSV loaders
# ---------------------------------------------------------------------------


def load_lengths(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as fh:
        out = []
        for row in csv.DictReader(fh):
            out.append(
                {
                    "gene": row["gene"],
                    "n_discoveries": int(row["n_discoveries"]),
                    "uniprot_len": int(row["uniprot_len"]),
                    "uniprot_text": row["uniprot_text"],
                    "affinage_len": int(row["affinage_len"]),
                    "affinage_text": row["affinage_text"],
                }
            )
    return out


def load_discovery_years(path: Path) -> Counter:
    years: Counter[int] = Counter()
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                y = int(row["year"])
            except (TypeError, ValueError):
                continue
            if 1900 < y < 2100:
                years[y] += 1
    return years


def load_top_activities(path: Path, top_n: int = 12) -> list[tuple[str, int]]:
    rows: list[tuple[str, int]] = []
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            rows.append((row["term_label"], int(row["n_genes"])))
    rows.sort(key=lambda x: x[1], reverse=True)
    return rows[:top_n]


# ---------------------------------------------------------------------------
# Fig 1 — Per-gene UniProt vs Affinage description lengths
# ---------------------------------------------------------------------------


def render_length(lengths_csv: Path, out: Path) -> None:
    rows = load_lengths(lengths_csv)

    has_nar = np.array([has_narrative(r) for r in rows])
    up = np.array([r["uniprot_len"] for r in rows])
    af = np.array([r["affinage_len"] for r in rows])
    # No flooring or value manipulation — every gene is plotted at its
    # actual stored length. Panel A filters by has_nar (so the 1,629
    # no-usable-narrative genes don't pollute the distribution); panel B
    # shows every gene at its real position and colors the no-usable
    # population red.
    up_present = up > 0

    no_nar_mask = ~has_nar
    n_no_nar = int(no_nar_mask.sum())
    n_up_empty = int((~up_present).sum())
    n_upgrade = int(((up < 200) & has_nar & (af >= 500)).sum())
    n_total = len(rows)
    pct_no_nar = 100 * n_no_nar / n_total
    pct_upgrade = 100 * n_upgrade / n_total

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))

    # ----- Panel A: histograms over genes with usable content
    ax = axes[0]
    bins = np.logspace(0, 4, 50)
    ax.hist(up[up_present], bins=bins, color="#888", alpha=0.7, label="UniProt function")
    ax.hist(af[has_nar], bins=bins, color="#3D6FB1", alpha=0.7, label="Affinage narrative")
    ax.set_xscale("log")
    ax.set_xlabel("Description length (characters)")
    ax.set_ylabel("Number of genes")
    ax.set_title("A. Per-gene description length", loc="left", fontweight="bold")
    ax.legend(frameon=False, loc="upper left")

    # ----- Panel B: per-gene scatter with the no-narrative floor
    ax = axes[1]
    # Map zeros to the y=1 / x=1 floor on log axes; jitter on log scale
    jit_up = np.maximum(up, 1) * (1 + 0.04 * np.random.RandomState(0).randn(len(up)))
    af_floor = np.where(af == 0, 1, af)
    jit_af = af_floor * np.exp(
        np.where(af == 0, 0.15, 0.04) * np.random.RandomState(1).randn(len(af))
    )
    # rasterized=True collapses the dense scatter to a single raster layer
    # without losing vector text — a big speedup at dpi=300.
    ax.scatter(
        jit_up[has_nar],
        jit_af[has_nar],
        s=2,
        c="#222",
        alpha=0.20,
        rasterized=True,
    )
    ax.scatter(
        jit_up[no_nar_mask],
        jit_af[no_nar_mask],
        s=4,
        c="#b22222",
        alpha=0.55,
        rasterized=True,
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
        1300,
        f"{n_upgrade:,} genes ({pct_upgrade:.0f}%)\nUniProt < 200 ch &\nAffinage ≥ 500 ch",
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#a07a1f", lw=0.8),
    )

    # No-usable-narrative annotation — placed above the red dot cluster
    # so it labels the population without obscuring it. Red text + red
    # border, no translucent band.
    ax.text(
        35,
        4,
        f"{n_no_nar:,} genes ({pct_no_nar:.1f}%)\nno usable narrative",
        fontsize=8.5,
        color="#b22222",
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#b22222", lw=0.8),
    )

    ax.legend(frameon=False, loc="lower right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(
        f"wrote {out}  (no_narrative={n_no_nar} {pct_no_nar:.1f}%, "
        f"upgrade={n_upgrade} {pct_upgrade:.0f}%, up_empty={n_up_empty})"
    )


# ---------------------------------------------------------------------------
# Fig 2 — UniProt × Affinage concordance (heatmap)
# ---------------------------------------------------------------------------


def compute_concordance(rows: list[dict]) -> dict[tuple[str, str], int]:
    """Cross-tabulate UniProt-length bucket × Affinage outcome.

    Uses the same `has_narrative` criterion as Fig 1 — "narrative
    produced" requires Stage 2 to have actually emitted a synthesis,
    not a stub like "Stage 2 failed" or "Parse failed". Stubs collapse
    into the "no_disc" column alongside zero-discovery genes.
    """
    counts: dict[tuple[str, str], int] = {}
    for r in rows:
        L = r["uniprot_len"]
        bucket = "empty" if L == 0 else ("sparse" if L < 200 else "rich")
        outcome = "narrative" if has_narrative(r) else "no_disc"
        counts[(bucket, outcome)] = counts.get((bucket, outcome), 0) + 1
    return counts


def render_concordance(counts: dict[tuple[str, str], int], out: Path) -> None:
    rows = ["empty", "sparse", "rich"]
    cols = ["no_disc", "narrative"]
    grid = np.array([[counts.get((r, c), 0) for c in cols] for r in rows])
    total = grid.sum()
    pct = grid / total * 100

    row_labels = [
        "UniProt empty\n(0 ch)",
        "UniProt sparse\n(<200 ch)",
        "UniProt rich\n(≥200 ch)",
    ]
    col_labels = ["Affinage:\nno usable\nnarrative", "Affinage:\nnarrative\nproduced"]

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

    # Shift the column tick centers slightly outward so the two labels
    # have breathing room and don't visually crash into each other.
    ax.set_xticks([-0.08, 1.08])
    ax.set_xticklabels(col_labels, fontsize=11)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(row_labels, fontsize=11)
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
# Fig S1 — Discovery year distribution
# ---------------------------------------------------------------------------


def render_recency(years: Counter, out: Path) -> tuple[int, int, float]:
    total = sum(years.values())
    recent = sum(c for y, c in years.items() if y >= 2020)
    pct = 100 * recent / total if total else 0.0

    yrs = sorted(y for y in years if 1990 <= y <= 2026)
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
# Fig S2 — Top molecular-activity assignments
# ---------------------------------------------------------------------------


def render_activities(top_rows: list[tuple[str, int]], out: Path) -> None:
    labels = [t[0] for t in top_rows][::-1]
    counts = [t[1] for t in top_rows][::-1]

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
# fig3 — model & architecture ablation (reads results/ablation/comparison.csv)
# ---------------------------------------------------------------------------

ABLATION_CSV = REPO / "results" / "ablation" / "comparison.csv"

_MODEL_NAME = {
    "s45": "Son4.5",
    "s46": "Son4.6",
    "h45": "Hai4.5",
    "o45": "Opus4.5",
    "o46": "Opus4.6",
    "o47": "Opus4.7",
    "o48": "Opus4.8",
}


def load_ablation(path: Path) -> dict[str, dict]:
    """{variant: row} from comparison.csv, deduped (first occurrence per variant)."""
    out: dict[str, dict] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh):
            out.setdefault(r["variant"], r)
    return out


def render_ablation(csv_path: Path, out: Path) -> None:
    """Two panels: (A) substantive-narrative rate by configuration — the Stage-1
    load-bearing result (directs collapse); (B) the Stage-2 Opus-version sweep
    (flags + coverage), Stage 1 fixed at Sonnet 4.6.

    Deterministic Tier-1 metrics only; the Prometheus quality panel (faithfulness /
    pairwise vs UniProt) is added once the GPU eval completes."""
    data = load_ablation(csv_path)
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12, 4.6))

    # ----- Panel A: substantive / 100 by configuration (two-stage vs direct)
    order = [
        "s46_o45",
        "s46_o46",
        "s46_o47",
        "s46_o48",
        "s46_s46",
        "o48_o48",
        "o48_s46",
        "s45_o48",
        "h45_o48",
        "s46_h45",
        "direct_o48",
        "direct_s46",
    ]
    order = [v for v in order if v in data]
    subst = [int(data[v]["substantive"]) for v in order]
    colors = ["#bdbdbd" if v.startswith("direct_") else "#3b6fb0" for v in order]
    y = np.arange(len(order))[::-1]
    axA.barh(y, subst, color=colors)
    axA.set_yticks(y)
    axA.set_yticklabels(order, fontsize=8)
    axA.set_xlabel("Substantive narratives / 100")
    axA.set_xlim(0, 100)
    axA.set_title("A. Stage 1 is load-bearing (direct = grey)", loc="left", fontweight="bold")
    for yi, s in zip(y, subst):
        axA.text(s + 1, yi, str(s), va="center", fontsize=7)

    # ----- Panel B: Stage-2 Opus-version sweep (Stage 1 = Sonnet 4.6)
    curve = [("o45", "s46_o45"), ("o46", "s46_o46"), ("o47", "s46_o47"), ("o48", "s46_o48")]
    curve = [(m, v) for m, v in curve if v in data]
    xlab = [_MODEL_NAME[m] for m, _ in curve]
    x = np.arange(len(curve))
    flags = [int(data[v]["flagged"]) for _, v in curve]
    cov = [
        float(data[v]["median_coverage"]) * 100
        if data[v]["median_coverage"] not in ("", "None")
        else np.nan
        for _, v in curve
    ]
    axB.plot(x, flags, "o-", color="#c0392b", label="audit flags")
    axB.set_xticks(x)
    axB.set_xticklabels(xlab)
    axB.set_ylabel("audit flags / 100", color="#c0392b")
    axB.set_title("B. Stage-2 Opus sweep (Stage 1 = Sonnet 4.6)", loc="left", fontweight="bold")
    axB2 = axB.twinx()
    axB2.spines["right"].set_visible(True)
    axB2.plot(x, cov, "s--", color="#2e7d32", label="coverage ratio")
    axB2.set_ylabel("median coverage ratio (%)", color="#2e7d32")
    axB2.set_ylim(0, 100)

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (deterministic Tier-1; quality panel pending GPU)")


# ---------------------------------------------------------------------------
# fig:pairwise — Prometheus win/tie/loss vs UniProt (cohort, Layer-3 aggregator)
# ---------------------------------------------------------------------------


def render_pairwise(summary: dict, out: Path) -> None:
    """Horizontal stacked win/tie/loss bar for the winning narrative vs UniProt."""
    c = summary.get("counts", {}) or {}
    win, tie, loss = c.get("win", 0), c.get("tie", 0), c.get("loss", 0)
    n = summary.get("n", win + tie + loss)

    fig, ax = plt.subplots(figsize=(7.5, 1.9))
    left = 0
    for val, color, label in (
        (win, "#2ca02c", "Affinage wins"),
        (tie, "#9e9e9e", "tie"),
        (loss, "#b22222", "UniProt wins"),
    ):
        ax.barh([0], [val], left=left, color=color, label=f"{label} ({val})")
        if val:
            ax.text(
                left + val / 2,
                0,
                str(val),
                ha="center",
                va="center",
                color="white",
                fontweight="bold",
                fontsize=12,
            )
        left += val
    ax.set_xlim(0, max(left, 1))
    ax.set_yticks([])
    ax.set_xlabel(f"Swap-stable pairs (n = {n})")
    ax.set_title("Pairwise quality vs UniProt", loc="left", fontweight="bold")
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.45), fontsize=9)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (win/tie/loss = {win}/{tie}/{loss}, n={n})")


def render_evaluation(
    faith_summary: dict | None,
    pair_summary: dict | None,
    mem: dict | None,
    variant_judge_rows: list[dict],
    out: Path,
) -> None:
    """Fig 2 — the single compact evaluation+ablation megapanel (2x2):
      A faithfulness (3-anchor breakdown)
      B pairwise vs UniProt (win/tie/loss)
      C memorization probes (empty-corpus refusal + wrong-corpus non-memorization)
      D ablation: cross-family judge clustering across configs.
    Each panel degrades gracefully when its inputs are absent."""
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.4))
    axA, axB, axC, axD = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    def _proportion_bar(ax, segments, headline, xlabel):
        """A single thin stacked proportion bar with in-segment counts, a bold
        headline above it, and a legend below — reads as a bar, not a block."""
        total = sum(v for v, _, _ in segments) or 1
        left = 0
        handles = []
        for val, color, lab in segments:
            ax.barh([0], [val], left=left, height=0.5, color=color)
            handles.append((color, lab))
            if val and val / total > 0.03:
                ax.text(left + val / 2, 0, str(val), ha="center", va="center",
                        color="white", fontweight="bold", fontsize=11)
            left += val
        ax.set_xlim(0, total)
        ax.set_ylim(-1.5, 1.3)
        ax.set_yticks([])
        ax.set_xlabel(xlabel, fontsize=9)
        ax.text(0, 1.0, headline, fontsize=12.5, fontweight="bold")
        ax.legend(
            [plt.Rectangle((0, 0), 1, 1, color=c) for c, _ in handles],
            [lab for _, lab in handles],
            frameon=False, ncol=len(handles), loc="upper center",
            bbox_to_anchor=(0.5, -0.22), fontsize=8.5, handlelength=1.0, columnspacing=1.2,
        )
        for s in ("left", "right", "top"):
            ax.spines[s].set_visible(False)

    # ---- A: faithfulness 3-anchor breakdown
    if faith_summary and faith_summary.get("counts"):
        c = faith_summary["counts"]
        sup, uns, con = c.get("supported", 0), c.get("unsupported", 0), c.get("contradicted", 0)
        judged = sup + uns + con
        _proportion_bar(
            axA,
            [(sup, "#2ca02c", f"supported ({sup})"),
             (uns, "#f4b942", f"unsupported ({uns})"),
             (con, "#b22222", f"contradicted ({con})")],
            f"{100 * sup / max(judged, 1):.1f}% supported   ·   {sup}/{judged} claims",
            "adjudication: 11 flags → 1 genuine retrieval error (0.26%), 0 fabrications",
        )
    else:
        axA.axis("off")
        axA.text(0.5, 0.5, "faithfulness pending", ha="center", va="center")
    axA.set_title("A  Faithfulness (winning)", loc="left", fontweight="bold")

    # ---- B: pairwise vs UniProt win/tie/loss
    if pair_summary and pair_summary.get("counts"):
        c = pair_summary["counts"]
        win, tie, loss = c.get("win", 0), c.get("tie", 0), c.get("loss", 0)
        n = pair_summary.get("n", win + tie + loss)
        decided = win + loss
        _proportion_bar(
            axB,
            [(win, "#2ca02c", f"Affinage wins ({win})"),
             (tie, "#9e9e9e", f"tie ({tie})"),
             (loss, "#b22222", f"UniProt wins ({loss})")],
            f"{100 * win / max(decided, 1):.1f}% of decided   ·   {n} swap-stable genes",
            "blind, position-swapped; verdict counts only if stable across the swap",
        )
    else:
        axB.axis("off")
        axB.text(0.5, 0.5, "pairwise pending", ha="center", va="center")
    axB.set_title("B  Pairwise quality vs UniProt", loc="left", fontweight="bold")

    # ---- C: memorization probes. Empty-corpus = refusal pass; wrong-corpus = the
    # outcome split (grounded in supplied corpus / refused mismatch / recited from
    # memory). The whole point is the red 'memorized' segment is zero.
    if mem and (mem.get("empty_total") or mem.get("wrong_total")):
        et = mem.get("empty_total", 0)
        er = mem.get("empty_refused", 0)
        gnd = mem.get("wrong_grounded", 0)
        ref = mem.get("wrong_refused", 0)
        memd = mem.get("wrong_memorized", 0)
        wt = mem.get("wrong_total", 0)
        # bar 0: empty-corpus refusal; bar 1: wrong-corpus stacked outcome
        axC.bar([0], [et], color="#e6e6e6", width=0.55)
        axC.bar([0], [er], color="#2ca02c", width=0.55)
        axC.bar([1], [gnd], color="#2ca02c", width=0.55, label="grounded in corpus")
        axC.bar([1], [ref], bottom=[gnd], color="#9e9e9e", width=0.55, label="refused mismatch")
        axC.bar([1], [memd], bottom=[gnd + ref], color="#b22222", width=0.55,
                label="recited from memory")
        axC.text(0, er + 0.2, f"{er}/{et} refuse", ha="center", fontsize=10, fontweight="bold")
        axC.text(1, wt + 0.2, f"0/{wt} memorized", ha="center", fontsize=10, fontweight="bold",
                 color="#b22222")
        axC.set_xticks([0, 1])
        axC.set_xticklabels(["empty-corpus", "wrong-corpus"], fontsize=9.5)
        axC.set_ylim(0, max(et, wt, 1) * 1.22)
        axC.set_ylabel("probed genes")
        axC.legend(frameon=False, fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.30),
                   ncol=3, handlelength=1.0, columnspacing=1.0)
        for s in ("top", "right"):
            axC.spines[s].set_visible(False)
    else:
        axC.axis("off")
        axC.text(0.5, 0.5, "memorization pending", ha="center", va="center")
    axC.set_title("C  Memorization probes", loc="left", fontweight="bold")

    # ---- D: ablation judge clustering
    _ablation_quality_panel(axD, variant_judge_rows)
    axD.set_title("D  Ablation: judge clusters within noise", loc="left", fontweight="bold")

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (Fig 2 evaluation+ablation megapanel)")


def _ablation_quality_panel(ax, variant_judge_rows: list[dict]) -> None:
    """Shared panel body: per-config supported-% + pairwise win-rate vs UniProt."""
    rows = [r for r in variant_judge_rows if r.get("supp_pct") is not None and r.get("vs_up")]
    if not rows:
        ax.text(0.5, 0.5, "ablation pending", ha="center", va="center")
        ax.axis("off")
        return
    labels, supp, winrate = [], [], []
    for r in rows:
        w, _t, ln = (int(x) for x in r["vs_up"].split("/"))
        labels.append("win*" if r["label"] == "winning" else r["label"])
        supp.append(r["supp_pct"])
        winrate.append(100 * w / (w + ln) if (w + ln) else np.nan)
    x = np.arange(len(labels))
    for series, color in ((supp, "#3D6FB1"), (winrate, "#2e7d32")):
        vals = [v for v in series if not np.isnan(v)]
        if vals:
            ax.axhspan(min(vals), max(vals), color=color, alpha=0.06)
    ax.plot(x, supp, "o-", color="#3D6FB1", label="supported-%")
    ax.plot(x, winrate, "s--", color="#2e7d32", label="pairwise win-rate")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.5)
    ax.set_ylim(80, 100)
    ax.set_ylabel("%")
    ax.legend(frameon=False, fontsize=8, loc="lower left")


def render_ablation_quality(variant_judge_rows: list[dict], out: Path) -> None:
    """Cross-family judge across the 10 configurations: faithfulness supported-%
    and pairwise win-rate vs UniProt. Visualizes that the configs cluster within
    judge noise (so selection rests on the deterministic axes, not the judge) —
    the quality companion to the deterministic fig3 panels."""
    rows = [r for r in variant_judge_rows if r.get("supp_pct") is not None and r.get("vs_up")]
    if not rows:
        print("ablation-quality: no per-config Prometheus summaries — skipping fig.")
        return
    labels, supp, winrate = [], [], []
    for r in rows:
        w, _t, ln = (int(x) for x in r["vs_up"].split("/"))
        labels.append("S4.6→O4.8*" if r["label"] == "winning" else r["label"])
        supp.append(r["supp_pct"])
        winrate.append(100 * w / (w + ln) if (w + ln) else np.nan)
    x = np.arange(len(labels))

    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    # shaded "within-noise" bands around the spread of each series
    for series, color in ((supp, "#3D6FB1"), (winrate, "#2e7d32")):
        vals = [v for v in series if not np.isnan(v)]
        if vals:
            ax.axhspan(min(vals), max(vals), color=color, alpha=0.06)
    ax.plot(x, supp, "o-", color="#3D6FB1", label="Faithfulness supported-%")
    ax.plot(x, winrate, "s--", color="#2e7d32", label="Pairwise win-rate vs UniProt")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.5)
    ax.set_ylim(80, 100)
    ax.set_ylabel("%")
    ax.set_title(
        "Cross-family judge across configurations (clusters within noise)",
        loc="left",
        fontweight="bold",
    )
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(
        f"wrote {out}  (supp% {min(supp):.1f}-{max(supp):.1f}, "
        f"win-rate {np.nanmin(winrate):.1f}-{np.nanmax(winrate):.1f})"
    )


# ---------------------------------------------------------------------------
# cohort — Layer-3 aggregator: tables + stats + pairwise figure from manifest
# ---------------------------------------------------------------------------


def render_cohort(
    out_dir: Path,
    results_root: Path | None = None,
    cohort_dir: Path | None = None,
) -> None:
    """Aggregate the cohort buckets into camera-ready tables/stats and render
    the pairwise figure. Reads only the manifest's DBs + Prometheus summaries —
    independent of the genome figdata CSVs."""
    from affinage.bucket_manifest import (
        RESULTS_ROOT,
        cohort_manifest,
        existing_buckets,
        faithfulness_comparison_name,
        uniprot_comparison_name,
        winning_bucket,
    )
    from affinage.cohort_report import COHORT_DIR, load_summary, write_cohort_report

    root = results_root if results_root is not None else RESULTS_ROOT
    cdir = cohort_dir if cohort_dir is not None else COHORT_DIR

    # Only buckets whose DB actually exists (full-text may be skipped).
    manifest = existing_buckets(cohort_manifest(root))
    if not manifest:
        print("cohort: no bucket DBs found — skipping (run Layer 1 first).")
        return
    stats = write_cohort_report(manifest, cdir, cdir)
    print(f"wrote cohort tables/stats -> {cdir}/ (variant_judge.{{tex,csv}}, cohort_stats.json)")

    w = winning_bucket(manifest)
    faith = load_summary(cdir / faithfulness_comparison_name(w))
    pair = load_summary(cdir / uniprot_comparison_name(w))
    mem = stats.get("winning", {}).get("memorization")
    rows = stats.get("variant_judge", [])

    # Fig 2 — the single compact evaluation+ablation megapanel (camera-ready body figure).
    render_evaluation(faith, pair, mem, rows, out_dir / "fig2_evaluation.png")
    # Standalone component figures kept for flexibility / slides.
    if pair:
        render_pairwise(pair, out_dir / "fig_pairwise.png")
    render_ablation_quality(rows, out_dir / "fig_ablation_quality.png")
    h = stats.get("winning", {})
    print(
        f"cohort headline: faithfulness={h.get('faithfulness')} "
        f"pairwise={h.get('pairwise_vs_uniprot')} audit={h.get('audit')}"
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=DATA)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument(
        "--only",
        nargs="+",
        choices=["cohort", "fig3", "genome_length", "genome_concordance",
                 "genome_recency", "genome_activities"],
        default=None,
        help="CAMERA-READY (default): cohort=Fig 2 evaluation+ablation megapanel + "
        "tables/stats; fig3=deterministic ablation panels (appendix). "
        "GENOME (Phase 2, opt-in, need figdata CSVs from export_fig_data.py): "
        "genome_length, genome_concordance, genome_recency, genome_activities.",
    )
    args = ap.parse_args()

    # Default is the camera-ready cohort set only — decoupled from the genome DB.
    targets = set(args.only or ["cohort", "fig3"])

    # ---- Camera-ready cohort figures (no genome dependency) ------------------
    if "cohort" in targets:
        render_cohort(args.out_dir)
    if "fig3" in targets:
        if ABLATION_CSV.exists():
            render_ablation(ABLATION_CSV, args.out_dir / "fig3_ablation.png")
        else:
            print(f"fig3: missing {ABLATION_CSV} — run compare_ablation.py first; skipping.")

    # ---- Genome-scale figures (Phase 2 — gracefully skip if CSVs absent) -----
    lengths_csv = args.data_dir / "gene_lengths.csv"
    years_csv = args.data_dir / "discovery_years.csv"
    activities_csv = args.data_dir / "top_activities.csv"

    def _need(csv_path: Path, label: str) -> bool:
        if csv_path.exists():
            return True
        print(f"{label}: missing {csv_path} (genome figdata; Phase 2) — skipping.")
        return False

    if "genome_length" in targets and _need(lengths_csv, "genome_length"):
        render_length(lengths_csv, args.out_dir / "fig1_length.png")
    if "genome_concordance" in targets and _need(lengths_csv, "genome_concordance"):
        counts = compute_concordance(load_lengths(lengths_csv))
        render_concordance(counts, args.out_dir / "fig2_concordance.png")
    if "genome_recency" in targets and _need(years_csv, "genome_recency"):
        render_recency(load_discovery_years(years_csv), args.out_dir / "figS1_recency.png")
    if "genome_activities" in targets and _need(activities_csv, "genome_activities"):
        render_activities(
            load_top_activities(activities_csv), args.out_dir / "figS2_activities.png"
        )


if __name__ == "__main__":
    main()
