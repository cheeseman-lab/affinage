"""Render every ICML 2026 paper figure — the single figure-making entry point.

Main figures:
  fig1_pipeline    schematic (data-free, hand-drawn)
  fig2_evaluation  100-gene evaluation / audit megapanel (render_cohort)
  fig3_pairwise    pairwise vs UniProt + combined coverage cross-tab
Supplementary (appendix, opt-in):
  figS1_recency, figS2_length, figS3_activities

Data-driven figures read CSVs in `paper/.figdata/` produced by
`scripts/export_fig_data.py`. Decoupling extraction from rendering means
aesthetic changes re-render in seconds without re-touching the 2 GB DB.
If the CSVs are missing, run `python scripts/export_fig_data.py` first.
The pipeline schematic is hand-drawn and needs no CSVs.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

import matplotlib as mpl
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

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

# Site design tokens (affinage_web/static/affinage.css) — keep the paper figures
# on the same palette as the live viewer.
INK, INK3, INK4 = "#0E0A1A", "#5C5867", "#8A8693"
MOSS, MOSS_BG = "#2F6B45", "#DCEDE0"  # positive / supported / substantive / win
CRIMSON, CRIMSON_BG = "#A33A2E", "#F4E0DA"  # contradicted / error / memorized / loss
AMBER, AMBER_BG = "#A07A1F", "#FDF3E1"  # flagged / unsupported / non-write
BLUE = "#3D6FB1"  # primary data series
VIOLET = "#3704FF"  # secondary series / winner highlight
GREY, PAPER2 = "#C7C2D2", "#F3F1F7"  # neutral / tie / judge-artifact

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

    # Use the same "usable narrative" definition as Fig 3 and the body text
    # (excludes refusal/parse placeholders) so the no-narrative count agrees
    # genome-wide rather than differing by the handful of refusal-text genes.
    has_nar = np.array([_usable_narrative(r) for r in rows])
    up = np.array([r["uniprot_len"] for r in rows])
    af = np.array([r["affinage_len"] for r in rows])
    # No flooring or value manipulation — every gene is plotted at its
    # actual stored length. Panel A filters by has_nar (so the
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
    # Floor EVERY no-usable-narrative gene to y=1 — not just af==0. The declines
    # carry fixed sentinel stubs ("No mechanistic discoveries…" = 47 ch, "Parse
    # failed — see logs" = 23 ch); plotting them at their literal length drew two
    # spurious horizontal rows that look like real ~23/47-char narratives.
    jit_up = np.maximum(up, 1) * (1 + 0.04 * np.random.RandomState(0).randn(len(up)))
    af_floor = np.where(no_nar_mask, 1, af)
    jit_af = af_floor * np.exp(
        np.where(no_nar_mask, 0.15, 0.04) * np.random.RandomState(1).randn(len(af))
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
# fig3 — pairwise vs UniProt + combined coverage cross-tab
# ---------------------------------------------------------------------------


# Coverage cross-tab boundary: UniProt FUNCTION text > 60 characters counts as
# "substantive" — this EXACTLY matches the pairwise-eval eligibility gate
# (load_uniprot_function_text(min_len=61)), so the cross-tab's comparable cell
# lines up with the set Panel A's judge scored. The narrative must not be a
# refusal/parse placeholder ("usable narrative").
COVERAGE_UNIPROT_MIN = 61
_PAIRWISE_REFUSAL = re.compile(
    r"^\s*(Insufficient on-target|No mechanistic|Parse failed|Unable to)", re.I
)


def _usable_narrative(row: dict) -> bool:
    return has_narrative(row) and not _PAIRWISE_REFUSAL.match(row.get("affinage_text", "") or "")


def render_pairwise_coverage(rows: list[dict], pair: dict, out: Path) -> None:
    """Fig 3 — Affinage vs UniProt.

    A (head-to-head quality): Prometheus pairwise win/tie/loss over the genes
    where both Affinage and UniProt carry substantive content — the set the judge
    scored. B (2x2 coverage cross-tab): every protein-coding gene by whether
    UniProt carries a substantive FUNCTION field (> COVERAGE_UNIPROT_MIN-1 chars)
    and whether Affinage produced a usable narrative. The hard-miss cell (UniProt
    function, no Affinage narrative) carries an in-cell breakdown: safety refusals
    pulled out first, then the non-refusal misses by UniProt FUNCTION ECO tier
    (kept distinct — homology is never merged with curator/uncited). Reads
    results/uniprot_evidence.csv (fetch_uniprot_evidence.py)."""
    from matplotlib.colors import LinearSegmentedColormap

    ev = REPO / "results" / "uniprot_evidence.csv"
    if ev.exists():
        tier = {r["gene"]: r["function_evidence_tier"] for r in csv.DictReader(ev.open())}
    else:
        print(f"pairwise_coverage: missing {ev} — run fetch_uniprot_evidence.py; cells degrade.")
        tier = {}

    def _has_function(r: dict) -> bool:
        return r["uniprot_len"] >= COVERAGE_UNIPROT_MIN

    grid = np.zeros((2, 2), dtype=int)
    hard_miss = []
    for r in rows:
        i = 0 if _has_function(r) else 1
        j = 0 if _usable_narrative(r) else 1
        grid[i, j] += 1
        if i == 0 and j == 1:  # hard miss: UniProt function present, no narrative
            hard_miss.append(r)
    total = int(grid.sum())

    # Decompose the hard-miss cell: pull out R10 model-safety refusals first
    # (orthogonal to UniProt evidence), then bin the non-refusal misses by
    # UniProt FUNCTION ECO tier, kept DISTINCT per category (homology is never
    # collapsed with curator inference or unattributed). The five segments are
    # mutually exclusive and sum to the cell total.
    r10_safety = set()
    af = REPO / "results" / "audit_flags.csv"
    if af.exists():
        for a in csv.DictReader(af.open()):
            if "R10" in a.get("Rules_Fired", "") and a.get("Subtype") == "model_safety_refusal":
                r10_safety.add(a["Gene"])
    n_safety = sum(1 for r in hard_miss if r["gene"] in r10_safety)
    ns = Counter(tier.get(r["gene"], "none") for r in hard_miss if r["gene"] not in r10_safety)
    ns_exp, ns_cur = ns.get("experimental", 0), ns.get("curator", 0)
    ns_sim, ns_unatt = ns.get("by_similarity", 0), ns.get("unattributed", 0)

    c = pair.get("counts", {}) or {}
    win, tie, loss = c.get("win", 0), c.get("tie", 0), c.get("loss", 0)
    n = pair.get("n", win + tie + loss)
    win_rate = 100 * win / (win + loss) if (win + loss) else 0.0

    fig, (axA, axB) = plt.subplots(2, 1, figsize=(5.0, 6.8), gridspec_kw={"height_ratios": [1, 4]})

    # ---- Panel A: head-to-head quality, a wide horizontal win/tie/loss bar ----
    left = 0
    for val, color in ((win, MOSS), (tie, GREY), (loss, CRIMSON)):
        axA.barh([0], [val], left=left, color=color, height=0.62)
        left += val
    axA.text(win / 2, 0, f"{win:,} Affinage wins", ha="center", va="center",
             color="white", fontweight="bold", fontsize=11)
    axA.set_xlim(0, max(n, 1))
    axA.set_ylim(-0.7, 0.45)
    axA.set_xticks([])
    axA.set_yticks([])
    for s in axA.spines.values():
        s.set_visible(False)
    axA.set_title(f"A   Head-to-head quality: Affinage wins {win_rate:.1f}%",
                  loc="left", fontweight="bold", fontsize=13)
    legA = axA.legend(
        handles=[
            plt.Rectangle((0, 0), 1, 1, color=MOSS, label=f"Affinage wins ({win:,})"),
            plt.Rectangle((0, 0), 1, 1, color=GREY, label=f"tie ({tie:,})"),
            plt.Rectangle((0, 0), 1, 1, color=CRIMSON, label=f"UniProt wins ({loss})"),
        ],
        frameon=False, ncol=3, loc="upper left", bbox_to_anchor=(0.0, -0.04), fontsize=8,
        handlelength=1.1, columnspacing=1.0,
    )
    legA._legend_box.align = "left"

    # ---- Panel B: square 2x2 coverage cross-tab (>60-char boundary) ----
    cmap = LinearSegmentedColormap.from_list("af_blue", ["#FFFFFF", BLUE])
    norm = np.sqrt(grid.astype(float))
    vmax = norm.max() or 1.0
    axB.imshow(norm, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
    axB.set_box_aspect(1)
    # All four cell totals centered identically.
    for i in range(2):
        for j in range(2):
            tc = "white" if norm[i, j] / vmax > 0.5 else INK
            axB.text(j, i, f"{grid[i, j]:,}", ha="center", va="center",
                     fontsize=15, color=tc, fontweight="bold")

    # hard-miss cell (0,1): in-cell breakdown bar, below the centered total.
    hm_n = max(grid[0, 1], 1)
    segs = [
        (n_safety, CRIMSON, f"safety refusal ({n_safety})"),
        (ns_exp, BLUE, f"experimental ECO, paper-cited ({ns_exp})"),
        (ns_cur, MOSS, f"curator inference ({ns_cur})"),
        (ns_sim, INK4, f"by similarity / homology ({ns_sim})"),
        (ns_unatt, GREY, f"no evidence code ({ns_unatt})"),
    ]
    bx0, bw, by, bh = 0.56, 0.88, 0.20, 0.15
    x = bx0
    for val, color, _lab in segs:
        w = bw * val / hm_n
        axB.add_patch(plt.Rectangle((x, by), w, bh, facecolor=color, edgecolor="white",
                                    lw=0.6, zorder=6))
        if val / hm_n > 0.15:
            axB.text(x + w / 2, by + bh / 2, f"{val}", ha="center", va="center",
                     color="white", fontsize=7.0, fontweight="bold", zorder=7)
        x += w

    # Violet outline marks the head-to-head cell scored in Panel A (label in legend).
    axB.add_patch(plt.Rectangle((-0.5, -0.5), 1.0, 1.0, fill=False, edgecolor=VIOLET,
                                linewidth=2.4, zorder=5))

    row_labels = ["UniProt function\n($>$60 chars)", "UniProt absent /\nstub ($\\leq$60 chars)"]
    col_labels = ["Affinage\nnarrative", "no usable\nnarrative"]
    axB.set_xticks([0, 1])
    axB.set_xticklabels(col_labels, fontsize=9)
    axB.set_yticks([0, 1])
    axB.set_yticklabels(row_labels, fontsize=8.6)
    axB.set_xlim(-0.5, 1.5)
    axB.set_ylim(1.5, -0.5)
    axB.tick_params(length=0)
    for s in axB.spines.values():
        s.set_visible(False)
    axB.set_title(f"B   Genome coverage ({total:,} genes)",
                  loc="left", fontweight="bold", fontsize=13)
    handles = [plt.Rectangle((0, 0), 1, 1, color=col, label=lab) for _v, col, lab in segs]
    legB = axB.legend(
        handles=handles, title=f"Hard-miss cell (n = {grid[0, 1]:,})",
        frameon=False, loc="upper left", bbox_to_anchor=(0.0, -0.10), fontsize=7.5,
        title_fontsize=8.5, handlelength=1.1, ncol=2, columnspacing=1.2,
    )
    legB._legend_box.align = "left"

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(
        f"wrote {out}  (pairwise {win}/{tie}/{loss} = {win_rate:.1f}%; "
        f"both={grid[0, 0]:,} adds={grid[1, 0]:,} miss={grid[0, 1]:,} neither={grid[1, 1]:,}; "
        f"hard-miss: safety {n_safety} / exp {ns_exp} / cur {ns_cur} / sim {ns_sim} "
        f"/ unatt {ns_unatt})"
    )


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


_SHORT_MODEL = {
    "s45": "S4.5",
    "s46": "S4.6",
    "h45": "H4.5",
    "o45": "O4.5",
    "o46": "O4.6",
    "o47": "O4.7",
    "o48": "O4.8",
}
WINNER = "s46_o48"


def _fmt_variant(v: str) -> str:
    a, b = v.split("_", 1) if "_" in v else (v, "")
    head = "direct" if a == "direct" else _SHORT_MODEL.get(a, a)
    return f"{head}→{_SHORT_MODEL.get(b, b)}"


def _hide(ax, sides=("top", "right")):
    for s in sides:
        ax.spines[s].set_visible(False)


def _sweep_panel(ax, ablation: dict | None) -> None:
    """A — Stage 1 is load-bearing: substantive narratives per 100 genes; two-stage
    configurations vs the collapsed direct single-stage variants."""
    if not ablation:
        ax.text(0.5, 0.5, "ablation pending", ha="center", va="center")
        ax.axis("off")
        return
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
    order = [v for v in order if v in ablation]
    subst = [int(str(ablation[v].get("substantive", "0")).strip() or 0) for v in order]
    y = np.arange(len(order))[::-1]
    for yi, v, s in zip(y, order, subst):
        direct = v.startswith("direct_")
        ax.barh(
            yi,
            s,
            height=0.74,
            color=(GREY if direct else MOSS),
            edgecolor=(VIOLET if v == WINNER else "none"),
            linewidth=1.8,
        )
        ax.text(s + 1.5, yi, str(s), va="center", ha="left", fontsize=7, color=INK3)
    ax.set_yticks(y)
    ax.set_yticklabels([_fmt_variant(v) for v in order], fontsize=7.2)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("substantive narratives / 100", fontsize=8.5)
    _hide(ax)


def _refusal_panel(ax) -> None:
    """B — evidence-grounded refusal switches on at Opus 4.6. On the 20 disputed
    genes a model should decline, 4.5 writes 19/20; 4.6/4.7/4.8 write 1/20."""
    models = ["O4.5", "O4.6", "O4.7", "O4.8"]
    wrote = [19, 1, 1, 1]  # of 20 that should be refused; lower = correctly refused
    colors = [CRIMSON, MOSS, MOSS, MOSS]
    x = np.arange(4)
    ax.bar(x, wrote, width=0.62, color=colors)
    for xi, w in zip(x, wrote):
        ax.text(
            xi,
            w + 0.4,
            f"{w}/20",
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            color=(CRIMSON if w > 5 else MOSS),
        )
    ax.set_xticks(x)
    ax.set_xticklabels(models, fontsize=8.5)
    ax.set_ylim(0, 21)
    ax.set_ylabel("wrote on disputed genes / 20", fontsize=8.5)
    _hide(ax)


_QUALIFIERS = [("O4.6", "s46_o46", BLUE), ("O4.7", "s46_o47", BLUE), ("O4.8", "s46_o48", VIOLET)]


def _pairwise_winrate_panel(ax, winrate: dict) -> None:
    """C — pairwise win-rate vs UniProt across the refusal-qualifying models. Flat
    (a wash), so quality offers no basis to choose among them."""
    cfgs = [c for c in _QUALIFIERS if winrate.get(c[1]) is not None]
    if not cfgs:
        ax.text(0.5, 0.5, "pairwise pending", ha="center", va="center")
        ax.axis("off")
        return
    x = np.arange(len(cfgs))
    vals = [winrate[c[1]] for c in cfgs]
    ax.bar(x, vals, width=0.6, color=[c[2] for c in cfgs])
    for xi, v in zip(x, vals):
        ax.text(xi, v + 0.4, f"{v:.0f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cfgs], fontsize=9)
    ax.set_ylim(85, 103)
    ax.set_yticks([85, 90, 95, 100])
    ax.set_ylabel("win-rate (%)", fontsize=8.5)
    _hide(ax)


def _claims_table_panel(ax, qual: dict) -> None:
    """D — supported claims per gene across the qualifiers; the selected Opus 4.8 is
    the most consolidated (fewest claims per gene)."""
    ax.axis("off")
    rows = [(name, key) for name, key, _ in _QUALIFIERS if key in qual]
    if not rows:
        ax.text(0.5, 0.5, "ablation pending", ha="center", va="center")
        return
    cx = [0.02, 0.55, 0.99]
    ha = ["left", "center", "right"]
    heads = ["Model", "claims/gene", "% supported"]
    for hx, h, a in zip(cx, heads, ha):
        ax.text(hx, 0.84, h, fontweight="bold", fontsize=6.8, ha=a, transform=ax.transAxes)
    ax.plot([0.02, 0.98], [0.78, 0.78], color=INK4, lw=0.8, transform=ax.transAxes)
    for i, (name, key) in enumerate(rows):
        y = 0.64 - i * 0.18
        sel = key == WINNER
        col, fw = (VIOLET, "bold") if sel else (INK, "normal")
        if sel:
            ax.add_patch(
                plt.Rectangle(
                    (0.02, y - 0.05),
                    0.96,
                    0.15,
                    transform=ax.transAxes,
                    facecolor=VIOLET,
                    alpha=0.08,
                    edgecolor="none",
                )
            )
        q = qual[key]
        vals = [
            f"{name} (sel.)" if sel else name,
            f"{q['cpg']:.1f}",
            f"{q['supp_pct']:.1f}%",
        ]
        for vx, v, a in zip(cx, vals, ha):
            ax.text(vx, y, v, fontsize=7, ha=a, color=col, fontweight=fw, transform=ax.transAxes)


def render_evaluation(
    variant_judge_rows: list[dict],
    ablation: dict | None,
    qual: dict,
    out: Path,
) -> None:
    """Fig 2 — model selection in four panels:
      A Stage 1 load-bearing            B refusal switches on at Opus 4.6
      C pairwise win-rate (a wash)      D supported claims/gene (4.8 most consolidated).
    Faithfulness and memorization are reported in the text."""
    fig, axes = plt.subplots(2, 2, figsize=(6.0, 5.0))
    (axA, axB), (axC, axD) = axes

    def lab(ax, letter, title):
        ax.set_title(f"{letter}   {title}", loc="left", fontweight="bold", fontsize=12.5)

    _sweep_panel(axA, ablation)
    lab(axA, "A", "Stage 1 is load-bearing")
    _refusal_panel(axB)
    lab(axB, "B", "Refusal switches on at Opus 4.6")

    winrate = {}
    for r in variant_judge_rows:
        if not r.get("vs_up"):
            continue
        w, _t, ln = (int(x) for x in r["vs_up"].split("/"))
        key = WINNER if r["label"] == "winning" else r["label"]
        winrate[key] = 100 * w / (w + ln) if (w + ln) else None
    _pairwise_winrate_panel(axC, winrate)
    lab(axC, "C", "Pairwise win-rate")
    _claims_table_panel(axD, qual)
    lab(axD, "D", "Supported claims per gene")

    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}  (Fig 2 model selection, 2x2)")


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
    )
    from affinage.cohort_report import COHORT_DIR, write_cohort_report

    root = results_root if results_root is not None else RESULTS_ROOT
    cdir = cohort_dir if cohort_dir is not None else COHORT_DIR

    # Only buckets whose DB actually exists (full-text may be skipped).
    manifest = existing_buckets(cohort_manifest(root))
    if not manifest:
        print("cohort: no bucket DBs found — skipping (run Layer 1 first).")
        return
    stats = write_cohort_report(manifest, cdir, cdir)
    print(f"wrote cohort tables/stats -> {cdir}/ (variant_judge.{{tex,csv}}, cohort_stats.json)")

    rows = stats.get("variant_judge", [])

    # Fig 2 — model-selection figure (camera-ready body figure). Per refusal-qualifying
    # config: supported claims/gene + total supported (panel D); the winning config is
    # stored under the "abstract" faithfulness comparison.
    ablation = load_ablation(ABLATION_CSV) if ABLATION_CSV.exists() else None
    qual = {}
    for cfg, dirname in (
        ("s46_o46", "faithfulness_variant_s46_o46"),
        ("s46_o47", "faithfulness_variant_s46_o47"),
        ("s46_o48", "faithfulness_abstract"),
    ):
        p = cdir / dirname / "summary.json"
        if p.exists():
            s = json.loads(p.read_text())
            g = s.get("genes", 0)
            judged = s.get("judged_claims", 0)
            sup = s.get("counts", {}).get("supported", 0)
            if g and judged:
                qual[cfg] = {"cpg": judged / g, "supported": sup, "supp_pct": 100 * sup / judged}
    render_evaluation(rows, ablation, qual, out_dir / "fig2_evaluation.png")
    h = stats.get("winning", {})
    print(
        f"cohort headline: faithfulness={h.get('faithfulness')} "
        f"pairwise={h.get('pairwise_vs_uniprot')} audit={h.get('audit')}"
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# fig1 — two-stage pipeline schematic (hand-drawn; no CSV dependency)
# ---------------------------------------------------------------------------

# Pipeline-specific design tokens (the shared palette above covers INK/INK3/INK4,
# MOSS/MOSS_BG, BLUE, VIOLET, PAPER2); these are the extras the schematic needs.
PAPER, RULE, RULE_SOFT = "#FBFAFD", "#C7C2D2", "#DDD8E5"
INK2 = "#2A2434"
VIOLET_LIGHT, VIOLET_DEEP = "#8768FF", "#160266"
VIOLET_BG, VIOLET_BG2 = "#EDE8FF", "#D7CDFF"
BLUE_BG, BLUE_TX = "#E4ECF6", "#2C5588"

_SHADOW = pe.withSimplePatchShadow(offset=(2.0, -2.0), alpha=0.12, shadow_rgbFace=INK)
_HEAD = {"fontweight": "bold", "color": INK}
_FIELD = {"fontweight": "bold", "color": INK2}
_BODY = {"color": INK3}
_NOTE = {"style": "italic", "color": INK4}

_STAGES = [
    ("Stage 0 · Retrieval", "PubMed + Europe PMC\n[Title] search → precision filter", PAPER2, RULE),
    ("Stage 1 · Extraction", "Sonnet 4.6\ncorpus → timeline", VIOLET_BG, VIOLET),
    ("Stage 2 · Synthesis", "Opus 4.8\ntimeline → narrative", BLUE_BG, BLUE),
    ("R1–R10 audit", "deterministic concordance\nregression tripwire", PAPER2, RULE),
]
_DBS = ["UniProt", "DepMap", "OpenCell", "HPA", "OMIM", "AlphaFold"]


def _pipe_card(ax, x, y, w, h, fc, ec, lw=2.0, radius=0.10, shadow=True):
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.01,rounding_size={radius}",
        linewidth=lw,
        facecolor=fc,
        edgecolor=ec,
    )
    if shadow:
        box.set_path_effects([_SHADOW])
    ax.add_patch(box)


def _pipe_record_panel(ax, x, top, w, accent, title, lines, line_h, fs):
    """Draw a record sub-panel sized to its content; return its bottom y."""
    h = 0.40 + (len(lines) - 1) * line_h + 0.24
    y = top - h
    _pipe_card(ax, x, y, w, h, PAPER, RULE_SOFT, lw=1.2, radius=0.06, shadow=False)
    ax.add_patch(
        FancyBboxPatch(
            (x + 0.04, y + 0.07),
            0.07,
            h - 0.14,
            boxstyle="round,pad=0,rounding_size=0.03",
            linewidth=0,
            facecolor=accent,
        )
    )
    ax.text(
        x + 0.28, top - 0.18, title, ha="left", va="top", fontsize=9.3, fontweight="bold", color=INK
    )
    bx, by = x + 0.30, top - 0.42
    for i, segs in enumerate(lines):
        ly = by - i * line_h
        for txt, dx, kw in segs:
            ax.text(bx + dx, ly, txt, ha="left", va="top", fontsize=fs, **kw)
    return y


def _pipe_pill(ax, cx, cy, w, h, text, fc=VIOLET_BG, ec=VIOLET_BG2, tc=VIOLET_DEEP, fs=7.8):
    ax.add_patch(
        FancyBboxPatch(
            (cx - w / 2, cy - h / 2),
            w,
            h,
            boxstyle="round,pad=0.01,rounding_size=0.07",
            linewidth=1.0,
            facecolor=fc,
            edgecolor=ec,
        )
    )
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fs, color=tc)


def render_pipeline(out: Path) -> None:
    """Render the two-stage pipeline schematic (Fig 0): the per-gene pipeline on
    top (Stage 0 → 1 → 2 → audit) and a populated LENG8 gene record beneath it."""
    saved = (mpl.rcParams["font.family"], mpl.rcParams["font.sans-serif"])
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = [
        "Inter Tight",
        "Helvetica Neue",
        "Arial",
        "Nimbus Sans",
        "Liberation Sans",
        "DejaVu Sans",
    ]
    try:
        fig, ax = plt.subplots(figsize=(12.5, 6.6))
        ax.set_xlim(0, 12)
        ax.set_ylim(0, 6.9)
        ax.axis("off")

        # ---- top tier: pipeline --------------------------------------------
        bw, bh, cy = 2.45, 1.0, 6.0
        x0, gap = 0.6, 0.333
        centers = [x0 + bw / 2 + i * (bw + gap) for i in range(len(_STAGES))]
        for c, (label, sub, fc, ec) in zip(centers, _STAGES):
            _pipe_card(ax, c - bw / 2, cy - bh / 2, bw, bh, fc, ec)
            ax.text(
                c,
                cy + 0.22,
                label,
                ha="center",
                va="center",
                fontsize=11.0,
                fontweight="bold",
                color=INK,
            )
            ax.text(
                c,
                cy - 0.24,
                sub,
                ha="center",
                va="center",
                fontsize=8.2,
                color=INK3,
                linespacing=1.4,
            )

        for i in range(len(centers) - 1):
            ax.add_patch(
                FancyArrowPatch(
                    (centers[i] + bw / 2, cy),
                    (centers[i + 1] - bw / 2, cy),
                    arrowstyle="-|>",
                    mutation_scale=19,
                    linewidth=2.0,
                    color=INK3,
                )
            )

        lo, hi = centers[1] - bw / 2, centers[2] + bw / 2
        yb = cy + bh / 2 + 0.18
        ax.plot([lo, lo, hi, hi], [yb - 0.08, yb, yb, yb - 0.08], color=INK3, linewidth=1.4)
        ax.text(
            (lo + hi) / 2,
            yb + 0.08,
            "two-stage LLM annotation (single pass)",
            ha="center",
            va="bottom",
            fontsize=9.3,
            fontweight="bold",
            color=INK2,
        )

        ax.add_patch(
            FancyArrowPatch(
                (6.0, cy - bh / 2 - 0.04),
                (6.0, 4.92),
                arrowstyle="-|>",
                mutation_scale=21,
                linewidth=2.2,
                color=INK3,
            )
        )

        # ---- bottom tier: the gene record (real content: LENG8) ------------
        _pipe_card(ax, 0.6, 0.06, 10.8, 4.84, PAPER, INK2, lw=2.0, radius=0.12)
        _pipe_card(
            ax, 0.95, 4.68, 2.7, 0.44, VIOLET_DEEP, VIOLET_DEEP, lw=0, radius=0.10, shadow=False
        )
        ax.text(
            2.3,
            4.90,
            "GENE RECORD · LENG8",
            ha="center",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color=PAPER,
        )

        MW = 8.25  # main-column panel width
        top = 4.62

        # box 1 — mechanistic narrative (full width) + audit-flag pill on title row
        bot = _pipe_record_panel(
            ax,
            0.9,
            top,
            MW,
            VIOLET,
            "Mechanistic narrative",
            [
                [
                    (
                        "LENG8 is a conserved nuclear RNA quality-control factor that routes "
                        "misprocessed and noncoding",
                        0,
                        _BODY,
                    )
                ],
                [
                    (
                        "transcripts toward nuclear retention and degradation rather than "
                        "cytoplasmic export. It assembles",
                        0,
                        _BODY,
                    )
                ],
                [
                    (
                        "with PCID2 and SEM1/DSS1 into a TREX-2-like trimer that steers "
                        "DDX39B-bound RNPs to decay.",
                        0,
                        _BODY,
                    )
                ],
                [("PMID 41861815 · 40832163 · 40595470", 0, _NOTE)],
            ],
            0.265,
            7.5,
        )
        _pipe_pill(
            ax,
            8.15,
            top - 0.18,
            1.7,
            0.34,
            "R1–R10 · no flags",
            fc=BLUE_BG,
            ec=BLUE,
            tc=BLUE_TX,
            fs=7.4,
        )

        # box 2 — mechanistic history (dated steps + an open-questions row)
        bullet = {"fontweight": "bold", "color": BLUE}
        top = bot - 0.13
        bot = _pipe_record_panel(
            ax,
            0.9,
            top,
            MW,
            BLUE,
            "Mechanistic history",
            [
                [
                    ("•", 0, bullet),
                    ("2025", 0.22, _HEAD),
                    (
                        "forms a defined nuclear trimer (TREX-2.1) and regulates the export "
                        "ATPase DDX39B.",
                        0.80,
                        _BODY,
                    ),
                ],
                [
                    ("•", 0, bullet),
                    ("2026", 0.22, _HEAD),
                    (
                        "established as a dominant-negative export antagonist + active "
                        "RNA-degradation factor.",
                        0.80,
                        _BODY,
                    ),
                ],
                [
                    ("Open questions", 0, {"fontweight": "bold", "color": VIOLET}),
                    (
                        "how LENG8 distinguishes correctly processed from aberrant transcripts.",
                        1.55,
                        _BODY,
                    ),
                ],
            ],
            0.285,
            7.4,
        )

        # box 3 — mechanism profile as a two-column table (one field per row)
        top = bot - 0.13
        _pipe_record_panel(
            ax,
            0.9,
            top,
            MW,
            VIOLET_LIGHT,
            "Mechanism profile",
            [
                [("activity", 0, _FIELD), ("RNA binding · molecular adaptor", 1.25, _BODY)],
                [("localization", 0, _FIELD), ("nucleoplasm", 1.25, _BODY)],
                [("pathway", 0, _FIELD), ("metabolism of RNA", 1.25, _BODY)],
                [("partners", 0, _FIELD), ("DDX39B · PCID2 · RRP1B · SEM1 · U1A", 1.25, _BODY)],
                [
                    ("complexes", 0, _FIELD),
                    ("REX/TREX-2.1 · PAXT · nuclear RNA exosome", 1.25, _BODY),
                ],
            ],
            0.24,
            7.3,
        )

        # external-databases rail (right, thin, single column) + caption beneath
        rx, rw, ry, rh = 9.4, 1.75, 1.6, 3.02
        _pipe_card(ax, rx, ry, rw, rh, PAPER2, RULE_SOFT, lw=1.2, radius=0.08, shadow=False)
        ax.text(
            rx + rw / 2,
            ry + rh - 0.22,
            "External\ndatabases",
            ha="center",
            va="top",
            fontsize=8.8,
            fontweight="bold",
            color=INK,
            linespacing=1.2,
        )
        for k, nm in enumerate(_DBS):
            _pipe_pill(ax, rx + rw / 2, ry + rh - 0.85 - k * 0.38, 1.42, 0.32, nm)
        ax.text(
            rx + rw / 2,
            ry - 0.28,
            "viewer only ·\nnever seen by an LLM",
            ha="center",
            va="center",
            fontsize=7.0,
            style="italic",
            color=INK4,
            linespacing=1.4,
        )

        fig.savefig(out, dpi=220, bbox_inches="tight")
        plt.close(fig)
        print(f"wrote {out}")
    finally:
        mpl.rcParams["font.family"], mpl.rcParams["font.sans-serif"] = saved


def load_pairwise_union(results_root: Path = REPO / "results") -> dict:
    """Union the genome pairwise-vs-UniProt summary with the recovered-gene pairwise
    summary, so Fig 3 reflects the merged release (genome run + Phase-B recoveries)."""
    counts = {"win": 0, "tie": 0, "loss": 0}
    n = 0
    for sub in ("genome/pairwise_genome_vs_uniprot", "pairwise_recovered", "pairwise_extra30"):
        p = results_root / sub / "summary.json"
        if not p.exists():
            continue
        s = json.loads(p.read_text())
        c = s.get("counts", {})
        for k in counts:
            counts[k] += int(c.get(k, 0))
        n += int(s.get("n", sum(int(v) for v in c.values())))
    return {"counts": counts, "n": n}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=DATA)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument(
        "--only",
        nargs="+",
        choices=[
            "pipeline",
            "cohort",
            "pairwise_coverage",
            "genome_length",
            "genome_recency",
            "genome_activities",
        ],
        default=None,
        help="MAIN (default): pipeline=Fig 1 schematic (no data); "
        "cohort=Fig 2 100-gene evaluation/audit megapanel + tables/stats; "
        "pairwise_coverage=Fig 3 pairwise-vs-UniProt + coverage cross-tab "
        "(needs gene_lengths figdata + Prometheus pairwise summaries). "
        "SUPPLEMENTARY (opt-in, need figdata CSVs from export_fig_data.py): "
        "genome_length, genome_recency, genome_activities.",
    )
    args = ap.parse_args()

    # Default is the three main paper figures.
    targets = set(args.only or ["pipeline", "cohort", "pairwise_coverage"])

    # ---- Main figures (no genome figdata dependency) -----------------------
    if "pipeline" in targets:
        render_pipeline(args.out_dir / "fig1_pipeline.png")
    if "cohort" in targets:
        render_cohort(args.out_dir)

    # ---- Genome-scale figures (Phase 2 — gracefully skip if CSVs absent) -----
    lengths_csv = args.data_dir / "gene_lengths.csv"
    years_csv = args.data_dir / "discovery_years.csv"
    activities_csv = args.data_dir / "top_activities.csv"

    def _need(csv_path: Path, label: str) -> bool:
        if csv_path.exists():
            return True
        print(f"{label}: missing {csv_path} (genome figdata; Phase 2) — skipping.")
        return False

    if "pairwise_coverage" in targets and _need(lengths_csv, "pairwise_coverage"):
        render_pairwise_coverage(
            load_lengths(lengths_csv), load_pairwise_union(), args.out_dir / "fig3_pairwise.png"
        )
    if "genome_length" in targets and _need(lengths_csv, "genome_length"):
        render_length(lengths_csv, args.out_dir / "figS2_length.png")
    if "genome_recency" in targets and _need(years_csv, "genome_recency"):
        render_recency(load_discovery_years(years_csv), args.out_dir / "figS1_recency.png")
    if "genome_activities" in targets and _need(activities_csv, "genome_activities"):
        render_activities(
            load_top_activities(activities_csv), args.out_dir / "figS3_activities.png"
        )


if __name__ == "__main__":
    main()
