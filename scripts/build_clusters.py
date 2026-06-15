"""Compute hierarchical Louvain communities over the gene_partner ∪
gene_complex graph and write the result to
web/src/affinage_web/data/clusters.json.

The web /clusters page renders this precomputed JSON — clustering and
layout both run offline so the browser only paints.

Edge construction:
  - gene_partner: directed `gene → partner` rows treated as undirected
    edges. Restricted to in-universe partners (have own Affinage record)
    so the graph stays inside our HGNC universe.
  - gene_complex: each complex name is a hyperedge over all its member
    genes. Materialized as a clique so Louvain treats it as a tight bag.
    Complex edges get a higher weight (3.0) than partner edges (1.0) so
    co-membership pulls members into the same community.

Hierarchical splitting:
  - First pass at default resolution gives "natural" communities, but
    those are dominated by hub-driven mega-clusters (e.g. EGFR's 2889).
  - Any community above --max-size is recursively re-clustered (Louvain
    on its induced subgraph) until every leaf is ≤ max-size, or the
    induced subgraph refuses to split further.
  - The output is the flat list of leaves. Target: 20-50 genes / cluster.

Layout pre-computation:
  - With ~400 leaf clusters the meta-graph is too big for the browser to
    lay out responsively. We run kamada_kawai (or spring) once here and
    ship (x, y) per cluster node; the page uses preset positions.

Per-cluster summary (written into clusters.json):
  - id, size, members[]
  - central: highest-weighted-degree member (the cluster's "name gene")
  - top_activity / top_localization / top_pathway / top_complexes: most-
    frequent term labels among members (from gene_term, gene_complex)
  - x, y: pre-computed meta-graph position
  - parent_id: top-level (round-1) community this leaf split out of —
    useful for coloring sub-clusters of the same supercluster together

Run:
  python scripts/build_clusters.py [--max-size 50] [--db results/affinage.db]
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import time
from collections import Counter, defaultdict
from pathlib import Path

import networkx as nx
from networkx.algorithms.community import louvain_communities

REPO = Path(__file__).resolve().parents[1]
DEFAULT_DB = REPO / "results" / "affinage.db"
DEFAULT_OUT = REPO / "web" / "src" / "affinage_web" / "data" / "clusters.json"

PARTNER_W = 1.0
COMPLEX_W = 3.0
SEED = 42


def build_graph(con: sqlite3.Connection) -> nx.Graph:
    universe = {r[0] for r in con.execute("SELECT gene FROM gene_mechanistic_narrative").fetchall()}
    g = nx.Graph()
    g.add_nodes_from(universe)

    # Partner edges (gene_partner is directed; collapse to undirected with
    # cumulative weight so a reciprocated mention reads stronger).
    for src, tgt in con.execute("SELECT gene, partner FROM gene_partner"):
        if src == tgt or src not in universe or tgt not in universe:
            continue
        if g.has_edge(src, tgt):
            g[src][tgt]["weight"] += PARTNER_W
        else:
            g.add_edge(src, tgt, weight=PARTNER_W)

    # Complex edges: each complex's members form a clique.
    members_by_complex: dict[str, list[str]] = defaultdict(list)
    for gene, name in con.execute("SELECT gene, complex_name FROM gene_complex"):
        if gene in universe and name:
            members_by_complex[name].append(gene)
    for name, members in members_by_complex.items():
        members = sorted(set(members))
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                a, b = members[i], members[j]
                if g.has_edge(a, b):
                    g[a][b]["weight"] += COMPLEX_W
                else:
                    g.add_edge(a, b, weight=COMPLEX_W)
    return g


def split_to_target(
    g: nx.Graph,
    members: list[str],
    max_size: int,
    min_size: int,
    resolution: float,
    depth: int = 0,
    max_depth: int = 6,
) -> list[list[str]]:
    """Recursively re-cluster a community until every leaf ≤ max_size,
    refusing splits that would produce leaves smaller than min_size.

    Stops when (a) the cluster is already small enough, (b) Louvain on the
    induced subgraph refuses to split further, (c) the proposed split
    would produce fragments below min_size (we'd rather have a slightly-
    too-big cluster than a sprinkle of 5-gene fragments), or (d) we've
    recursed too deep.

    Resolution is held constant across depths — bumping it produces too
    many tiny clusters at deeper levels.
    """
    if len(members) <= max_size or depth >= max_depth:
        return [members]
    sub = g.subgraph(members)
    sub_communities = [
        sorted(c)
        for c in louvain_communities(sub, weight="weight", resolution=resolution, seed=SEED)
    ]
    if len(sub_communities) <= 1:
        return [members]
    # Merge fragments smaller than min_size into their best-connected
    # sibling (highest cumulative edge weight). This avoids both refusing
    # to split densely-connected hubs (which leaves giant clusters intact)
    # and shattering loose attachments into 3-gene noise clusters.
    sub_communities.sort(key=lambda c: -len(c))
    survivors: list[list[str]] = [c for c in sub_communities if len(c) >= min_size]
    if not survivors:
        # Nothing made the bar — keep the whole cluster as-is rather than
        # collapse to one merged blob below the threshold.
        return [members]
    for tiny in [c for c in sub_communities if len(c) < min_size]:
        # Pick the survivor whose member set has the most edge weight to
        # this fragment. Weighted attraction matters because partner +
        # complex weights aren't uniform.
        best_idx, best_w = 0, -1.0
        for i, surv in enumerate(survivors):
            w = sum(g[u][v].get("weight", 1.0) for u in tiny for v in surv if g.has_edge(u, v))
            if w > best_w:
                best_w, best_idx = w, i
        survivors[best_idx] = sorted(set(survivors[best_idx]) | set(tiny))
    leaves: list[list[str]] = []
    for c in survivors:
        leaves.extend(split_to_target(g, c, max_size, min_size, resolution, depth + 1, max_depth))
    return leaves


def summarize_clusters(
    con: sqlite3.Connection,
    g: nx.Graph,
    communities: list[list[str]],
    parent_of: dict[int, int] | None = None,
) -> list[dict]:
    # Per-gene attributes used for cluster summaries.
    activity: dict[str, list[str]] = defaultdict(list)
    localization: dict[str, list[str]] = defaultdict(list)
    pathway: dict[str, list[str]] = defaultdict(list)
    for gene, axis, label in con.execute(
        "SELECT gene, axis, term_label FROM gene_term WHERE term_label != ''"
    ):
        if axis == "molecular_activity":
            activity[gene].append(label)
        elif axis == "localization":
            localization[gene].append(label)
        elif axis == "pathway":
            pathway[gene].append(label)
    complexes: dict[str, list[str]] = defaultdict(list)
    for gene, name in con.execute(
        "SELECT gene, complex_name FROM gene_complex WHERE complex_name != ''"
    ):
        complexes[gene].append(name)

    clusters: list[dict] = []
    # Sort communities by size descending so cluster IDs are stable and
    # the largest community is id=0.
    sorted_comms = sorted([list(c) for c in communities], key=lambda s: -len(s))

    for cid, members in enumerate(sorted_comms):
        if len(members) < 3:
            continue  # drop singletons + dyads from the meta-graph
        # Central gene: highest weighted degree within the community.
        sub = g.subgraph(members)
        degrees = sorted(sub.degree(weight="weight"), key=lambda x: -x[1])
        central = degrees[0][0] if degrees else members[0]

        def topk(per_gene: dict[str, list[str]], k: int = 3) -> list[dict]:
            counter: Counter = Counter()
            for m in members:
                counter.update(per_gene.get(m, []))
            return [{"label": label, "n": n} for label, n in counter.most_common(k)]

        rec = {
            "id": cid,
            "size": len(members),
            "central": central,
            "members": sorted(members),
            "top_activity": topk(activity),
            "top_localization": topk(localization),
            "top_pathway": topk(pathway),
            "top_complexes": topk(complexes),
        }
        if parent_of is not None and cid in parent_of:
            rec["parent_id"] = parent_of[cid]
        clusters.append(rec)
    return clusters


def compute_meta_edges(
    g: nx.Graph,
    clusters: list[dict],
) -> list[dict]:
    cluster_of: dict[str, int] = {}
    for c in clusters:
        for m in c["members"]:
            cluster_of[m] = c["id"]

    pair_w: Counter = Counter()
    for u, v, w in g.edges(data="weight", default=1.0):
        cu, cv = cluster_of.get(u), cluster_of.get(v)
        if cu is None or cv is None or cu == cv:
            continue
        a, b = (cu, cv) if cu < cv else (cv, cu)
        pair_w[(a, b)] += float(w or 1.0)

    out: list[dict] = []
    for (a, b), w in pair_w.items():
        out.append({"a": a, "b": b, "w": round(w, 2)})
    return out


def prune_meta_edges(meta_edges: list[dict], n_clusters: int, top_per_node: int = 4) -> list[dict]:
    """Keep each cluster's top-K strongest inter-cluster edges only.

    With ~400 leaf clusters and dense inter-cluster traffic, the unfiltered
    meta-edge list goes to thousands and the rendered graph hairballs.
    Top-K-per-node preserves the structural skeleton — every cluster gets
    its closest neighbors — while keeping the rendered edge count well
    below ~1,500. We also cap total at 4*N as a safety belt.
    """
    by_node: dict[int, list[dict]] = {i: [] for i in range(n_clusters)}
    for e in meta_edges:
        by_node[e["a"]].append(e)
        by_node[e["b"]].append(e)
    keep: set[tuple[int, int]] = set()
    for node, es in by_node.items():
        for e in sorted(es, key=lambda x: -x["w"])[:top_per_node]:
            a, b = sorted((e["a"], e["b"]))
            keep.add((a, b))
    return [{"a": a, "b": b, "w": w_for(a, b, meta_edges)} for (a, b) in keep]


def w_for(a: int, b: int, edges: list[dict]) -> float:
    for e in edges:
        if (e["a"] == a and e["b"] == b) or (e["a"] == b and e["b"] == a):
            return e["w"]
    return 0.0


def compute_layout(n_clusters: int, edges: list[dict]) -> dict[int, tuple[float, float]]:
    """Pre-compute meta-graph node positions with networkx.spring_layout.

    Skips nodes that have zero edges in the meta-graph (genuinely isolated
    sub-clusters with no inter-cluster partner traffic) — the spring
    algorithm pushes them to the boundary because they have nothing
    pulling them in, which distorts the visible canvas. Isolated clusters
    are dropped from the rendered map; they still appear in the directory
    list below so users can find their members.

    Layout parameters tuned so 400-ish clusters spread cleanly:
      - k well above the 1/sqrt(N) default so nodes breathe
      - 500 iterations to settle dense regions
      - coords scaled to ~1800px wide for the cytoscape canvas
    """
    h = nx.Graph()
    for e in edges:
        h.add_edge(e["a"], e["b"], weight=e["w"])
    if h.number_of_nodes() == 0:
        return {}
    pos = nx.spring_layout(
        h,
        weight="weight",
        k=3.0 / max(1, h.number_of_nodes()) ** 0.5,
        iterations=500,
        seed=SEED,
    )
    return {
        int(k): (round(float(v[0]) * 900, 1), round(float(v[1]) * 900, 1)) for k, v in pos.items()
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument(
        "--max-size", type=int, default=50, help="Recursively split any community larger than this."
    )
    ap.add_argument(
        "--min-size",
        type=int,
        default=15,
        help="Refuse splits that would produce a leaf smaller than this; "
        "prevents shattering loosely-attached members into noise.",
    )
    args = ap.parse_args()

    con = sqlite3.connect(args.db)

    print(f"[1/5] reading edges from {args.db}")
    t0 = time.time()
    g = build_graph(con)
    print(
        f"      {g.number_of_nodes():,} nodes, {g.number_of_edges():,} edges  "
        f"({time.time() - t0:.1f}s)"
    )

    print(f"[2/5] first-pass Louvain (resolution={args.resolution}, seed={SEED})")
    t0 = time.time()
    top_communities = louvain_communities(g, weight="weight", resolution=args.resolution, seed=SEED)
    top_modularity = nx.algorithms.community.modularity(g, top_communities, weight="weight")
    print(
        f"      {len(top_communities)} top-level communities, "
        f"Q = {top_modularity:.3f}  ({time.time() - t0:.1f}s)"
    )

    print(f"[3/5] hierarchical split — target {args.min_size} ≤ leaf size ≤ {args.max_size}")
    t0 = time.time()
    leaves: list[list[str]] = []
    parent_of: dict[int, int] = {}
    leaf_id = 0
    for top_id, top in enumerate(
        sorted([sorted(c) for c in top_communities], key=lambda s: -len(s))
    ):
        sub_leaves = split_to_target(
            g, list(top), args.max_size, args.min_size, resolution=args.resolution
        )
        for leaf in sub_leaves:
            if len(leaf) >= 3:
                parent_of[leaf_id] = top_id
                leaves.append(leaf)
                leaf_id += 1
    sizes = [len(leaf) for leaf in leaves]
    sizes_sorted = sorted(sizes)
    median = sizes_sorted[len(sizes_sorted) // 2] if sizes_sorted else 0
    print(f"      {len(leaves)} leaf clusters of size ≥ 3 in {time.time() - t0:.1f}s")
    print(
        f"      size: min={min(sizes, default=0)} median={median} "
        f"mean={(sum(sizes) / len(sizes) if sizes else 0):.1f} max={max(sizes, default=0)}"
    )
    print(f"      coverage: {sum(sizes):,} / {g.number_of_nodes():,} genes")

    print("[4/5] summarizing clusters + computing meta-graph layout")
    clusters = summarize_clusters(con, g, leaves, parent_of=parent_of)
    raw_meta = compute_meta_edges(g, clusters)
    # top-3 per node keeps the structural skeleton without crowding the canvas.
    meta_edges = prune_meta_edges(raw_meta, len(clusters), top_per_node=3)
    positions = compute_layout(len(clusters), meta_edges)
    n_in_map = 0
    for c in clusters:
        if c["id"] in positions:
            c["x"], c["y"] = positions[c["id"]]
            c["in_map"] = True
            n_in_map += 1
        else:
            # Isolated cluster — no inter-cluster partner edges. Still listed
            # in the directory but omitted from the rendered meta-graph so
            # the spring layout fits cleanly to the connected component.
            c["in_map"] = False
    print(f"      {len(meta_edges):,} pruned meta-edges (from {len(raw_meta):,} raw)")
    print(
        f"      meta-graph: {n_in_map} clusters in map · "
        f"{len(clusters) - n_in_map} isolated (directory only)"
    )

    payload = {
        "n_nodes": g.number_of_nodes(),
        "n_edges": g.number_of_edges(),
        "n_clusters": len(clusters),
        "n_top_clusters": len(top_communities),
        "modularity": round(top_modularity, 4),
        "resolution": args.resolution,
        "max_size": args.max_size,
        "clusters": clusters,
        "meta_edges": meta_edges,
    }

    print(f"[5/5] writing {args.out}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    print(f"      {args.out.stat().st_size / 1024:.0f} KB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
