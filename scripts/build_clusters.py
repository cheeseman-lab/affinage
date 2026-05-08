"""Compute Louvain communities over the gene_partner ∪ gene_complex graph
and write the result to web/src/affinage_web/data/clusters.json.

The web /clusters page renders this precomputed JSON — clustering itself
runs offline because Louvain on a 16k-node graph takes ~30-90s and we
don't want to redo it on every request.

Edge construction:
  - gene_partner: directed `gene → partner` rows treated as undirected
    edges. Restricted to in-universe partners (have own Affinage record)
    so the graph stays inside our HGNC universe.
  - gene_complex: each complex name is a hyperedge over all its member
    genes. Materialized as a clique so Louvain treats it as a tight bag.
    Complex edges get a higher weight (3.0) than partner edges (1.0) so
    co-membership pulls members into the same community.

Per-cluster summary (written into clusters.json):
  - id, size, members[]
  - central: highest-degree member (the cluster's "name gene")
  - top_activity, top_localization, top_pathway: 3 most-frequent GO/Reactome
    terms among members (from gene_term)
  - top_complexes: 3 most-frequent named complexes
  - inter[]: list of {to, w} cluster-pair edge weights for the meta-graph

Run:
  python scripts/build_clusters.py [--db results/affinage.db]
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
    universe = {r[0] for r in con.execute("SELECT gene FROM gene_open_model").fetchall()}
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


def summarize_clusters(
    con: sqlite3.Connection,
    g: nx.Graph,
    communities: list[set[str]],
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
    sorted_comms = sorted(
        [list(c) for c in communities], key=lambda s: -len(s)
    )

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

        clusters.append({
            "id": cid,
            "size": len(members),
            "central": central,
            "members": sorted(members),
            "top_activity": topk(activity),
            "top_localization": topk(localization),
            "top_pathway": topk(pathway),
            "top_complexes": topk(complexes),
        })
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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--resolution", type=float, default=1.0)
    args = ap.parse_args()

    con = sqlite3.connect(args.db)

    print(f"[1/4] reading edges from {args.db}")
    t0 = time.time()
    g = build_graph(con)
    print(f"      {g.number_of_nodes():,} nodes, {g.number_of_edges():,} edges  "
          f"({time.time()-t0:.1f}s)")

    print(f"[2/4] running Louvain (resolution={args.resolution}, seed={SEED})")
    t0 = time.time()
    communities = louvain_communities(g, weight="weight", resolution=args.resolution, seed=SEED)
    print(f"      {len(communities)} communities  ({time.time()-t0:.1f}s)")

    # Modularity is a useful single-number quality summary; cheap to compute.
    modularity = nx.algorithms.community.modularity(g, communities, weight="weight")
    print(f"      modularity Q = {modularity:.3f}")

    print("[3/4] summarizing clusters")
    clusters = summarize_clusters(con, g, communities)
    meta_edges = compute_meta_edges(g, clusters)
    print(f"      {len(clusters)} clusters of size ≥3, {len(meta_edges):,} meta-edges")

    payload = {
        "n_nodes": g.number_of_nodes(),
        "n_edges": g.number_of_edges(),
        "n_clusters": len(clusters),
        "modularity": round(modularity, 4),
        "resolution": args.resolution,
        "clusters": clusters,
        "meta_edges": meta_edges,
    }

    print(f"[4/4] writing {args.out}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    print(f"      {args.out.stat().st_size/1024:.0f} KB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
