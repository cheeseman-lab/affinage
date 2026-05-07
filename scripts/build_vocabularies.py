#!/usr/bin/env python3
"""Fetch controlled vocabularies for the Stage 2 mechanism_profile slots.

Sources:
  - GO CC slim (goslim_generic, cellular_component)
  - GO MF slim (goslim_generic, molecular_function) — trimmed to enzyme/binding classes
  - Reactome Level 1 pathways (human)
  - CORUM human complexes (for post-hoc matching, not inlined in prompt)

Writes:
  .cache/vocabularies/go_cc_slim.json
  .cache/vocabularies/go_mf_slim.json
  .cache/vocabularies/reactome_l1.json
  .cache/vocabularies/corum.json

Usage:
  python scripts/build_vocabularies.py
  python scripts/build_vocabularies.py --force
"""

from __future__ import annotations

import argparse
import io
import json
import os
import zipfile

import requests

UA = {"User-Agent": "Mozilla/5.0 (compatible; affinage-vocab-builder)"}
CACHE_DIR = os.path.join(os.path.dirname(__file__), os.pardir, ".cache", "vocabularies")

GOSLIM_URL = "http://current.geneontology.org/ontology/subsets/goslim_generic.json"
REACTOME_TOPLEVEL_URL = "https://reactome.org/ContentService/data/pathways/top/9606"
CORUM_URL = (
    "https://mips.helmholtz-muenchen.de/corum/download/releases/current/humanComplexes.txt.zip"
)

# GO MF slim: take all goslim_generic MF terms except the most general parent
# ("catalytic activity" — its children are separately represented and more informative).
GO_MF_DROP = {"catalytic activity"}


def fetch_json(url: str, timeout: int = 60, retries: int = 3):
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(url, headers=UA, timeout=timeout)
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, ValueError) as e:
            last_err = e
            if attempt < retries - 1:
                print(f"    attempt {attempt + 1} failed ({e}); retrying...")
    raise last_err


def parse_goslim(goslim_json: dict, namespace: str, drop: set[str] | None = None):
    """Parse a GO slim JSON file from geneontology.org.

    namespace is "cellular_component" or "molecular_function".
    Structure: {graphs: [{nodes: [{id, lbl, meta: {basicPropertyValues: [{pred, val}]}}]}]}
    """
    terms = []
    seen_ids = set()
    graphs = goslim_json.get("graphs", [])
    for graph in graphs:
        for node in graph.get("nodes", []):
            node_id = node.get("id", "")
            if not node_id.startswith("http://purl.obolibrary.org/obo/GO_"):
                continue
            go_id = "GO:" + node_id.split("_")[-1]
            if go_id in seen_ids:
                continue
            label = node.get("lbl", "")
            if not label:
                continue
            meta = node.get("meta", {})
            ns = None
            for bpv in meta.get("basicPropertyValues", []):
                if bpv.get("pred", "").endswith("hasOBONamespace"):
                    ns = bpv.get("val")
                    break
            if ns != namespace:
                continue
            if node.get("meta", {}).get("deprecated"):
                continue
            if drop is not None and label in drop:
                continue
            definition = ""
            if meta.get("definition"):
                definition = meta["definition"].get("val", "")
            terms.append({"term_id": go_id, "term_label": label, "definition": definition})
            seen_ids.add(go_id)
    terms.sort(key=lambda t: t["term_label"])
    return terms


def fetch_go_slims(out_dir: str, force: bool):
    cc_path = os.path.join(out_dir, "go_cc_slim.json")
    mf_path = os.path.join(out_dir, "go_mf_slim.json")
    if not force and os.path.exists(cc_path) and os.path.exists(mf_path):
        print(f"  Cached: {cc_path}, {mf_path}")
        return
    print(f"  Fetching {GOSLIM_URL} ...")
    doc = fetch_json(GOSLIM_URL, timeout=120)
    cc_terms = parse_goslim(doc, "cellular_component")
    mf_terms = parse_goslim(doc, "molecular_function", drop=GO_MF_DROP)
    with open(cc_path, "w") as f:
        json.dump(cc_terms, f, indent=2)
    with open(mf_path, "w") as f:
        json.dump(mf_terms, f, indent=2)
    print(f"  Wrote {len(cc_terms)} GO CC slim terms -> {cc_path}")
    print(f"  Wrote {len(mf_terms)} GO MF slim terms -> {mf_path}")


def fetch_reactome_l1(out_dir: str, force: bool):
    path = os.path.join(out_dir, "reactome_l1.json")
    if not force and os.path.exists(path):
        print(f"  Cached: {path}")
        return
    print(f"  Fetching {REACTOME_TOPLEVEL_URL} ...")
    doc = fetch_json(REACTOME_TOPLEVEL_URL)
    terms = []
    for entry in doc:
        terms.append(
            {
                "term_id": entry["stId"],
                "term_label": entry["displayName"],
                "definition": "",
            }
        )
    terms.sort(key=lambda t: t["term_label"])
    with open(path, "w") as f:
        json.dump(terms, f, indent=2)
    print(f"  Wrote {len(terms)} Reactome L1 pathways -> {path}")


def fetch_corum(out_dir: str, force: bool):
    path = os.path.join(out_dir, "corum.json")
    if not force and os.path.exists(path):
        print(f"  Cached: {path}")
        return
    print(f"  Fetching {CORUM_URL} ...")
    try:
        r = requests.get(CORUM_URL, headers=UA, timeout=120)
        r.raise_for_status()
    except requests.RequestException as e:
        print(f"  WARN: CORUM download failed ({e}); writing empty stub.")
        with open(path, "w") as f:
            json.dump([], f)
        return
    try:
        zf = zipfile.ZipFile(io.BytesIO(r.content))
        name = next(n for n in zf.namelist() if n.endswith(".txt"))
        text = zf.read(name).decode("utf-8", errors="replace")
    except Exception as e:
        print(f"  WARN: CORUM parse failed ({e}); writing empty stub.")
        with open(path, "w") as f:
            json.dump([], f)
        return
    lines = text.splitlines()
    header = lines[0].split("\t")
    idx = {h: i for i, h in enumerate(header)}
    id_col = idx.get("ComplexID") or idx.get("complex_id")
    name_col = idx.get("ComplexName") or idx.get("complex_name")
    subs_col = idx.get("subunits(Gene name)") or idx.get("subunits_gene_name")
    if id_col is None or name_col is None or subs_col is None:
        print(f"  WARN: unexpected CORUM columns {header[:10]}; stub.")
        with open(path, "w") as f:
            json.dump([], f)
        return
    entries = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) <= max(id_col, name_col, subs_col):
            continue
        subs = [s.strip() for s in parts[subs_col].split(";") if s.strip()]
        entries.append(
            {
                "corum_id": parts[id_col],
                "name": parts[name_col],
                "subunits": subs,
            }
        )
    with open(path, "w") as f:
        json.dump(entries, f, indent=2)
    print(f"  Wrote {len(entries)} CORUM complexes -> {path}")


def main():
    parser = argparse.ArgumentParser(description="Fetch controlled vocabularies for Affinage")
    parser.add_argument("--force", action="store_true", help="Force re-download")
    parser.add_argument("--cache-dir", default=CACHE_DIR)
    args = parser.parse_args()
    out_dir = os.path.abspath(args.cache_dir)
    os.makedirs(out_dir, exist_ok=True)

    print(f"Vocabulary cache: {out_dir}")
    print("\n[1/3] GO slims (CC + MF)")
    fetch_go_slims(out_dir, args.force)
    print("\n[2/3] Reactome Level 1 pathways")
    fetch_reactome_l1(out_dir, args.force)
    print("\n[3/3] CORUM human complexes")
    fetch_corum(out_dir, args.force)
    print("\nDone.")


if __name__ == "__main__":
    main()
