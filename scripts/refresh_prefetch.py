#!/usr/bin/env python3
"""Refresh prefetch_data on existing result JSONs — no Claude API calls.

Walks results/*.json, re-runs fetch_gene_context_structured for each gene,
replaces the prefetch_data field in-place, and leaves timeline / narrative /
stage1_raw / stage2_raw / cost / corpus_meta untouched. Rebuilds the viewer.

Use after upgrading the prefetch schema (e.g. swapping GTEx → HPA tissue
specificity, adding alias resolution, etc.) so existing runs get the new
structured data without paying for a full Stage 1 + Stage 2 rerun.
"""

from __future__ import annotations

import json
import logging
import re
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from affinage.prefetch import fetch_gene_context_structured

RESULTS_DIR = Path(__file__).parent.parent / "results"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("refresh_prefetch")


def _latest_per_gene() -> dict[str, Path]:
    """Return {gene: latest_result_path} picking the newest timestamp per gene."""
    by_gene: dict[str, Path] = {}
    for path in sorted(RESULTS_DIR.glob("*.json")):
        if path.name.startswith("viewer"):
            continue
        m = re.match(r"^([A-Z0-9]+)_(\d{4}-\d{2}-\d{2})", path.stem)
        if not m:
            continue
        gene = m.group(1)
        if gene not in by_gene or path.name > by_gene[gene].name:
            by_gene[gene] = path
    return by_gene


def _refresh_one(path: Path) -> bool:
    """Re-run prefetch for one record, write back in place. Returns True on success."""
    record = json.loads(path.read_text())
    gene = record.get("gene", "")
    if not gene:
        logger.warning(f"{path.name}: no gene field, skipping")
        return False
    try:
        new_prefetch = fetch_gene_context_structured(gene)
    except Exception as e:
        logger.error(f"{gene}: prefetch failed — {e}")
        return False

    record["prefetch_data"] = new_prefetch
    path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return True


def main():
    targets = _latest_per_gene()
    if not targets:
        print("No result JSONs found.")
        sys.exit(1)

    print(f"Refreshing prefetch_data for {len(targets)} genes...")
    ok = 0
    for gene, path in sorted(targets.items()):
        if _refresh_one(path):
            ok += 1
            pf = json.loads(path.read_text())["prefetch_data"]
            hpa = pf.get("hpa", {})
            dm = pf.get("depmap", {})
            if dm.get("classification"):
                dm_cls = dm["classification"]
            elif dm.get("is_common_essential"):
                dm_cls = "CE"
            elif not dm.get("has_data"):
                dm_cls = "no data"
            else:
                dm_cls = "not essential"
            print(f"  {gene}: DepMap={dm_cls}, HPA tissue={hpa.get('tissue_specificity', '—')}")

    print(f"\nRefreshed {ok}/{len(targets)} records")

    # Rebuild viewer
    print("Rebuilding viewer...")
    sys.path.insert(0, str(Path(__file__).parent))
    from build_viewer import build_html, load_records
    all_records = load_records()
    html = build_html(all_records)
    ts = datetime.now().strftime("%Y-%m-%dT%H%M%S")
    viewer_path = RESULTS_DIR / f"viewer_{ts}.html"
    viewer_path.write_text(html, encoding="utf-8")
    (RESULTS_DIR / "viewer.html").write_text(html, encoding="utf-8")
    print(f"Viewer: {viewer_path}")


if __name__ == "__main__":
    main()
