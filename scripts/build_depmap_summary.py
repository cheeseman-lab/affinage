#!/usr/bin/env python3
"""Download DepMap data and build a gene essentiality summary.

Downloads three files from depmap.org via the portal API:
  - CRISPRGeneEffect.csv        (Chronos scores — for summary stats)
  - CRISPRGeneDependency.csv    (probability of dependency — for dep line counts)
  - CRISPRInferredCommonEssentials.csv  (official CE gene list)

And classifies:
  - Common Essential: from the official pre-computed list
  - Strongly Selective: gene whose dependency scores are >=100x more likely
    under a skewed distribution than a normal distribution
  - Dependent line counts: probability > 0.5 (matches portal exactly)

Usage:
    python scripts/build_depmap_summary.py                                # latest release
    python scripts/build_depmap_summary.py --release "DepMap Public 26Q1" # specific release

    python scripts/build_depmap_summary.py --skip-selective               # CE only (fast)

Output:
    .cache/depmap_gene_summary.csv

Requirements:
    pip install numpy pandas scipy requests
"""

from __future__ import annotations

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

DEPMAP_API = "https://depmap.org/portal/download/api/downloads"
UA = {"User-Agent": "Mozilla/5.0 (compatible; depmap-essentiality-script)"}

CACHE_DIR = os.path.join(os.path.dirname(__file__), os.pardir, ".cache")


# ---------------------------------------------------------------------------
# Download helpers
# ---------------------------------------------------------------------------
def get_depmap_downloads():
    """Query the DepMap portal downloads API."""
    resp = requests.get(DEPMAP_API, headers=UA, timeout=60)
    resp.raise_for_status()
    return resp.json()


def resolve_url(downloads, filename, release):
    """Resolve a download URL from the portal API response."""
    entry = next(
        (
            t
            for t in downloads["table"]
            if t["fileName"] == filename and t["releaseName"] == release
        ),
        None,
    )
    if entry is None:
        available = sorted(
            {t["releaseName"] for t in downloads["table"] if t["fileName"] == filename}
        )
        sys.exit(
            f"'{filename}' not found in release '{release}'.\n"
            f"Available releases with that file: {available}"
        )
    return f"https://depmap.org{entry['downloadUrl']}"


def download_file(url, path):
    """Stream-download with progress."""
    if os.path.exists(path):
        print(f"  Cached: {path}")
        return path
    print(f"  Downloading {os.path.basename(path)} ...")
    with requests.get(url, headers=UA, stream=True, timeout=30) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        downloaded = 0
        with open(path, "wb") as f:
            for chunk in r.iter_content(chunk_size=128 * 1024):
                f.write(chunk)
                downloaded += len(chunk)
                if total and downloaded % (50 * 1024 * 1024) < 128 * 1024:
                    pct = 100 * downloaded / total
                    print(
                        f"    {downloaded / (1024**2):.0f} / "
                        f"{total / (1024**2):.0f} MB ({pct:.0f}%)"
                    )
    print(f"    Done ({os.path.getsize(path) / (1024**2):.1f} MB)")
    return path


# ---------------------------------------------------------------------------
# Strongly Selective
# ---------------------------------------------------------------------------
def classify_strongly_selective(df, lr_threshold=100.0, min_obs=50):
    print("Classifying strongly selective ...")
    results = {}
    log_thresh = np.log(lr_threshold)
    n = len(df.columns)
    for i, gene in enumerate(df.columns):
        if (i + 1) % 4000 == 0:
            print(f"  {i + 1}/{n} ...")
        vals = df[gene].dropna().values
        if len(vals) < min_obs:
            results[gene] = False
            continue
        mu, sigma = stats.norm.fit(vals)
        if sigma < 1e-10:
            results[gene] = False
            continue
        ll_norm = np.sum(stats.norm.logpdf(vals, mu, sigma))
        try:
            a, loc, scale = stats.skewnorm.fit(vals)
            ll_skew = np.sum(stats.skewnorm.logpdf(vals, a, loc, scale))
        except Exception:
            results[gene] = False
            continue
        results[gene] = (ll_skew - ll_norm) > log_thresh
    is_ss = pd.Series(results)
    print(f"  {is_ss.sum()} strongly selective genes")
    return is_ss


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="DepMap gene essentiality — portal-matching classifications"
    )
    parser.add_argument("--release", help="DepMap release name (default: latest)")
    parser.add_argument(
        "--skip-selective", action="store_true", help="Skip strongly selective (saves minutes)"
    )
    parser.add_argument("--cache-dir", default=CACHE_DIR)
    args = parser.parse_args()
    cache_dir = os.path.abspath(args.cache_dir)
    os.makedirs(cache_dir, exist_ok=True)
    out_path = os.path.join(cache_dir, "depmap_gene_summary.csv")

    # ---- resolve URLs ----
    print("Querying DepMap portal API ...")
    downloads = get_depmap_downloads()
    release = args.release
    if release is None:
        release = next(r["releaseName"] for r in downloads["releaseData"] if r["isLatest"])
    tag = release.replace(" ", "_").lower()
    print(f"Release: {release}")

    files_needed = {
        "CRISPRGeneEffect.csv": f"CRISPRGeneEffect_{tag}.csv",
        "CRISPRGeneDependency.csv": f"CRISPRGeneDependency_{tag}.csv",
        "CRISPRInferredCommonEssentials.csv": f"CRISPRInferredCommonEssentials_{tag}.csv",
    }

    paths = {}
    for remote_name, local_name in files_needed.items():
        url = resolve_url(downloads, remote_name, release)
        paths[remote_name] = download_file(url, os.path.join(cache_dir, local_name))

    # ---- load ----
    print("\nLoading gene effect matrix ...")
    effect = pd.read_csv(paths["CRISPRGeneEffect.csv"], index_col=0)
    effect.columns = [c.split(" (")[0] for c in effect.columns]
    print(f"  {effect.shape[0]} cell lines x {effect.shape[1]} genes")

    print("Loading dependency probability matrix ...")
    dep = pd.read_csv(paths["CRISPRGeneDependency.csv"], index_col=0)
    dep.columns = [c.split(" (")[0] for c in dep.columns]
    print(f"  {dep.shape[0]} cell lines x {dep.shape[1]} genes")

    print("Loading official common essentials list ...")
    ce_df = pd.read_csv(paths["CRISPRInferredCommonEssentials.csv"])
    ce_genes = set(ce_df.iloc[:, 0].apply(lambda x: x.split(" (")[0]))
    print(f"  {len(ce_genes)} genes")

    # ---- classify ----
    genes = effect.columns.intersection(dep.columns)

    if args.skip_selective:
        is_ss = pd.Series(False, index=genes)
        print("\nSkipped strongly selective (--skip-selective)")
    else:
        is_ss = classify_strongly_selective(effect[genes])

    # ---- build summary ----
    n_obs = dep[genes].notna().sum(axis=0)
    n_dependent = (dep[genes] > 0.5).sum(axis=0)

    summary = pd.DataFrame(
        {
            "gene": genes,
            "mean_chronos": effect[genes].mean(axis=0).values,
            "median_chronos": effect[genes].median(axis=0).values,
            "std_chronos": effect[genes].std(axis=0).values,
            "n_cell_lines": n_obs.values,
            "n_dependent": n_dependent.values,
            "dependency_fraction": n_dependent.values / n_obs.values,
            "common_essential": [g in ce_genes for g in genes],
            "strongly_selective": [is_ss.get(g, False) for g in genes],
        }
    )

    def label(row):
        tags = []
        if row.common_essential:
            tags.append("Common Essential")
        if row.strongly_selective:
            tags.append("Strongly Selective")
        return ", ".join(tags) or "Not Classified"

    summary["classification"] = summary.apply(label, axis=1)
    summary.sort_values("mean_chronos", inplace=True)
    summary.to_csv(out_path, index=False)

    print(f"\nWrote {len(summary)} genes -> {out_path}")
    print(f"\n{summary.classification.value_counts().to_string()}")


if __name__ == "__main__":
    main()
