"""Tests for affinage/bucket_manifest.py — the cohort bucket single source of truth."""

from __future__ import annotations

import sqlite3
from pathlib import Path

from affinage.bucket_manifest import (
    ABLATION_VARIANTS,
    Bucket,
    cohort_manifest,
    existing_buckets,
    faithfulness_buckets,
    non_winning_buckets,
    winning_bucket,
)


def test_manifest_has_winning_variants_and_fulltext():
    m = cohort_manifest(Path("results"))
    roles = [b.role for b in m]
    assert roles[0] == "winning"
    assert roles.count("variant") == len(ABLATION_VARIANTS)
    assert roles.count("fulltext") == 1
    assert len(m) == 1 + len(ABLATION_VARIANTS) + 1


def test_winning_bucket_paths():
    m = cohort_manifest(Path("results"))
    w = winning_bucket(m)
    assert w.label == "winning"
    assert w.db == Path("results/100_gene.db")
    assert w.prep_dir == Path("results/.prep")


def test_variant_bucket_paths_use_shared_prep():
    m = cohort_manifest(Path("results"))
    variants = [b for b in m if b.role == "variant"]
    for b in variants:
        assert b.db == Path(f"results/ablation/{b.label}.db")
        assert b.prep_dir == Path("results/.prep")  # variants reuse the refreshed abstract prep


def test_fulltext_bucket_uses_its_own_prep():
    m = cohort_manifest(Path("results"))
    ft = next(b for b in m if b.role == "fulltext")
    assert ft.db == Path("results/cohort/fulltext.db")
    assert ft.prep_dir == Path("results/.prep_fulltext")  # the corpus it actually read


def test_with_fulltext_false_drops_the_bucket():
    m = cohort_manifest(Path("results"), with_fulltext=False)
    assert all(b.role != "fulltext" for b in m)
    assert len(m) == 1 + len(ABLATION_VARIANTS)


def test_results_root_is_honored():
    m = cohort_manifest(Path("/tmp/x/results"))
    assert winning_bucket(m).db == Path("/tmp/x/results/100_gene.db")


def test_faithfulness_buckets_exclude_fulltext():
    m = cohort_manifest(Path("results"))
    fb = faithfulness_buckets(m)
    assert all(b.role != "fulltext" for b in fb)
    assert len(fb) == 1 + len(ABLATION_VARIANTS)


def test_non_winning_buckets_exclude_winning():
    m = cohort_manifest(Path("results"))
    nw = non_winning_buckets(m)
    assert all(b.role != "winning" for b in nw)
    assert len(nw) == len(ABLATION_VARIANTS) + 1  # variants + fulltext


def test_existing_buckets_filters_to_on_disk_dbs(tmp_path):
    # Create only the winning db; variants/fulltext absent.
    (tmp_path / "100_gene.db").write_bytes(b"")
    sqlite3.connect(str(tmp_path / "100_gene.db")).close()
    m = cohort_manifest(tmp_path)
    eb = existing_buckets(m)
    assert len(eb) == 1
    assert eb[0].role == "winning"


def test_bucket_is_frozen():
    b = Bucket("x", Path("a.db"), Path(".prep"), "variant")
    try:
        b.label = "y"  # type: ignore[misc]
        assert False, "Bucket should be frozen"
    except Exception:
        pass
