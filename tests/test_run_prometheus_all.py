"""Tests for scripts/run_prometheus_all.py — comparison matrix and resumability.

No GPU, no prometheus, no VLLM.  Tests that:
  - COMPARISONS generates the expected count and structure
  - every entry has the correct type/wiring
  - resumability correctly detects done/not-done for faithfulness and pairwise
  - --dry-run exits without attempting a model load
  - --only rejects unknown names with a clear error
"""

from __future__ import annotations

import json
import sqlite3
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _import():
    import scripts.run_prometheus_all as rpa

    return rpa


# ---------------------------------------------------------------------------
# Matrix structure
# ---------------------------------------------------------------------------


def test_comparisons_count():
    """Matrix should have exactly 31 entries.

    Axis 1 (faithfulness):  1 winning + 9 variants              = 10
      (full-text EXCLUDED — reference parses to intros, confounded)
    Axis 2a (vs uniprot):   1 winning + 1 fulltext + 9 variants = 11
    Axis 2b (winning-vs-X): 1 fulltext + 9 variants             = 10
    Total                                                        = 31
    """
    rpa = _import()
    assert len(rpa.COMPARISONS) == 31


def test_all_names_are_unique():
    rpa = _import()
    names = [c.name for c in rpa.COMPARISONS]
    assert len(names) == len(set(names)), "Duplicate comparison names found"


def test_faithfulness_entries_have_correct_type():
    rpa = _import()
    faith = [c for c in rpa.COMPARISONS if isinstance(c, rpa.FaithfulnessComparison)]
    assert len(faith) == 10  # 1 winning + 9 variants (full-text excluded)


def test_pairwise_entries_have_correct_type():
    rpa = _import()
    pair = [c for c in rpa.COMPARISONS if isinstance(c, rpa.PairwiseComparison)]
    assert len(pair) == 21  # 11 vs-uniprot + 10 winning-vs-X (fulltext + 9 variants)


def test_faithfulness_abstract_wiring():
    rpa = _import()
    c = next(x for x in rpa.COMPARISONS if x.name == "faithfulness_abstract")
    assert isinstance(c, rpa.FaithfulnessComparison)
    assert c.db == Path("results/100_gene.db")
    assert c.prep_dir == Path("results/.prep")
    assert c.out == Path("results/cohort/faithfulness_abstract")


def test_faithfulness_fulltext_excluded():
    """Full-text is compared on quality only (pairwise), never faithfulness —
    its references parse to paper intros, which confounds claim-level scoring."""
    rpa = _import()
    faith_names = {c.name for c in rpa.COMPARISONS if isinstance(c, rpa.FaithfulnessComparison)}
    assert "faithfulness_fulltext" not in faith_names
    # but the full-text QUALITY comparison must still be present
    pair_names = {c.name for c in rpa.COMPARISONS if isinstance(c, rpa.PairwiseComparison)}
    assert "pairwise_winning_vs_fulltext" in pair_names


def test_faithfulness_variant_uses_winning_prep():
    """All ablation variant faithfulness entries must use results/.prep."""
    rpa = _import()
    for v in rpa._ABLATION_VARIANTS:
        c = next(x for x in rpa.COMPARISONS if x.name == f"faithfulness_variant_{v}")
        assert isinstance(c, rpa.FaithfulnessComparison)
        assert c.db == Path(f"results/ablation/{v}.db")
        assert c.prep_dir == Path("results/.prep"), (
            f"variant {v} faithfulness must use results/.prep (not a variant-specific dir)"
        )


def test_pairwise_abstract_vs_uniprot_wiring():
    rpa = _import()
    c = next(x for x in rpa.COMPARISONS if x.name == "pairwise_abstract_vs_uniprot")
    assert isinstance(c, rpa.PairwiseComparison)
    assert c.db == Path("results/100_gene.db")
    assert c.reference == "uniprot"
    assert c.uniprot_db == Path("results/affinage.db"), (
        "UniProt text must come from affinage.db (which has gene_uniprot), not 100_gene.db"
    )


def test_pairwise_variant_vs_uniprot_uses_affinage_db():
    """All variant-vs-uniprot pairwise entries must source UniProt from affinage.db."""
    rpa = _import()
    for v in rpa._ABLATION_VARIANTS:
        c = next(x for x in rpa.COMPARISONS if x.name == f"pairwise_variant_{v}_vs_uniprot")
        assert isinstance(c, rpa.PairwiseComparison)
        assert c.reference == "uniprot"
        assert c.uniprot_db == Path("results/affinage.db"), (
            f"variant {v} vs-uniprot must use affinage.db as UniProt source"
        )


def test_pairwise_winning_vs_x_uses_winning_as_candidate():
    """All winning-vs-X pairwise entries must have db=100_gene.db as the candidate."""
    rpa = _import()
    for v in rpa._ABLATION_VARIANTS:
        c = next(x for x in rpa.COMPARISONS if x.name == f"pairwise_winning_vs_{v}")
        assert isinstance(c, rpa.PairwiseComparison)
        assert c.db == Path("results/100_gene.db")
        assert c.reference == "baseline"
        assert c.reference_db == Path(f"results/ablation/{v}.db")


def test_pairwise_winning_vs_fulltext_wiring():
    rpa = _import()
    c = next(x for x in rpa.COMPARISONS if x.name == "pairwise_winning_vs_fulltext")
    assert isinstance(c, rpa.PairwiseComparison)
    assert c.db == Path("results/100_gene.db")
    assert c.reference == "baseline"
    assert c.reference_db == Path("results/cohort/fulltext.db")


def test_no_ablation_excluded_variants_in_matrix():
    """Excluded variants (direct_o48, direct_s46, s46_o48) must not appear."""
    rpa = _import()
    names_str = " ".join(c.name for c in rpa.COMPARISONS)
    for excluded in ("direct_o48", "direct_s46", "s46_o48"):
        assert excluded not in names_str, (
            f"Excluded variant {excluded} should not appear in comparison names"
        )


# ---------------------------------------------------------------------------
# Resumability
# ---------------------------------------------------------------------------


def _write_summary(out: Path, data: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(data))


def test_faithfulness_done_when_judged_claims_positive(tmp_path):
    rpa = _import()
    out = tmp_path / "faith_out"
    _write_summary(out, {"judged_claims": 42, "genes": 10})
    assert rpa._is_faithfulness_done(out) is True


def test_faithfulness_not_done_when_judged_claims_zero(tmp_path):
    """The buggy full-text null result (judged_claims=0) must NOT be treated as done."""
    rpa = _import()
    out = tmp_path / "faith_out"
    _write_summary(out, {"judged_claims": 0, "genes": 76})
    assert rpa._is_faithfulness_done(out) is False


def test_faithfulness_not_done_when_summary_missing(tmp_path):
    rpa = _import()
    out = tmp_path / "no_summary"
    assert rpa._is_faithfulness_done(out) is False


def test_pairwise_done_when_n_positive(tmp_path):
    rpa = _import()
    out = tmp_path / "pair_out"
    _write_summary(out, {"n": 99, "counts": {"win": 70, "loss": 20, "tie": 9}})
    assert rpa._is_pairwise_done(out) is True


def test_pairwise_not_done_when_n_zero(tmp_path):
    rpa = _import()
    out = tmp_path / "pair_out"
    _write_summary(out, {"n": 0, "counts": {}})
    assert rpa._is_pairwise_done(out) is False


def test_pairwise_not_done_when_summary_missing(tmp_path):
    rpa = _import()
    out = tmp_path / "no_summary"
    assert rpa._is_pairwise_done(out) is False


def test_is_done_dispatch_faithfulness(tmp_path):
    """_is_done delegates to faithfulness check for FaithfulnessComparison."""
    rpa = _import()
    out = tmp_path / "f_out"
    c = rpa.FaithfulnessComparison(name="test", db=Path("x.db"), prep_dir=Path(".prep"), out=out)
    assert rpa._is_done(c) is False
    _write_summary(out, {"judged_claims": 5})
    assert rpa._is_done(c) is True


def test_is_done_dispatch_pairwise(tmp_path):
    """_is_done delegates to pairwise check for PairwiseComparison."""
    rpa = _import()
    out = tmp_path / "p_out"
    c = rpa.PairwiseComparison(name="test", db=Path("x.db"), out=out)
    assert rpa._is_done(c) is False
    _write_summary(out, {"n": 10})
    assert rpa._is_done(c) is True


# ---------------------------------------------------------------------------
# CLI / --dry-run
# ---------------------------------------------------------------------------


def test_dry_run_exits_zero(monkeypatch, capsys):
    """--dry-run prints the comparison list and exits without loading the model."""
    rpa = _import()
    monkeypatch.setattr(sys, "argv", ["run_prometheus_all.py", "--dry-run"])
    rpa.main()  # must not raise or call VLLM
    out = capsys.readouterr().out
    assert "faithfulness_abstract" in out
    assert "pairwise_abstract_vs_uniprot" in out
    assert "pairwise_winning_vs_fulltext" in out
    # all 31 entries should appear
    assert "31 comparison(s)" in out


def test_dry_run_shows_all_variants(monkeypatch, capsys):
    rpa = _import()
    monkeypatch.setattr(sys, "argv", ["run_prometheus_all.py", "--dry-run"])
    rpa.main()
    out = capsys.readouterr().out
    for v in rpa._ABLATION_VARIANTS:
        assert v in out


def test_only_rejects_unknown_name(monkeypatch):
    """--only with an unknown name should exit with an error message."""
    rpa = _import()
    monkeypatch.setattr(sys, "argv", ["run_prometheus_all.py", "--only", "does_not_exist"])
    try:
        rpa.main()
        assert False, "expected SystemExit"
    except SystemExit as exc:
        assert exc.code != 0


# ---------------------------------------------------------------------------
# UniProt source via run_pairwise uniprot_db parameter
# ---------------------------------------------------------------------------


def test_run_pairwise_accepts_uniprot_db(tmp_path):
    """run_pairwise passes uniprot_db through to load_cohort.

    We verify the parameter is threaded by patching load_cohort and inspecting
    the kwargs — no GPU, no judge needed.
    """
    from unittest.mock import MagicMock, patch

    import scripts.run_pairwise_eval as rpe

    candidate_db = tmp_path / "cand.db"
    uniprot_db = tmp_path / "affinage.db"
    out = tmp_path / "out"

    # load_cohort returns empty list -> run_pairwise raises ValueError
    with patch.object(rpe, "load_cohort", return_value=[]) as mock_lc:
        try:
            rpe.run_pairwise(
                judge=MagicMock(),
                db=candidate_db,
                out=out,
                reference="uniprot",
                uniprot_db=uniprot_db,
            )
        except ValueError:
            pass  # empty cohort raises ValueError — expected
        mock_lc.assert_called_once()
        kwargs = mock_lc.call_args.kwargs
        args = mock_lc.call_args.args
        # uniprot_db must be forwarded
        assert kwargs.get("uniprot_db") == uniprot_db or (len(args) >= 6 and args[5] == uniprot_db)


def test_load_cohort_uniprot_db_overrides_reference_db(tmp_path):
    """When uniprot_db is supplied, UniProt text is read from it, not reference_db_path."""
    import scripts.run_pairwise_eval as rpe

    cand_db = tmp_path / "cand.db"
    ref_db = tmp_path / "ref.db"
    uni_db = tmp_path / "uni.db"

    narrative = "A" * 120

    # candidate DB: has gene_mechanistic_narrative
    c = sqlite3.connect(str(cand_db))
    c.execute("CREATE TABLE gene_mechanistic_narrative (gene TEXT, mechanistic_narrative TEXT)")
    c.execute("INSERT INTO gene_mechanistic_narrative VALUES ('BRCA1', ?)", (narrative,))
    c.commit()
    c.close()

    # reference_db: has NO gene_uniprot (would fail if queried for uniprot)
    r = sqlite3.connect(str(ref_db))
    r.execute("CREATE TABLE some_other_table (x INT)")
    r.commit()
    r.close()

    # uniprot_db: has gene_uniprot
    u = sqlite3.connect(str(uni_db))
    u.execute("CREATE TABLE gene_uniprot (gene TEXT, function_text TEXT)")
    u.execute("INSERT INTO gene_uniprot VALUES ('BRCA1', ?)", ("U" * 70,))
    u.commit()
    u.close()

    cohort = rpe.load_cohort(cand_db, "uniprot", ref_db, None, 0, uniprot_db=uni_db)
    assert len(cohort) == 1
    gene, cand, opp = cohort[0]
    assert gene == "BRCA1"
    assert opp == "U" * 70
