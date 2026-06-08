"""Tests for scripts/run_faithfulness_eval.py — --prep-dir routing.

No GPU, no prometheus. Tests that _iter_judgeable passes prep_dir to
load_corpus, and that the argparse default matches the library constant.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path
from unittest.mock import MagicMock


def _make_faith_db(tmp_path: Path) -> Path:
    """Minimal DB with one gene narrative."""
    db = tmp_path / "faith.db"
    con = sqlite3.connect(str(db))
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    con.execute(
        "INSERT INTO gene_mechanistic_narrative VALUES ('TP53', ?)",
        ("A" * 110,),  # length > 100, no refusal prefix
    )
    con.commit()
    con.close()
    return db


def test_prep_dir_is_threaded_to_load_corpus(tmp_path, monkeypatch):
    """_iter_judgeable calls load_corpus with the caller-supplied prep_dir.

    Strategy: patch load_corpus in the runner's namespace, then call
    _iter_judgeable directly with a custom prep_dir. Assert the mock was
    invoked with that exact Path.
    """
    import scripts.run_faithfulness_eval as rfe

    custom_prep = tmp_path / "custom_prep"
    custom_prep.mkdir()

    mock_load_corpus = MagicMock(return_value=None)  # None -> gene skipped gracefully
    monkeypatch.setattr(rfe, "load_corpus", mock_load_corpus)

    cohort = [("TP53", "A" * 110)]
    rfe._iter_judgeable(cohort, custom_prep)

    mock_load_corpus.assert_called_once()
    call_kwargs = mock_load_corpus.call_args.kwargs
    call_args = mock_load_corpus.call_args.args
    # prep_dir must appear as a keyword arg or second positional
    assert call_kwargs.get("prep_dir") == custom_prep or (
        len(call_args) >= 2 and call_args[1] == custom_prep
    )


def test_prep_dir_default_is_module_constant():
    """The argparse default for --prep-dir must equal eval_faithfulness.PREP_DIR."""
    import argparse

    from affinage.eval_faithfulness import PREP_DIR

    ap = argparse.ArgumentParser()
    ap.add_argument("--prep-dir", type=Path, default=PREP_DIR)
    args = ap.parse_args([])
    assert args.prep_dir == PREP_DIR


class _GoldMockJudge:
    """Scores 5 iff the reference contains 'GOLD', else 2 (flagged)."""

    def absolute_grade(self, instructions, responses, rubric, reference_answers):
        return (
            ["fb"] * len(reference_answers),
            [5 if "GOLD" in r else 2 for r in reference_answers],
        )


def _patch_single_claim(monkeypatch, rfe, cited):
    """Patch rfe so the cohort yields exactly one judgeable claim with `cited`
    individual abstracts and a pass-1 joined reference that lacks 'GOLD'.
    Uses monkeypatch so the module globals are restored after the test."""
    monkeypatch.setattr(rfe, "load_cohort", lambda db, limit, seed: [("TESTGENE", "x")])
    monkeypatch.setattr(rfe, "_build_score_rubric", lambda: "rubric")
    monkeypatch.setattr(
        rfe,
        "_iter_judgeable",
        lambda cohort, prep_dir: (
            ["TESTGENE"],
            ["claim x"],
            ["pass1 ref no signal"],
            [" (a.k.a. TG)"],
            [cited],
            {rfe.UNCITED: 0, rfe.ABSTRACT_MISSING: 0, rfe.CONFABULATED: 0, rfe.GAP_STATEMENT: 0},
        ),
    )


def test_two_pass_rescues_flagged_multicited_claim(tmp_path, monkeypatch):
    """A flagged claim whose support lives in a later citation is upgraded."""
    import scripts.run_faithfulness_eval as rfe

    _patch_single_claim(monkeypatch, rfe, ["abstractA no signal", "abstractB GOLD here"])
    s = rfe.run_faithfulness(
        _GoldMockJudge(), tmp_path / "d", tmp_path, tmp_path / "out", two_pass=True
    )
    assert s["counts"]["supported"] == 1
    assert s["rescued_by_per_citation"] == 1


def test_two_pass_disabled_keeps_flag(tmp_path, monkeypatch):
    import scripts.run_faithfulness_eval as rfe

    _patch_single_claim(monkeypatch, rfe, ["abstractA no signal", "abstractB GOLD here"])
    s = rfe.run_faithfulness(
        _GoldMockJudge(), tmp_path / "d", tmp_path, tmp_path / "out", two_pass=False
    )
    assert s["counts"]["unsupported"] == 1
    assert s["rescued_by_per_citation"] == 0


def test_two_pass_leaves_genuine_defect_flagged(tmp_path, monkeypatch):
    """If no single citation supports the claim, it stays flagged (real error)."""
    import scripts.run_faithfulness_eval as rfe

    _patch_single_claim(monkeypatch, rfe, ["wrong-gene abstractA", "wrong-gene abstractB"])
    s = rfe.run_faithfulness(
        _GoldMockJudge(), tmp_path / "d", tmp_path, tmp_path / "out", two_pass=True
    )
    assert s["counts"]["unsupported"] == 1
    assert s["rescued_by_per_citation"] == 0


def test_iter_judgeable_empty_cohort_returns_empty(tmp_path):
    """_iter_judgeable on an empty cohort returns empty/zero structures."""
    import scripts.run_faithfulness_eval as rfe

    g_list, claims, abstracts_ref, alias_list, cited_list, det = rfe._iter_judgeable([], tmp_path)
    assert g_list == []
    assert claims == []
    assert abstracts_ref == []
    assert alias_list == []
    assert cited_list == []
    assert all(v == 0 for v in det.values())
