"""Tests for scripts/run_pairwise_eval.py — two-DB load_cohort logic.

All tests use SQLite fixture DBs in tmp_path. No GPU, no prometheus, no
live API calls.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

# ---------------------------------------------------------------------------
# Helpers to build fixture DBs
# ---------------------------------------------------------------------------

_LONG_NARRATIVE = "A" * 110  # length > 100 — passes the filter
_REFUSAL = "Insufficient on-target evidence to annotate."  # matches _REFUSAL regex
_BASELINE_NARRATIVE = "Baseline text — describes mechanism in detail." + " x" * 40  # > 100 chars


def _make_candidate_db(tmp_path: Path, genes: dict[str, str]) -> Path:
    """Create a DB with gene_mechanistic_narrative rows only (no gene_uniprot)."""
    db = tmp_path / "candidate.db"
    con = sqlite3.connect(str(db))
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    for gene, narrative in genes.items():
        con.execute("INSERT INTO gene_mechanistic_narrative VALUES (?, ?)", (gene, narrative))
    con.commit()
    con.close()
    return db


def _make_reference_db(
    tmp_path: Path,
    uniprot: dict[str, str] | None = None,
    narratives: dict[str, str] | None = None,
    suffix: str = "reference",
) -> Path:
    """Create a DB with gene_uniprot and/or gene_mechanistic_narrative."""
    db = tmp_path / f"{suffix}.db"
    con = sqlite3.connect(str(db))
    if uniprot is not None:
        con.execute("CREATE TABLE gene_uniprot (gene TEXT PRIMARY KEY, function_text TEXT)")
        for gene, text in uniprot.items():
            con.execute("INSERT INTO gene_uniprot VALUES (?, ?)", (gene, text))
    if narratives is not None:
        con.execute(
            "CREATE TABLE gene_mechanistic_narrative "
            "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
        )
        for gene, text in narratives.items():
            con.execute("INSERT INTO gene_mechanistic_narrative VALUES (?, ?)", (gene, text))
    con.commit()
    con.close()
    return db


def _import():
    import scripts.run_pairwise_eval as rpe

    return rpe


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


def test_load_cohort_uniprot_mode_uses_reference_db_for_uniprot(tmp_path):
    """uniprot mode: candidate narrative from candidate DB, opponent from
    reference DB's gene_uniprot.function_text."""
    candidate_db = _make_candidate_db(tmp_path, {"TP53": _LONG_NARRATIVE})
    # reference has gene_uniprot but no gene_mechanistic_narrative
    uniprot_text = "U" * 70  # length > 60
    reference_db = _make_reference_db(tmp_path, uniprot={"TP53": uniprot_text})

    rpe = _import()
    cohort = rpe.load_cohort(candidate_db, "uniprot", reference_db, None, 0)

    assert len(cohort) == 1
    gene, candidate, opponent = cohort[0]
    assert gene == "TP53"
    assert candidate == _LONG_NARRATIVE
    assert opponent == uniprot_text


def test_load_cohort_baseline_mode_pairs_candidate_against_baseline_narrative(tmp_path):
    """baseline mode: candidate narrative from candidate DB, opponent from
    reference DB's gene_mechanistic_narrative."""
    candidate_db = _make_candidate_db(tmp_path, {"TP53": "candidate text " + "x" * 100})
    reference_db = _make_reference_db(tmp_path, narratives={"TP53": _BASELINE_NARRATIVE})

    rpe = _import()
    cohort = rpe.load_cohort(candidate_db, "baseline", reference_db, None, 0)

    assert len(cohort) == 1
    gene, candidate, opponent = cohort[0]
    assert gene == "TP53"
    assert "candidate text" in candidate
    assert opponent == _BASELINE_NARRATIVE


def test_load_cohort_baseline_mode_excludes_baseline_refusals(tmp_path):
    """baseline mode: genes whose baseline narrative is a refusal are excluded (no
    meaningful pair to compare against)."""
    candidate_db = _make_candidate_db(tmp_path, {"X": _LONG_NARRATIVE, "Y": _LONG_NARRATIVE})
    reference_db = _make_reference_db(
        tmp_path,
        narratives={
            "X": _REFUSAL,  # baseline refusal — should be excluded
            "Y": _BASELINE_NARRATIVE,  # real baseline narrative — should be included
        },
    )

    rpe = _import()
    cohort = rpe.load_cohort(candidate_db, "baseline", reference_db, None, 0)

    genes = [g for g, _, _ in cohort]
    assert "X" not in genes
    assert "Y" in genes


def test_load_cohort_uniprot_mode_excludes_candidate_refusals(tmp_path):
    """Candidate narratives that are refusals are excluded in uniprot mode."""
    candidate_db = _make_candidate_db(tmp_path, {"GOOD": _LONG_NARRATIVE, "BAD": _REFUSAL})
    uniprot_text = "U" * 70
    reference_db = _make_reference_db(tmp_path, uniprot={"GOOD": uniprot_text, "BAD": uniprot_text})

    rpe = _import()
    cohort = rpe.load_cohort(candidate_db, "uniprot", reference_db, None, 0)

    genes = [g for g, _, _ in cohort]
    assert "GOOD" in genes
    assert "BAD" not in genes


def test_load_cohort_uniprot_mode_default_invocation_single_db(tmp_path):
    """Single-DB invocation: candidate==reference preserves production compat.

    When reference_db == candidate_db and the DB has both
    gene_mechanistic_narrative and gene_uniprot, the result is the same as
    the old single-DB JOIN.
    """
    db = tmp_path / "affinage.db"
    con = sqlite3.connect(str(db))
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    con.execute("CREATE TABLE gene_uniprot (gene TEXT PRIMARY KEY, function_text TEXT)")
    narrative = _LONG_NARRATIVE
    uniprot = "U" * 70
    con.execute("INSERT INTO gene_mechanistic_narrative VALUES ('TP53', ?)", (narrative,))
    con.execute("INSERT INTO gene_uniprot VALUES ('TP53', ?)", (uniprot,))
    con.commit()
    con.close()

    rpe = _import()
    cohort = rpe.load_cohort(db, "uniprot", db, None, 0)

    assert len(cohort) == 1
    gene, cand, opp = cohort[0]
    assert gene == "TP53"
    assert cand == narrative
    assert opp == uniprot


def test_load_cohort_limit_respected(tmp_path):
    """--limit samples the cohort down to N genes."""
    genes = {f"G{i:03d}": _LONG_NARRATIVE for i in range(20)}
    candidate_db = _make_candidate_db(tmp_path, genes)
    uniprot = {f"G{i:03d}": "U" * 70 for i in range(20)}
    reference_db = _make_reference_db(tmp_path, uniprot=uniprot)

    rpe = _import()
    cohort = rpe.load_cohort(candidate_db, "uniprot", reference_db, limit=5, seed=42)

    assert len(cohort) == 5


def _make_genome_db(tmp_path: Path, uniprot_fn: dict[str, str], suffix: str = "genome") -> Path:
    """DB shaped like a freshly-built genome/variant DB: gene_mechanistic_narrative
    plus a genes table carrying prefetch_data_json, but NO gene_uniprot table."""
    import json

    db = tmp_path / f"{suffix}.db"
    con = sqlite3.connect(str(db))
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    con.execute("CREATE TABLE genes (gene TEXT PRIMARY KEY, prefetch_data_json TEXT)")
    for gene, fn in uniprot_fn.items():
        con.execute("INSERT INTO gene_mechanistic_narrative VALUES (?, ?)", (gene, _LONG_NARRATIVE))
        con.execute(
            "INSERT INTO genes VALUES (?, ?)",
            (gene, json.dumps({"uniprot": {"function": fn}})),
        )
    con.commit()
    con.close()
    return db


def test_load_uniprot_text_falls_back_to_prefetch_data_json(tmp_path):
    """A DB with no gene_uniprot table reads function text from
    genes.prefetch_data_json -> uniprot.function (the genome/variant DB shape)."""
    rpe = _import()
    db = _make_genome_db(tmp_path, {"TP53": "U" * 200, "SHORT": "x" * 30})
    text = rpe._load_uniprot_text(db)
    assert text["TP53"] == "U" * 200
    assert "SHORT" not in text  # length <= 60 filtered out


def test_load_cohort_uniprot_mode_works_without_gene_uniprot(tmp_path):
    """Full load_cohort uniprot path on a genome-shaped DB (no gene_uniprot)."""
    rpe = _import()
    db = _make_genome_db(tmp_path, {"TP53": "U" * 200})
    cohort = rpe.load_cohort(db, "uniprot", db, None, 0, uniprot_db=db)
    assert [g for g, _, _ in cohort] == ["TP53"]
    assert cohort[0][2] == "U" * 200


def test_load_uniprot_text_falls_back_when_table_empty(tmp_path):
    """An EMPTY gene_uniprot table (e.g. mid-rebuild by materialize_web_projections)
    must fall back to prefetch_data_json, not return {} — guards the race that
    killed a genome eval mid-run."""
    import json

    rpe = _import()
    db = tmp_path / "empty_uniprot.db"
    con = sqlite3.connect(str(db))
    con.execute("CREATE TABLE gene_uniprot (gene TEXT PRIMARY KEY, function_text TEXT)")  # empty
    con.execute("CREATE TABLE genes (gene TEXT PRIMARY KEY, prefetch_data_json TEXT)")
    con.execute(
        "INSERT INTO genes VALUES (?, ?)",
        ("TP53", json.dumps({"uniprot": {"function": "U" * 200}})),
    )
    con.commit()
    con.close()
    text = rpe._load_uniprot_text(db)
    assert text["TP53"] == "U" * 200  # fell back to prefetch despite the empty table


def test_load_cohort_missing_uniprot_table_exits_with_hint(tmp_path):
    """uniprot mode: reference DB without gene_uniprot raises SystemExit with
    a --reference-db hint, not a raw OperationalError traceback."""
    candidate_db = _make_candidate_db(tmp_path, {"TP53": _LONG_NARRATIVE})
    # reference DB has only gene_mechanistic_narrative — no gene_uniprot
    reference_db = _make_reference_db(
        tmp_path, narratives={"TP53": _BASELINE_NARRATIVE}, suffix="ref_no_uniprot"
    )

    rpe = _import()
    import pytest

    with pytest.raises(SystemExit) as exc_info:
        rpe.load_cohort(candidate_db, "uniprot", reference_db, None, 0)

    assert "--reference-db" in str(exc_info.value.code)


def test_load_cohort_missing_narrative_table_baseline_mode_exits_with_hint(tmp_path):
    """baseline mode: reference DB without gene_mechanistic_narrative raises SystemExit
    with a --reference-db hint."""
    candidate_db = _make_candidate_db(tmp_path, {"TP53": _LONG_NARRATIVE})
    # reference DB has only gene_uniprot — no gene_mechanistic_narrative
    reference_db = _make_reference_db(
        tmp_path, uniprot={"TP53": "U" * 70}, suffix="ref_no_narrative"
    )

    rpe = _import()
    import pytest

    with pytest.raises(SystemExit) as exc_info:
        rpe.load_cohort(candidate_db, "baseline", reference_db, None, 0)

    assert "--reference-db" in str(exc_info.value.code)


# ---------------------------------------------------------------------------
# Chunked / resumable run_pairwise (fake judge — no GPU)
# ---------------------------------------------------------------------------


class _FakeJudge:
    """relative_grade that always picks "A"; records each call's instructions."""

    def __init__(self):
        self.calls: list[list[str]] = []

    def relative_grade(self, instructions, responses_A, responses_B, rubric, reference_answers):
        self.calls.append(list(instructions))
        n = len(instructions)
        return ["feedback"] * n, ["A"] * n


def _pairwise_db(tmp_path: Path, genes: list[str]) -> Path:
    """Candidate + uniprot in one DB so a single --db path drives run_pairwise."""
    db = tmp_path / "pairwise.db"
    con = sqlite3.connect(str(db))
    con.execute(
        "CREATE TABLE gene_mechanistic_narrative "
        "(gene TEXT PRIMARY KEY, mechanistic_narrative TEXT)"
    )
    con.execute("CREATE TABLE gene_uniprot (gene TEXT PRIMARY KEY, function_text TEXT)")
    for g in genes:
        con.execute("INSERT INTO gene_mechanistic_narrative VALUES (?, ?)", (g, _LONG_NARRATIVE))
        con.execute("INSERT INTO gene_uniprot VALUES (?, ?)", (g, "U" * 70))
    con.commit()
    con.close()
    return db


def test_chunked_run_matches_single_batch(tmp_path):
    """chunk_size=2 over 5 genes yields the same summary/verdicts as chunk_size=0."""
    rpe = _import()
    genes = ["E", "A", "C", "B", "D"]
    db = _pairwise_db(tmp_path, genes)

    out0 = tmp_path / "out0"
    rpe.run_pairwise(_FakeJudge(), db, out0, reference="uniprot", limit=None, chunk_size=0)
    outc = tmp_path / "outc"
    rpe.run_pairwise(_FakeJudge(), db, outc, reference="uniprot", limit=None, chunk_size=2)

    import json

    s0 = json.loads((out0 / "summary.json").read_text())
    sc = json.loads((outc / "summary.json").read_text())
    assert s0 == sc

    v0 = sorted((out0 / "verdicts.csv").read_text().splitlines()[1:])
    vc = sorted((outc / "verdicts.csv").read_text().splitlines()[1:])
    assert v0 == vc


def test_chunked_run_resumes_from_checkpoint(tmp_path):
    """Pre-populating feedbacks.json with 2 genes makes a resumed run judge only
    the remaining 3, while the final summary still covers all 5."""
    rpe = _import()
    import json

    genes = ["GENE1", "GENE2", "GENE3", "GENE4", "GENE5"]
    db = _pairwise_db(tmp_path, genes)
    out = tmp_path / "out"
    out.mkdir()

    # Crash after first chunk: GENE1, GENE2 already done (sorted order).
    prior = [
        {
            "gene": g,
            "verdict": "win",
            "pick_ab": "A",
            "pick_ba": "B",
            "feedback_ab": "f",
            "feedback_ba": "f",
        }
        for g in ("GENE1", "GENE2")
    ]
    (out / "feedbacks.json").write_text(json.dumps(prior))

    judge = _FakeJudge()
    agg = rpe.run_pairwise(judge, db, out, reference="uniprot", limit=None, chunk_size=2)

    judged_instructions = "\n".join(i for call in judge.calls for i in call)
    for g in ("GENE3", "GENE4", "GENE5"):
        assert g in judged_instructions
    for g in ("GENE1", "GENE2"):
        assert g not in judged_instructions

    final = json.loads((out / "feedbacks.json").read_text())
    assert sorted(r["gene"] for r in final) == genes
    assert agg["n"] == 5


def test_chunked_run_corrupt_checkpoint_starts_fresh(tmp_path):
    """A corrupt feedbacks.json is ignored; the run judges the full cohort."""
    rpe = _import()
    import json

    genes = ["A", "B", "C"]
    db = _pairwise_db(tmp_path, genes)
    out = tmp_path / "out"
    out.mkdir()
    (out / "feedbacks.json").write_text("{ not valid json")

    judge = _FakeJudge()
    agg = rpe.run_pairwise(judge, db, out, reference="uniprot", limit=None, chunk_size=2)

    assert agg["n"] == 3
    final = json.loads((out / "feedbacks.json").read_text())
    assert sorted(r["gene"] for r in final) == genes
