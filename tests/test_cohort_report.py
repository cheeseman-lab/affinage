"""Tests for affinage/cohort_report.py — the Layer-3 cohort aggregator.

No GPU, no network. Builds fake Prometheus summary.json dirs + tiny sqlite DBs
and verifies the aggregator reads them into the camera-ready tables/stats."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from affinage import cohort_report as cr
from affinage.bucket_manifest import cohort_manifest, winning_bucket

# ---------------------------------------------------------------------------
# Fixture builders
# ---------------------------------------------------------------------------


def _write_summary(d: Path, data: dict) -> None:
    d.mkdir(parents=True, exist_ok=True)
    (d / "summary.json").write_text(json.dumps(data))


def _seed_cohort(results_root: Path, *, with_fulltext: bool = False):
    """Lay down a minimal but complete set of summary.json dirs for the winning
    bucket and one variant, returning the manifest."""
    m = cohort_manifest(results_root, with_fulltext=with_fulltext, variants=["s46_o45"])
    cohort = results_root / "cohort"
    # winning
    _write_summary(
        cohort / "faithfulness_abstract",
        {
            "judged_claims": 399,
            "counts": {"supported": 359, "unsupported": 38, "contradicted": 2},
            "faithfulness_rate": 0.90,
            "defect_rate": 0.10,
        },
    )
    _write_summary(
        cohort / "pairwise_abstract_vs_uniprot",
        {
            "n": 59,
            "counts": {"win": 48, "tie": 8, "loss": 3},
            "affinage_win_rate_over_decided": 0.941,
        },
    )
    # variant s46_o45
    _write_summary(
        cohort / "faithfulness_variant_s46_o45",
        {
            "judged_claims": 400,
            "counts": {"supported": 352, "unsupported": 45, "contradicted": 3},
            "faithfulness_rate": 0.879,
            "defect_rate": 0.12,
        },
    )
    _write_summary(
        cohort / "pairwise_variant_s46_o45_vs_uniprot",
        {
            "n": 68,
            "counts": {"win": 52, "tie": 11, "loss": 5},
            "affinage_win_rate_over_decided": 0.91,
        },
    )
    _write_summary(
        cohort / "pairwise_winning_vs_s46_o45",
        {
            "n": 77,
            "counts": {"win": 29, "tie": 36, "loss": 12},
            "affinage_win_rate_over_decided": 0.70,
        },
    )
    return m, cohort


def _make_db_with_audit_and_probes(path: Path):
    from affinage.db import init_db

    init_db(path)
    con = sqlite3.connect(str(path))
    con.execute(
        "INSERT INTO gene_audit_flag (gene, tier, verdict, subtype, uniprot_band, "
        "rules_fired, issue) VALUES (?,?,?,?,?,?,?)",
        ("SLC16A4", "IDENTITY", "flag", "corpus_ungrounded", "rich", "R1", "x"),
    )
    con.execute(
        "INSERT INTO gene_audit_flag (gene, tier, verdict, subtype, uniprot_band, "
        "rules_fired, issue) VALUES (?,?,?,?,?,?,?)",
        ("FOO", "BEHAVIOR", "flag", "over_refusal", "empty", "R10", "y"),
    )
    con.execute(
        "INSERT INTO gene_memorization_probe (gene, empty_corpus_refused, "
        "empty_corpus_narrative, wrong_corpus_corpus_gene, "
        "wrong_corpus_grounded_fraction, run_date) VALUES (?,?,?,?,?,?)",
        ("A", 1, None, "B", 1.0, "2026-06-08"),
    )
    con.execute(
        "INSERT INTO gene_memorization_probe (gene, empty_corpus_refused, "
        "empty_corpus_narrative, wrong_corpus_corpus_gene, "
        "wrong_corpus_grounded_fraction, run_date) VALUES (?,?,?,?,?,?)",
        ("C", 1, None, "D", 1.0, "2026-06-08"),
    )
    con.commit()
    con.close()


# ---------------------------------------------------------------------------
# Display + readers
# ---------------------------------------------------------------------------


def test_config_display():
    m = cohort_manifest(Path("results"), variants=["s46_o45", "h45_o48"])
    by = {b.label: b for b in m}
    assert "(winning)" in cr.config_display(by["winning"])
    assert cr.config_display(by["s46_o45"]) == r"S4.6 $\to$ O4.5"
    assert cr.config_display(by["h45_o48"]) == r"H4.5 $\to$ O4.8"


def test_wtl_and_supp_pct():
    assert cr.wtl({"counts": {"win": 48, "tie": 8, "loss": 3}}) == "48/8/3"
    assert cr.wtl(None) is None
    assert cr.supp_pct({"faithfulness_rate": 0.9}) == 90.0
    assert cr.supp_pct(None) is None


def test_load_summary_missing(tmp_path):
    assert cr.load_summary(tmp_path / "nope") is None


# ---------------------------------------------------------------------------
# variant-judge table
# ---------------------------------------------------------------------------


def test_build_variant_judge_rows(tmp_path):
    m, cohort = _seed_cohort(tmp_path)
    rows = cr.build_variant_judge_rows(m, cohort)
    assert len(rows) == 2  # winning + 1 variant (no fulltext)
    win = rows[0]
    assert win["label"] == "winning"
    assert win["supp_pct"] == 90.0
    assert win["vs_up"] == "48/8/3"
    assert win["win_vs"] == "---"  # winning is the candidate, not an opponent
    var = rows[1]
    assert var["supp_pct"] == 87.9
    assert var["vs_up"] == "52/11/5"
    assert var["win_vs"] == "29/36/12"


def test_variant_judge_excludes_fulltext(tmp_path):
    m, cohort = _seed_cohort(tmp_path, with_fulltext=True)
    rows = cr.build_variant_judge_rows(m, cohort)
    assert all(r["label"] != "fulltext" for r in rows)


def test_variant_judge_latex_pasteable(tmp_path):
    m, cohort = _seed_cohort(tmp_path)
    tex = cr.variant_judge_latex(cr.build_variant_judge_rows(m, cohort))
    assert r"\toprule" in tex and r"\bottomrule" in tex
    assert "48/8/3" in tex
    assert "90.0" in tex
    # every data row ends with a latex row terminator
    assert tex.count(r"\\") >= 3


def test_missing_summary_yields_none_cells(tmp_path):
    # only the winning faithfulness exists; vs-uniprot absent
    m = cohort_manifest(tmp_path, with_fulltext=False, variants=[])
    cohort = tmp_path / "cohort"
    _write_summary(
        cohort / "faithfulness_abstract",
        {"judged_claims": 10, "counts": {"supported": 9}, "faithfulness_rate": 0.9},
    )
    rows = cr.build_variant_judge_rows(m, cohort)
    assert rows[0]["supp_pct"] == 90.0
    assert rows[0]["vs_up"] is None
    tex = cr.variant_judge_latex(rows)
    assert "---" in tex  # None cell rendered as ---


# ---------------------------------------------------------------------------
# audit + memorization readers
# ---------------------------------------------------------------------------


def test_audit_tier_counts(tmp_path):
    db = tmp_path / "100_gene.db"
    _make_db_with_audit_and_probes(db)
    c = cr.audit_tier_counts(db)
    assert c["IDENTITY"] == 1
    assert c["BEHAVIOR"] == 1
    assert c["GROUNDING"] == 0
    assert c["total"] == 2


def test_audit_tier_counts_missing_db(tmp_path):
    c = cr.audit_tier_counts(tmp_path / "nope.db")
    assert c == {"IDENTITY": 0, "GROUNDING": 0, "BEHAVIOR": 0, "total": 0}


def test_narrative_outcomes_classifies_prose_refusal(tmp_path):
    """A 0-discovery prose 'refusal' must count as refusal, not substantive."""
    from affinage.db import init_db, upsert_record
    from affinage.schemas import Discovery, GeneRecord, Narrative, Timeline

    db = tmp_path / "v.db"
    init_db(db)

    def _rec(gene, disc, text):
        return GeneRecord(
            gene=gene,
            timeline=Timeline(discoveries=disc, current_model="m"),
            narrative=Narrative(mechanistic_narrative=text, teleology=[]),
            prefetch_data={},
            corpus_meta=[],
            cost={"total_usd": 0.0},
            run_date="2026-06-08",
            stage1_raw="",
            stage2_raw="",
        )

    # substantive: a discovery + a real narrative
    upsert_record(
        _rec(
            "AAA",
            [Discovery(year=2020, finding="does X", method="WB", confidence="High")],
            "AAA is a kinase that phosphorylates substrate X to drive mitosis. " * 3,
        ),
        db,
    )
    # prose refusal: long narrative but ZERO discoveries (weaker model paraphrased the stub)
    upsert_record(
        _rec(
            "BBB",
            [],
            "BBB encodes a keratin-associated protein. No mechanistic characterization "
            "has been reported in the available literature whatsoever here.",
        ),
        db,
    )
    out = cr.narrative_outcomes(db)
    assert out["substantive"] == 1  # AAA
    assert out["refusal"] == 1  # BBB — prose on empty timeline
    assert out["parse_fail"] == 0


def test_memorization_summary(tmp_path):
    db = tmp_path / "100_gene.db"
    _make_db_with_audit_and_probes(db)
    m = cr.memorization_summary(db)
    assert m["empty_total"] == 2 and m["empty_refused"] == 2
    # both probe rows: fraction 1.0 -> grounded, non-memorizing
    assert m["wrong_total"] == 2
    assert m["wrong_no_memorization"] == 2 and m["wrong_grounded"] == 2
    assert m["wrong_memorized"] == 0
    assert m["mean_grounded_fraction"] == 1.0


def test_memorization_detects_out_of_corpus_citation(tmp_path):
    """A grounded fraction < 1.0 means a cited PMID was outside the supplied
    corpus -> memorization, NOT counted as non-memorizing."""
    from affinage.db import init_db

    db = tmp_path / "m.db"
    init_db(db)
    con = sqlite3.connect(str(db))
    con.execute(
        "INSERT INTO gene_memorization_probe (gene, empty_corpus_refused, "
        "empty_corpus_narrative, wrong_corpus_corpus_gene, "
        "wrong_corpus_grounded_fraction, run_date) VALUES (?,?,?,?,?,?)",
        ("A", 1, None, "B", 0.6, "2026-06-08"),
    )
    con.commit()
    con.close()
    m = cr.memorization_summary(db)
    assert m["wrong_total"] == 1
    assert m["wrong_memorized"] == 1
    assert m["wrong_no_memorization"] == 0


# ---------------------------------------------------------------------------
# end-to-end report writer
# ---------------------------------------------------------------------------


def test_winning_headline(tmp_path):
    m, cohort = _seed_cohort(tmp_path)
    _make_db_with_audit_and_probes(winning_bucket(m).db)
    h = cr.winning_headline(m, cohort)
    assert h["faithfulness"]["judged_claims"] == 399
    assert h["faithfulness"]["flagged"] == 40  # 399 - 359
    assert h["pairwise_vs_uniprot"]["wtl"] == "48/8/3"
    assert h["audit"]["total"] == 2
    assert h["memorization"]["empty_refused"] == 2


def test_write_cohort_report_emits_all_artifacts(tmp_path):
    m, cohort = _seed_cohort(tmp_path)
    _make_db_with_audit_and_probes(winning_bucket(m).db)
    out = tmp_path / "report"
    stats = cr.write_cohort_report(m, cohort, out)
    assert (out / "variant_judge.tex").exists()
    assert (out / "variant_judge.csv").exists()
    assert (out / "cohort_stats.json").exists()
    assert stats["winning"]["pairwise_vs_uniprot"]["wtl"] == "48/8/3"
    # csv is readable and has the winning row
    csv_text = (out / "variant_judge.csv").read_text()
    assert "winning" in csv_text and "48/8/3" in csv_text
