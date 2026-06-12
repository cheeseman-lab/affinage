import sqlite3
from pathlib import Path

import scripts.build_cohort as bc


def _fixture_db(path: Path):
    con = sqlite3.connect(path)
    con.executescript(
        """
        CREATE TABLE gene_audit_flag (gene TEXT, tier TEXT, verdict TEXT,
            subtype TEXT, uniprot_band TEXT, rules_fired TEXT, issue TEXT);
        CREATE TABLE gene_mechanistic_narrative (gene TEXT, mechanistic_narrative TEXT);
        CREATE TABLE gene_corpus_paper (gene TEXT, pmid TEXT);
        """
    )
    for i in range(40):
        con.execute(
            "INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
            (f"RM{i}", "T", "v", "recall_miss", "b", "R5", "x"),
        )
    for i in range(20):
        con.execute(
            "INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
            (f"AP{i}", "T", "v", "alt_product", "b", "R4", "x"),
        )
    # alias_collision and paralog quota rows
    for i in range(12):
        con.execute(
            "INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
            (f"AC{i}", "T", "v", "alias_collision", "b", "R1", "x"),
        )
    for i in range(5):
        con.execute(
            "INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
            (f"PL{i}", "T", "v", "paralog", "b", "R3", "x"),
        )
    # over_refusal probes: 6 with rich corpus (>=20 papers, eligible), 1 thin (excluded)
    for i in range(6):
        g = f"REF{i}"
        con.execute(
            "INSERT INTO gene_mechanistic_narrative VALUES (?,?)",
            (g, "Insufficient on-target evidence."),
        )
        for j in range(25):
            con.execute("INSERT INTO gene_corpus_paper VALUES (?,?)", (g, str(j)))
    con.execute(
        "INSERT INTO gene_mechanistic_narrative VALUES (?,?)", ("REFTHIN", "Insufficient evidence.")
    )
    for j in range(5):
        con.execute("INSERT INTO gene_corpus_paper VALUES (?,?)", ("REFTHIN", str(j)))
    for i in range(200):
        g = f"CLEAN{i}"
        con.execute(
            "INSERT INTO gene_mechanistic_narrative VALUES (?,?)",
            (g, "TP53 phosphorylates X [PMID:1]."),
        )
        for j in range(i % 30):  # vary corpus size
            con.execute("INSERT INTO gene_corpus_paper VALUES (?,?)", (g, str(j)))
    con.commit()
    con.close()


def test_cohort_is_100_balanced_unique(tmp_path):
    db = tmp_path / "a.db"
    _fixture_db(db)
    cohort, strata = bc.build_cohort(db, seed=0)
    assert len(cohort) == 100
    assert len(set(cohort)) == 100  # unique
    failures = [g for g in cohort if g.startswith(("RM", "AP", "AC", "PL", "REF", "ATR"))]
    assert 45 <= len(failures) <= 55  # ~50/50


def test_over_refusal_gate(tmp_path):
    db = tmp_path / "a.db"
    _fixture_db(db)
    cohort, strata = bc.build_cohort(db, seed=0)

    # ATR is force-included and must land in over_refusal stratum
    assert "ATR" in cohort
    assert "ATR" in strata["over_refusal"]

    # At least one REF* gene (rich corpus) is selected as an over_refusal probe
    assert any(g.startswith("REF") for g in strata["over_refusal"])

    # REFTHIN has 5 corpus papers < 20, so it must NOT be in over_refusal
    assert "REFTHIN" not in strata["over_refusal"]
    assert "REFTHIN" not in cohort


def test_alias_collision_and_paralog_quotas(tmp_path):
    db = tmp_path / "a.db"
    _fixture_db(db)
    cohort, strata = bc.build_cohort(db, seed=0)

    # Quotas fill when enough data exists
    assert len(strata["alias_collision"]) == 12
    assert len(strata["paralog"]) == 5


def test_determinism(tmp_path):
    db = tmp_path / "a.db"
    _fixture_db(db)
    cohort_a, _ = bc.build_cohort(db, seed=0)
    cohort_b, _ = bc.build_cohort(db, seed=0)
    assert cohort_a == cohort_b
