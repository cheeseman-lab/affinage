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
        CREATE TABLE gene_round2 (gene TEXT, corpus_v1_size INT);
        CREATE TABLE gene_corpus_paper (gene TEXT, pmid TEXT);
        """
    )
    for i in range(40):
        con.execute("INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
                    (f"RM{i}", "T", "v", "recall_miss", "b", "R8", "x"))
    for i in range(20):
        con.execute("INSERT INTO gene_audit_flag VALUES (?,?,?,?,?,?,?)",
                    (f"AP{i}", "T", "v", "alt_product", "b", "R7", "x"))
    for i in range(200):
        g = f"CLEAN{i}"
        con.execute("INSERT INTO gene_mechanistic_narrative VALUES (?,?)",
                    (g, "TP53 phosphorylates X [PMID:1]."))
        for j in range(i % 30):  # vary corpus size
            con.execute("INSERT INTO gene_corpus_paper VALUES (?,?)", (g, str(j)))
    con.commit()
    con.close()


def test_cohort_is_100_balanced_unique(tmp_path):
    db = tmp_path / "a.db"
    _fixture_db(db)
    cohort, strata = bc.build_cohort(db, seed=0)
    assert len(cohort) == 100
    assert len(set(cohort)) == 100                       # unique
    failures = [g for g in cohort if g.startswith(("RM", "AP"))]
    assert 45 <= len(failures) <= 55                      # ~50/50
