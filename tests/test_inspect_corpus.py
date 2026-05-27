import sqlite3

from affinage.corpus_filter import papers_from_db


def test_papers_from_db_reconstructs_paper_dicts(tmp_path):
    db = tmp_path / "c.db"
    con = sqlite3.connect(db)
    con.execute(
        "CREATE TABLE gene_corpus_paper "
        "(gene TEXT, pmid TEXT, title TEXT, journal TEXT, year INT, "
        " citations INT, is_preprint INT)"
    )
    con.execute(
        "INSERT INTO gene_corpus_paper VALUES (?,?,?,?,?,?,?)",
        ("GRID1", "111", "GRID1 receptor", "Neuron", 2010, 50, 0),
    )
    con.commit()
    con.close()
    papers = papers_from_db("GRID1", db)
    assert len(papers) == 1
    assert papers[0]["pmid"] == "111"
    assert papers[0]["citation_count"] == 50
    assert papers[0]["is_preprint"] is False
