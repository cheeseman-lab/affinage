import sqlite3

from affinage.corpus_filter import (
    build_catalog_denylist,
    load_fanout_map,
    drop_catalog_papers,
)


def _make_corpus_db(path):
    con = sqlite3.connect(path)
    con.execute(
        "CREATE TABLE gene_corpus_paper "
        "(gene TEXT, pmid TEXT, title TEXT, journal TEXT, year INT, "
        " citations INT, is_preprint INT)"
    )
    rows = []
    # PMID 'cat' appears in 4 genes -> catalog; 'spec' appears in 1 gene.
    for g in ["A", "B", "C", "D"]:
        rows.append((g, "cat", "A human interactome map", "Cell", 2015, 1000, 0))
    rows.append(("A", "spec", "A acts on substrate X", "JCB", 2018, 40, 0))
    con.executemany("INSERT INTO gene_corpus_paper VALUES (?,?,?,?,?,?,?)", rows)
    con.commit()
    con.close()


def test_build_catalog_denylist_threshold(tmp_path):
    db = tmp_path / "c.db"
    _make_corpus_db(db)
    deny = build_catalog_denylist(db, threshold=3)
    assert deny == {"cat"}


def test_load_fanout_map(tmp_path):
    db = tmp_path / "c.db"
    _make_corpus_db(db)
    fanout = load_fanout_map(db)
    assert fanout["cat"] == 4
    assert fanout["spec"] == 1


def test_drop_catalog_papers_partitions():
    papers = [
        {"pmid": "cat", "title": "catalog"},
        {"pmid": "spec", "title": "specific"},
        {"pmid": "", "title": "no pmid kept"},
    ]
    kept, dropped = drop_catalog_papers(papers, {"cat"})
    assert [p["pmid"] for p in kept] == ["spec", ""]
    assert [p["pmid"] for p in dropped] == ["cat"]


from affinage.corpus_filter import drop_nonhuman_collisions


def test_drop_nonhuman_collisions_drops_plant_titles():
    papers = [
        {"pmid": "1", "title": "Characterization of a new rice glutelin gene GluD-1"},
        {"pmid": "2", "title": "Glu-D1 alleles in wheat endosperm storage proteins"},
        {"pmid": "3", "title": "GRID1 delta glutamate receptor in cerebellar synapses"},
        {"pmid": "4", "title": "Yeast Cdc20 activates the APC/C"},  # metazoan ortholog -> KEEP
    ]
    kept, dropped = drop_nonhuman_collisions(papers)
    assert {p["pmid"] for p in dropped} == {"1", "2"}
    assert {p["pmid"] for p in kept} == {"3", "4"}
