import sqlite3

from affinage.corpus_filter import (
    build_catalog_denylist,
    catalog_fraction,
    drop_catalog_papers,
    drop_nonhuman_collisions,
    load_fanout_map,
    specificity_rank,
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


def test_drop_nonhuman_collisions_drops_plant_titles():
    papers = [
        {"pmid": "1", "title": "Characterization of a new rice glutelin gene GluD-1"},
        {"pmid": "2", "title": "Glu-D1 alleles in wheat endosperm storage proteins"},
        {"pmid": "3", "title": "GRID1 delta glutamate receptor in cerebellar synapses"},
        {"pmid": "4", "title": "Yeast Cdc20 activates the APC/C"},  # metazoan ortholog -> KEEP
        {"pmid": "5", "title": "Regulation of photosynthesis in C4 leaves"},  # prefix-match
    ]
    kept, dropped = drop_nonhuman_collisions(papers)
    assert {p["pmid"] for p in dropped} == {"1", "2", "5"}
    assert {p["pmid"] for p in kept} == {"3", "4"}


def test_specificity_rank_demotes_high_fanout_and_catalog_titles():
    papers = [
        {"pmid": "hi", "title": "A proteome-scale map of the human interactome",
         "citation_count": 1000, "is_preprint": False},
        {"pmid": "spec", "title": "GENE acts on substrate X",
         "citation_count": 40, "is_preprint": False},
        {"pmid": "mid", "title": "GENE in a small pathway study",
         "citation_count": 200, "is_preprint": False},
        {"pmid": "pre", "title": "GENE preprint finding",
         "citation_count": 0, "is_preprint": True},
    ]
    fanout = {"hi": 30, "spec": 2, "mid": 12, "pre": 1}
    ranked = specificity_rank(papers, fanout)
    order = [p["pmid"] for p in ranked]
    assert order[0] == "spec"          # gene-specific (fanout<=5) peer-reviewed -> first
    assert order[-1] == "pre"          # preprint -> last
    assert order.index("mid") < order.index("hi")  # catalog-title 'hi' demoted below 'mid'


def test_catalog_fraction():
    papers = [{"pmid": "a"}, {"pmid": "b"}, {"pmid": "c"}, {"pmid": ""}]
    assert catalog_fraction(papers, {"a", "b"}) == 0.5
