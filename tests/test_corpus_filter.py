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
        # bare crop words in mammalian contexts must NOT be dropped:
        {"pmid": "6", "title": "Wheat germ agglutinin labeling of GENE in the Golgi"},
        {"pmid": "7", "title": "Cereal gluten sensitivity and GENE in celiac disease"},
    ]
    kept, dropped = drop_nonhuman_collisions(papers)
    assert {p["pmid"] for p in dropped} == {"1", "2", "5"}
    assert {p["pmid"] for p in kept} == {"3", "4", "6", "7"}


def test_specificity_rank_catalog_title_sinks_low_fanout_paper():
    # A low-fanout (tier-0 by fan-out) paper with a catalog title must be
    # demoted to tier 1, below a genuinely gene-specific low-fanout paper —
    # exercises the _CATALOG_TITLE_RE path independent of fan-out.
    papers = [
        {
            "pmid": "cat",
            "title": "An atlas of GENE-family interactions",
            "citation_count": 900,
            "is_preprint": False,
        },
        {
            "pmid": "spec",
            "title": "GENE binds substrate X via its kinase domain",
            "citation_count": 20,
            "is_preprint": False,
        },
    ]
    fanout = {"cat": 2, "spec": 2}  # both tier-0 by fan-out; only the title differs
    order = [p["pmid"] for p in specificity_rank(papers, fanout)]
    assert order == ["spec", "cat"]  # catalog title sinks despite higher citations + low fan-out


def test_specificity_rank_demotes_high_fanout_and_catalog_titles():
    papers = [
        {
            "pmid": "hi",
            "title": "A proteome-scale map of the human interactome",
            "citation_count": 1000,
            "is_preprint": False,
        },
        {
            "pmid": "spec",
            "title": "GENE acts on substrate X",
            "citation_count": 40,
            "is_preprint": False,
        },
        {
            "pmid": "mid",
            "title": "GENE in a small pathway study",
            "citation_count": 200,
            "is_preprint": False,
        },
        {"pmid": "pre", "title": "GENE preprint finding", "citation_count": 0, "is_preprint": True},
    ]
    fanout = {"hi": 30, "spec": 2, "mid": 12, "pre": 1}
    ranked = specificity_rank(papers, fanout)
    order = [p["pmid"] for p in ranked]
    assert order[0] == "spec"  # gene-specific (fanout<=5) peer-reviewed -> first
    assert order[-1] == "pre"  # preprint -> last
    assert order.index("mid") < order.index("hi")  # catalog-title 'hi' demoted below 'mid'


def test_catalog_fraction():
    papers = [{"pmid": "a"}, {"pmid": "b"}, {"pmid": "c"}, {"pmid": ""}]
    assert catalog_fraction(papers, {"a", "b"}) == 0.5


def test_load_precision_inputs_degrades_on_empty_db(tmp_path, monkeypatch):
    import affinage.corpus_filter as cf

    monkeypatch.setattr(cf, "load_alias_owners", lambda *a, **k: {})  # HGNC absent
    db = tmp_path / "empty.db"
    db.touch()  # valid sqlite file, no tables
    out = cf.load_precision_inputs(db_path=db, denylist_cache=tmp_path / "nope.json")
    assert out["canonical_universe"] == set()
    assert out["denylist"] == set()
    assert out["fanout"] == {}


def test_load_precision_inputs_falls_back_to_db_when_hgnc_absent(tmp_path, monkeypatch):
    import json

    import affinage.corpus_filter as cf

    monkeypatch.setattr(cf, "load_alias_owners", lambda *a, **k: {})  # HGNC absent
    db = tmp_path / "c.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE genes (gene TEXT)")
    con.executemany("INSERT INTO genes VALUES (?)", [("BRCA1",), ("TP53",)])
    con.execute(
        "CREATE TABLE gene_corpus_paper "
        "(gene TEXT, pmid TEXT, title TEXT, journal TEXT, year INT, citations INT, is_preprint INT)"
    )
    con.execute("INSERT INTO gene_corpus_paper VALUES ('BRCA1','p1','t','j',2020,5,0)")
    con.commit()
    con.close()
    cache = tmp_path / "deny.json"
    cache.write_text(json.dumps({"pmids": ["cat1", "cat2"]}))
    out = cf.load_precision_inputs(db_path=db, denylist_cache=cache)
    assert out["canonical_universe"] == {"BRCA1", "TP53"}  # DB fallback (set)
    assert out["denylist"] == {"cat1", "cat2"}
    assert out["fanout"] == {"p1": 1}


def test_load_precision_inputs_prefers_hgnc_alias_owners(tmp_path, monkeypatch):
    """When HGNC is present, canonical_universe is the richer alias-owners map."""
    import affinage.corpus_filter as cf

    fake_owners = {"MCT4": {"SLC16A3", "SLC16A4"}, "SLC16A4": {"SLC16A4"}}
    monkeypatch.setattr(cf, "load_alias_owners", lambda *a, **k: fake_owners)
    db = tmp_path / "c.db"
    db.touch()
    out = cf.load_precision_inputs(db_path=db, denylist_cache=tmp_path / "nope.json")
    assert out["canonical_universe"] is fake_owners  # dict map, not the DB set
