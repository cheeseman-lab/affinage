from affinage.pubmed import apply_precision_layer


def test_apply_precision_layer_excludes_ranks_and_reports():
    papers = [
        {"pmid": "cat", "title": "The human interactome network",
         "citation_count": 1200, "is_preprint": False},
        {"pmid": "plant", "title": "Rice glutelin GluD-1 gene",
         "citation_count": 80, "is_preprint": False},
        {"pmid": "spec", "title": "GENE phosphorylates substrate X",
         "citation_count": 30, "is_preprint": False},
    ]
    fanout = {"cat": 4000, "plant": 2, "spec": 3}
    kept, report = apply_precision_layer(papers, denylist={"cat"}, fanout=fanout)
    assert [p["pmid"] for p in kept] == ["spec"]            # cat dropped (F1), plant dropped (F2b)
    assert report["dropped_catalog"] == 1
    assert report["dropped_nonhuman"] == 1
    assert report["kept"] == 1
