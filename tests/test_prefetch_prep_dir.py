from unittest.mock import patch

from affinage import batch


def test_prefetch_all_writes_to_custom_prep_dir(tmp_path, monkeypatch):
    default_dir = tmp_path / "default_prep"
    monkeypatch.setattr(batch, "PREP_DIR", default_dir)
    prep = tmp_path / ".prep_v0"

    def fake_one(gene, source="pubmed", precision=None):
        return {"n_papers": 1, "n_pmids": 1, "corpus": "[1] x | PMID:1\n    Abstract: a"}

    with patch.object(batch, "_prefetch_one_gene", side_effect=fake_one):
        out = batch.prefetch_all(["TP53"], prep_dir=prep, use_precision=False)

    assert out["TP53"] == prep / "TP53.json"
    assert (prep / "TP53.json").exists()
    assert not (default_dir / "TP53.json").exists()  # real guard: not written to default
