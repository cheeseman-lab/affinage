import json
from unittest.mock import patch

from affinage.genes import GENES_CACHE_PATH, get_protein_coding_genes


def test_cache_path_is_in_dot_cache():
    assert ".cache" in str(GENES_CACHE_PATH)


def test_returns_list_of_strings(tmp_path, monkeypatch):
    monkeypatch.setattr("affinage.genes.GENES_CACHE_PATH", tmp_path / "hgnc.json")
    fake_tsv = (
        "hgnc_id\tsymbol\tlocus_type\n"
        "HGNC:1\tA1BG\tgene with protein product\n"
        "HGNC:2\tA2M\tgene with protein product\n"
        "HGNC:3\tMIR21\tmicro RNA\n"
    )
    with patch("affinage.genes._download_hgnc_tsv", return_value=fake_tsv):
        genes = get_protein_coding_genes()
    assert isinstance(genes, list)
    assert "A1BG" in genes
    assert "A2M" in genes
    assert "MIR21" not in genes


def test_cache_is_written(tmp_path, monkeypatch):
    cache_path = tmp_path / "hgnc.json"
    monkeypatch.setattr("affinage.genes.GENES_CACHE_PATH", cache_path)
    fake_tsv = "hgnc_id\tsymbol\tlocus_type\nHGNC:1\tA1BG\tgene with protein product\n"
    with patch("affinage.genes._download_hgnc_tsv", return_value=fake_tsv):
        get_protein_coding_genes()
    assert cache_path.exists()
    data = json.loads(cache_path.read_text())
    assert "genes" in data
    assert "fetched_at" in data


def test_cache_is_used_when_fresh(tmp_path, monkeypatch):
    cache_path = tmp_path / "hgnc.json"
    monkeypatch.setattr("affinage.genes.GENES_CACHE_PATH", cache_path)
    from datetime import datetime, timezone

    cache_path.write_text(
        json.dumps(
            {
                "fetched_at": datetime.now(timezone.utc).isoformat(),
                "genes": ["BRCA1", "TP53"],
            }
        )
    )
    with patch("affinage.genes._download_hgnc_tsv") as mock_dl:
        genes = get_protein_coding_genes()
    mock_dl.assert_not_called()
    assert "BRCA1" in genes


def test_force_bypasses_cache(tmp_path, monkeypatch):
    cache_path = tmp_path / "hgnc.json"
    monkeypatch.setattr("affinage.genes.GENES_CACHE_PATH", cache_path)
    from datetime import datetime, timezone

    cache_path.write_text(
        json.dumps(
            {
                "fetched_at": datetime.now(timezone.utc).isoformat(),
                "genes": ["STALE_GENE"],
            }
        )
    )
    fake_tsv = "hgnc_id\tsymbol\tlocus_type\nHGNC:1\tBRCA1\tgene with protein product\n"
    with patch("affinage.genes._download_hgnc_tsv", return_value=fake_tsv):
        genes = get_protein_coding_genes(force=True)
    assert "BRCA1" in genes
    assert "STALE_GENE" not in genes
