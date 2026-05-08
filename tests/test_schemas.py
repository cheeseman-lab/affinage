from affinage.schemas import Discovery, GeneRecord, Narrative, TeleologyStep, Timeline


def test_discovery_requires_finding_and_method():
    d = Discovery(year=2003, finding="Tome-1 promotes mitotic entry", method="Xenopus extract", confidence="High", pmids=["12679038"])
    assert d.year == 2003
    assert d.confidence == "High"


def test_timeline_has_discoveries():
    t = Timeline(
        discoveries=[
            Discovery(year=2003, finding="Identified as trigger of mitotic entry", method="Xenopus extract assay", confidence="High", pmids=["12679038"])
        ],
        current_model="SCF E3 ligase component that ubiquitinates Wee1 to trigger mitotic entry",
    )
    assert len(t.discoveries) == 1


def test_narrative_has_teleology():
    n = Narrative(
        mechanistic_narrative="CDCA3 acts as SCF substrate receptor for Wee1",
        teleology=[
            TeleologyStep(
                year=2003,
                claim="CDCA3 identified as trigger of mitotic entry",
                evidence="Xenopus extract assay",
                pmids=["12679038"],
                confidence="High",
                gaps=["Direct ubiquitylation not reconstituted"],
            )
        ],
    )
    assert len(n.teleology) == 1
    assert n.mechanistic_narrative != ""


def test_gene_record_assembles():
    t = Timeline(discoveries=[], current_model="Unknown")
    n = Narrative(mechanistic_narrative="Unknown", teleology=[])
    r = GeneRecord(
        gene="CDCA3", timeline=t, narrative=n,
        prefetch_data={"uniprot": {"accession": "Q99618"}},
        cost={"sonnet_usd": 0.04, "opus_usd": 0.10, "total_usd": 0.14},
        run_date="2026-04-13",
    )
    assert r.gene == "CDCA3"
    dumped = r.model_dump()
    assert "timeline" in dumped
    assert "narrative" in dumped
    assert dumped["prefetch_data"]["uniprot"]["accession"] == "Q99618"
