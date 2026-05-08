import json

from affinage.synthesize import _parse_narrative

GOOD_JSON = {
    "mechanistic_narrative": "CDCA3 acts as an SCF substrate receptor that ubiquitinates Wee1 at G2/M [PMID:12679038].",
    "teleology": [
        {
            "year": 2003,
            "claim": "CDCA3 was identified as a trigger of mitotic entry via Wee1 degradation",
            "evidence": "Xenopus extract + immunodepletion, Ayad et al.",
            "pmids": ["12679038"],
            "confidence": "High",
            "gaps": ["Direct ubiquitylation not reconstituted in vitro"],
        }
    ],
}


def test_parse_narrative_clean_json():
    raw = json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert "CDCA3" in n.mechanistic_narrative
    assert len(n.teleology) == 1


def test_parse_narrative_strips_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    n = _parse_narrative(raw, "CDCA3")
    assert n.mechanistic_narrative != ""


def test_parse_narrative_after_preamble():
    raw = "Here is my synthesis:\n\n" + json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert len(n.teleology) == 1


def test_parse_narrative_fallback():
    n = _parse_narrative("not json", "MYGENE")
    assert "failed" in n.mechanistic_narrative.lower() or "Parse" in n.mechanistic_narrative
    assert n.teleology == []
