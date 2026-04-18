import json

from affinage.annotate import _parse_timeline

GOOD_JSON = {
    "discoveries": [
        {
            "year": 2003,
            "finding": "Identified as trigger of mitotic entry via Wee1 ubiquitination",
            "method": "Xenopus egg extract assay + immunodepletion",
            "confidence": "High",
            "pmids": ["12679038"]
        }
    ],
    "current_model": "SCF E3 ligase component that ubiquitinates Wee1 to trigger mitotic entry"
}


def test_parse_timeline_from_clean_json():
    raw = json.dumps(GOOD_JSON)
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1
    assert timeline.discoveries[0].confidence == "High"


def test_parse_timeline_strips_code_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1


def test_parse_timeline_finds_json_after_preamble():
    raw = "Here are the results:\n\n" + json.dumps(GOOD_JSON)
    timeline = _parse_timeline(raw, "CDCA3")
    assert len(timeline.discoveries) == 1


def test_parse_timeline_fallback_on_bad_json():
    timeline = _parse_timeline("not json at all", "MYGENE")
    assert timeline.discoveries == []
