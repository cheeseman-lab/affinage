from unittest.mock import MagicMock, patch

from affinage import annotate, synthesize
from affinage.schemas import Timeline


def _fake_resp(text="{}"):
    r = MagicMock()
    block = MagicMock()
    block.text = text
    r.content = [block]
    r.usage = MagicMock(input_tokens=1, output_tokens=1)
    return r


_TIMELINE_JSON = '{"discoveries":[],"current_model":""}'

_NARRATIVE_JSON = (
    '{"mechanistic_narrative":"test","teleology":[],'
    '"mechanism_profile":null}'
)


def test_mine_timeline_uses_custom_system_prompt():
    with patch("affinage.annotate.anthropic.Anthropic") as cli:
        cli.return_value.messages.create.return_value = _fake_resp(_TIMELINE_JSON)
        annotate.mine_timeline("TP53", "corpus", system_prompt="OLD-S1")
        kwargs = cli.return_value.messages.create.call_args.kwargs
        assert kwargs["system"] == "OLD-S1"


def test_synthesize_uses_custom_system_prompt():
    with patch("affinage.synthesize.anthropic.Anthropic") as cli:
        cli.return_value.messages.create.return_value = _fake_resp(_NARRATIVE_JSON)
        synthesize.synthesize_narrative(
            "TP53", Timeline(discoveries=[], current_model=""), system_prompt="OLD-S2"
        )
        kwargs = cli.return_value.messages.create.call_args.kwargs
        assert kwargs["system"] == "OLD-S2"


def test_mine_timeline_defaults_to_module_system_prompt():
    from affinage.annotate import SYSTEM_PROMPT as S1

    with patch("affinage.annotate.anthropic.Anthropic") as cli:
        cli.return_value.messages.create.return_value = _fake_resp(_TIMELINE_JSON)
        annotate.mine_timeline("TP53", "corpus")
        assert cli.return_value.messages.create.call_args.kwargs["system"] == S1


def test_synthesize_defaults_to_module_system_prompt():
    from affinage.synthesize import SYSTEM_PROMPT as S2

    with patch("affinage.synthesize.anthropic.Anthropic") as cli:
        cli.return_value.messages.create.return_value = _fake_resp(_NARRATIVE_JSON)
        synthesize.synthesize_narrative("TP53", Timeline(discoveries=[], current_model=""))
        assert cli.return_value.messages.create.call_args.kwargs["system"] == S2
