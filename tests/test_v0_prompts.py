# tests/test_v0_prompts.py
from affinage.annotate import SYSTEM_PROMPT as STAGE1_NOW
from affinage.synthesize import SYSTEM_PROMPT as STAGE2_NOW
from affinage.v0_prompts import STAGE1_V0, STAGE2_V0


def test_v0_prompts_present_and_distinct():
    assert len(STAGE1_V0) > 200 and len(STAGE2_V0) > 200
    # V0 must differ from the current redesigned prompt, else the knockout is a no-op.
    assert STAGE1_V0 != STAGE1_NOW
    assert STAGE2_V0 != STAGE2_NOW


def test_v0_stage1_has_citation_bias_line():
    # The >100-citation line is the V0 behavior the redesign removed.
    assert "citation" in STAGE1_V0.lower()


def test_stage2_v0_includes_live_vocab_block():
    from affinage.synthesize import MECHANISM_PROFILE_BLOCK
    # STAGE2_V0 must reproduce the FULL V0 system prompt = base + vocab block,
    # because the system_prompt override fully replaces synthesize's SYSTEM_PROMPT.
    assert STAGE2_V0.endswith(MECHANISM_PROFILE_BLOCK)
    if MECHANISM_PROFILE_BLOCK:  # vocab cache may be empty in a bare env
        assert len(STAGE2_V0) > len(MECHANISM_PROFILE_BLOCK)  # base is also present
