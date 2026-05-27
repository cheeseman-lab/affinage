# tests/test_v0_prompts.py
from affinage.annotate import SYSTEM_PROMPT as STAGE1_NOW
from affinage.v0_prompts import STAGE1_V0, STAGE2_V0


def test_v0_prompts_present_and_distinct():
    assert len(STAGE1_V0) > 200 and len(STAGE2_V0) > 200
    # V0 must differ from the current redesigned prompt, else the knockout is a no-op.
    assert STAGE1_V0 != STAGE1_NOW


def test_v0_stage1_has_citation_bias_line():
    # The >100-citation line is the V0 behavior the redesign removed.
    assert "citation" in STAGE1_V0.lower()
