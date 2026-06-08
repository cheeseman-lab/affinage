"""Round 2: tighten the winning V2 (division-of-labor) synthesis contract.

All variants are BEHAVIORAL (no numeric coverage/length target — a quota would make
the coverage-ratio measurement circular, the same flaw as a length cap). Each builds
on V2's anti-enumeration self-check and pushes distillation harder a different way.

Runs SAMPLES samples per (variant, gene) on the top-3 largest timelines and reports
MEAN coverage ratio (distinct #idx cited / total discoveries) and MEAN length, since
single runs are high-variance. Does not modify the production SYSTEM_PROMPT.
"""

from __future__ import annotations

import re
import statistics
from pathlib import Path

from dotenv import load_dotenv

load_dotenv(Path(__file__).parent.parent / ".env")

from affinage.db import get_record  # noqa: E402
from affinage.synthesize import SYSTEM_PROMPT, synthesize_narrative  # noqa: E402

_START = SYSTEM_PROMPT.index("- SYNTHESIZE across the timeline.")
_END = SYSTEM_PROMPT.index("- For a well-evidenced gene, open with ONE synthesis")
_HEAD, _TAIL = SYSTEM_PROMPT[:_START], SYSTEM_PROMPT[_END:]

VARIANTS: dict[str, str] = {
    # T1 — V2 as-is (the round-1 winner; reference to beat)
    "T1_V2_base": (
        "- The mechanistic_narrative is the COMPRESSED overview. The timeline, teleology,\n"
        "  and mechanism_profile already hold the exhaustive record and are shown to the\n"
        "  reader separately — do not duplicate that coverage here. Most findings should\n"
        "  collapse into a few thematic claims. If you find yourself citing a large\n"
        "  fraction of the discoveries, you are enumerating, not synthesizing — stop and\n"
        "  distill to the picture a reader needs.\n"
    ),
    # T2 — V2 + one decisive finding per theme
    "T2_decisive": (
        "- The mechanistic_narrative is the COMPRESSED overview; the timeline, teleology,\n"
        "  and mechanism_profile hold the exhaustive record (shown separately). Group the\n"
        "  discoveries into mechanistic themes and, within each theme, cite only the SINGLE\n"
        "  most decisive finding. Corroborating, incremental, and confirmatory findings\n"
        "  stay in the timeline and must NOT appear in the narrative. Citing a large\n"
        "  fraction of the discoveries means you are enumerating — distill instead.\n"
    ),
    # T3 — V2 + mental-model test
    "T3_mental_model": (
        "- The mechanistic_narrative is the COMPRESSED overview; the full record lives in\n"
        "  the timeline/teleology/mechanism_profile (shown separately). Include a finding\n"
        "  ONLY if it changes a biologist's mental model of what the gene does. A finding\n"
        "  that merely confirms, extends, or adds detail to an already-stated mechanism\n"
        "  belongs in the timeline, not here. If you are citing a large fraction of the\n"
        "  discoveries, you are surveying, not synthesizing — cut to what matters.\n"
    ),
    # T4 — V2 + aggressive merge, clarity-over-breadth
    "T4_merge": (
        "- The mechanistic_narrative is the COMPRESSED overview; the timeline/teleology/\n"
        "  mechanism_profile hold the complete record (shown separately). AGGRESSIVELY\n"
        "  MERGE: all findings about the same mechanism, pathway, or process become ONE\n"
        "  claim citing one representative discovery. Breadth of citation is NOT a goal —\n"
        "  clarity of the synthesized picture is. Prefer the shortest narrative that still\n"
        "  conveys what the gene does, how, and where. A large citation fraction is a sign\n"
        "  you are enumerating; collapse harder.\n"
    ),
}

GENES = ["MACROH2A1", "MAFA", "FZR1"]
SAMPLES = 2
DB = Path("results/100_gene.db")


def coverage(raw_stage2: str, n_disc: int) -> float:
    idxs = {int(x) for x in re.findall(r"#\s*(\d+)", raw_stage2) if 0 <= int(x) < n_disc}
    return len(idxs) / n_disc if n_disc else 0.0


def main() -> None:
    records = {g: get_record(g, DB) for g in GENES}
    ndisc = {g: len(records[g].timeline.discoveries) for g in GENES}
    snippets: dict[str, str] = {}

    header = (
        "variant            " + "  ".join(f"{g}({ndisc[g]})".rjust(18) for g in GENES) + "   AVG"
    )
    print(header)
    print("-" * len(header))
    for vname, block in VARIANTS.items():
        prompt = _HEAD + block + _TAIL
        cells, all_cov = [], []
        for g in GENES:
            covs, lens = [], []
            for s in range(SAMPLES):
                narr, _c, s2 = synthesize_narrative(g, records[g].timeline, system_prompt=prompt)
                covs.append(coverage(s2, ndisc[g]))
                lens.append(len(narr.mechanistic_narrative))
                if g == "MACROH2A1" and s == 0:
                    snippets[vname] = narr.mechanistic_narrative
            mc = statistics.mean(covs)
            all_cov.append(mc)
            cells.append(
                f"{mc:>3.0%} ({min(covs):.0%}-{max(covs):.0%}) {int(statistics.mean(lens))}c"
            )
        print(
            f"{vname:18s}"
            + "  ".join(c.rjust(18) for c in cells)
            + f"  {statistics.mean(all_cov):>3.0%}"
        )

    print("\n\n=== MACROH2A1 narrative per variant (sample 1) ===")
    for vname in VARIANTS:
        s = snippets[vname]
        print(f"\n----- {vname} ({len(s)}c) -----\n{s}")


if __name__ == "__main__":
    main()
