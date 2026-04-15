# Affine v2 Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the current single-call annotation with a two-stage pipeline — Sonnet mines literature into a structured `Timeline`, Opus synthesizes into `Narrative` + tensions — and update the viewer to render both layers.

**Architecture:** Stage 1 (`annotate.py`) calls Sonnet + PubMed/bioRxiv MCP and returns a `Timeline` Pydantic model. Stage 2 (`synthesize.py`) calls Opus with no MCP, receives the `Timeline` + prefetch data, and returns a `Narrative`. Both are assembled into a `GeneRecord` and saved as JSON.

**Tech Stack:** Python 3.11, Pydantic v2, anthropic SDK, PubMed MCP (`pubmed.mcp.claude.com`), bioRxiv MCP (`mcp.deepsense.ai`), pytest.

---

## File Map

| File | Action | Responsibility |
|------|--------|----------------|
| `affine/schemas.py` | Rewrite | `Discovery`, `Timeline`, `Narrative`, `GeneRecord` — replaces `GeneAnnotation`, `AnnotationResult` |
| `affine/annotate.py` | Rewrite | Stage 1: Sonnet + MCP → `Timeline` |
| `affine/synthesize.py` | Create | Stage 2: Opus (no MCP) → `Narrative` |
| `affine/prefetch.py` | Unchanged | DepMap / OpenCell / HPA / OMIM fetching |
| `examples/annotate_gene.py` | Rewrite | CLI: runs both stages, saves `GeneRecord` JSON |
| `examples/build_viewer.py` | Rewrite | Renders timeline strip + narrative + tensions |
| `tests/test_schemas.py` | Create | Schema construction and serialisation tests |
| `tests/test_annotate.py` | Create | `_parse_timeline()` parsing tests |
| `tests/test_synthesize.py` | Create | `_parse_narrative()` parsing tests |

---

## Task 1: Rewrite `affine/schemas.py`

**Files:**
- Modify: `affine/schemas.py`
- Create: `tests/test_schemas.py`

- [ ] **Step 1: Write failing tests**

```python
# tests/test_schemas.py
from affine.schemas import Discovery, Timeline, Narrative, GeneRecord


def test_discovery_requires_finding_and_method():
    d = Discovery(year=2003, finding="Tome-1 promotes mitotic entry", method="Xenopus extract + immunodepletion", confidence="High", pmids=["12679038"])
    assert d.year == 2003
    assert d.confidence == "High"


def test_timeline_has_discoveries():
    t = Timeline(
        gene_symbol="CDCA3",
        full_name="Cell Division Cycle Associated Protein 3",
        uniprot_id="Q99618",
        aliases=["Tome-1"],
        chromosomal_locus="12p13.31",
        protein_length_aa=268,
        protein_mass_kda=29.0,
        omim_id="607749",
        discoveries=[
            Discovery(year=2003, finding="Identified as trigger of mitotic entry", method="Xenopus extract assay", confidence="High", pmids=["12679038"])
        ],
        current_model="SCF E3 ligase component that ubiquitinates Wee1 to trigger mitotic entry",
    )
    assert len(t.discoveries) == 1
    assert t.gene_symbol == "CDCA3"


def test_narrative_has_tensions():
    n = Narrative(
        narrative="Understanding of CDCA3 evolved from...",
        tensions=["Wee1 degradation claim rests on a single shRNA experiment never biochemically replicated"],
        open_model="CDCA3 acts as SCF substrate receptor for Wee1",
    )
    assert len(n.tensions) == 1


def test_gene_record_assembles():
    t = Timeline(
        gene_symbol="CDCA3", full_name="Cell Division Cycle Associated Protein 3",
        uniprot_id=None, omim_id=None, chromosomal_locus=None,
        protein_length_aa=None, protein_mass_kda=None,
        discoveries=[], current_model="Unknown",
    )
    n = Narrative(narrative="...", tensions=[], open_model="Unknown")
    r = GeneRecord(
        gene="CDCA3", timeline=t, narrative=n,
        prefetch_data={}, cost={"sonnet_usd": 0.77, "opus_usd": 0.53, "total_usd": 1.30},
        run_date="2026-04-10",
    )
    assert r.gene == "CDCA3"
    dumped = r.model_dump()
    assert "timeline" in dumped
    assert "narrative" in dumped
```

- [ ] **Step 2: Run tests to verify they fail**

```bash
cd /lab/barcheese01/mdiberna/annotator
eval "$(conda shell.bash hook)" && conda activate annotator
pytest tests/test_schemas.py -v
```

Expected: `ImportError` — `Discovery`, `Timeline`, `Narrative`, `GeneRecord` not defined yet.

- [ ] **Step 3: Rewrite `affine/schemas.py`**

```python
"""Pydantic schemas for Affine v2 gene records."""

from typing import Literal

from pydantic import BaseModel


class Discovery(BaseModel):
    year: int | None = None
    finding: str                          # what was established
    method: str                           # experimental method (Co-IP, shRNA KO, cryo-EM, etc.)
    confidence: Literal["High", "Medium", "Low"]
    pmids: list[str] = []


class Timeline(BaseModel):
    gene_symbol: str
    full_name: str
    uniprot_id: str | None = None
    aliases: list[str] = []
    chromosomal_locus: str | None = None
    protein_length_aa: int | None = None
    protein_mass_kda: float | None = None
    omim_id: str | None = None
    discoveries: list[Discovery]          # chronological, one entry per significant finding
    current_model: str                    # one-sentence summary of current consensus


class Narrative(BaseModel):
    narrative: str                        # prose arc — how understanding evolved
    tensions: list[str]                   # explicit epistemic conflicts or overclaims
    open_model: str                       # current best working model of gene function


class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline                    # from Stage 1 (Sonnet)
    narrative: Narrative                  # from Stage 2 (Opus)
    prefetch_data: dict = {}              # raw DepMap/OpenCell/HPA/OMIM — never LLM-generated
    cost: dict = {}                       # {sonnet_usd, opus_usd, total_usd, sonnet_tokens, opus_tokens}
    run_date: str = ""
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_schemas.py -v
```

Expected: 4 tests pass.

- [ ] **Step 5: Commit**

```bash
git add affine/schemas.py tests/test_schemas.py
git commit -m "feat: affine v2 schemas — Discovery, Timeline, Narrative, GeneRecord"
```

---

## Task 2: Rewrite `affine/annotate.py` (Stage 1 — Sonnet + MCP → Timeline)

**Files:**
- Modify: `affine/annotate.py`
- Create: `tests/test_annotate.py`

- [ ] **Step 1: Write failing tests for `_parse_timeline()`**

```python
# tests/test_annotate.py
import json
from affine.annotate import _parse_timeline


GOOD_JSON = {
    "gene_symbol": "CDCA3",
    "full_name": "Cell Division Cycle Associated Protein 3",
    "uniprot_id": "Q99618",
    "aliases": ["Tome-1"],
    "chromosomal_locus": "12p13.31",
    "protein_length_aa": 268,
    "protein_mass_kda": 29.0,
    "omim_id": "607749",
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
    assert timeline.gene_symbol == "CDCA3"
    assert len(timeline.discoveries) == 1
    assert timeline.discoveries[0].confidence == "High"


def test_parse_timeline_strips_code_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    timeline = _parse_timeline(raw, "CDCA3")
    assert timeline.gene_symbol == "CDCA3"


def test_parse_timeline_finds_json_after_preamble():
    raw = "Let me search PubMed for CDCA3...\n\n" + json.dumps(GOOD_JSON)
    timeline = _parse_timeline(raw, "CDCA3")
    assert timeline.gene_symbol == "CDCA3"


def test_parse_timeline_fallback_on_bad_json():
    timeline = _parse_timeline("not json at all", "MYGENE")
    assert timeline.gene_symbol == "MYGENE"
    assert timeline.discoveries == []
```

- [ ] **Step 2: Run tests to verify they fail**

```bash
pytest tests/test_annotate.py -v
```

Expected: `ImportError` — `_parse_timeline` not defined yet.

- [ ] **Step 3: Rewrite `affine/annotate.py`**

```python
"""Stage 1: Sonnet + PubMed/bioRxiv MCP → Timeline JSON."""

from __future__ import annotations

import json
import logging
import os
import re
import time
from datetime import date

import anthropic

from .prefetch import fetch_gene_context, fetch_gene_context_structured
from .schemas import Discovery, Timeline

logger = logging.getLogger(__name__)

MCP_SERVERS = {
    "pubmed":  {"url": "https://pubmed.mcp.claude.com/mcp",      "auth": True},
    "biorxiv": {"url": "https://mcp.deepsense.ai/biorxiv/mcp",  "auth": False},
}

PRICING = {
    "claude-sonnet-4-5": {"input": 3.0, "output": 15.0},
    "claude-sonnet-4-6": {"input": 3.0, "output": 15.0},
    "claude-opus-4-6":   {"input": 15.0, "output": 75.0},
    "claude-haiku-4-5-20251001": {"input": 0.80, "output": 4.0},
}

SYSTEM_PROMPT = """\
You are a meticulous molecular biology researcher assembling a factual discovery timeline for a gene.
Pre-fetched ground-truth data (DepMap, OpenCell, HPA, OMIM) is provided — use it directly, do not reinvent.

SEARCH STRATEGY (PubMed + bioRxiv MCP tools):
1. Find the founding/discovery paper first — search "GENE discovery function" or "GENE [alias] mechanism"
2. Find key mechanistic papers (pathway, complex, substrates, regulation)
3. Find disease/clinical papers if relevant
4. Search bioRxiv for preprints in the last 12 months
Use 4–8 targeted searches. Stop when you have sufficient evidence.

OUTPUT RULES — non-negotiable:
- One Discovery entry per significant finding. Do NOT aggregate multiple findings into one entry.
- For each Discovery: state the year, the specific finding, the EXACT experimental method used to establish it, confidence level, and PMIDs.
- Method must be specific: "Co-IP + western blot", "shRNA knockdown in HEK293T", "cryo-EM at 3.2Å", NOT "biochemical assay".
- Confidence = High only if finding was replicated or established by orthogonal methods.
- Confidence = Medium if established in one paper by one method.
- Confidence = Low if based on computational prediction, single-cell-line result, or preprint only.
- current_model: one sentence, present tense, states the current mechanistic consensus.
- Cite only PMIDs you retrieved. Never fabricate.

Respond with a single JSON object matching this schema exactly — no prose, no markdown around it:
{
  "gene_symbol": str,
  "full_name": str,
  "uniprot_id": str | null,
  "aliases": [str],
  "chromosomal_locus": str | null,
  "protein_length_aa": int | null,
  "protein_mass_kda": float | null,
  "omim_id": str | null,
  "discoveries": [
    {
      "year": int | null,
      "finding": str,
      "method": str,
      "confidence": "High" | "Medium" | "Low",
      "pmids": [str]
    }
  ],
  "current_model": str
}
"""


def _parse_timeline(raw_text: str, gene: str) -> Timeline:
    """Extract Timeline from raw LLM output. Handles preamble, code fences, embedded JSON."""
    import re

    # Strategy 1: ```json ... ``` code fence
    fence = re.search(r"```json\s*\n(.*?)\n```", raw_text, re.DOTALL)
    if fence:
        candidate = fence.group(1).strip()
        try:
            return Timeline(**json.loads(candidate))
        except Exception:
            pass

    # Strategy 2: find first { and try to parse from there
    brace = raw_text.find("{")
    if brace != -1:
        try:
            return Timeline(**json.loads(raw_text[brace:]))
        except Exception:
            pass

    # Strategy 3: scan for valid JSON object anywhere
    for match in re.finditer(r"\{", raw_text):
        try:
            return Timeline(**json.loads(raw_text[match.start():]))
        except Exception:
            continue

    # Fallback
    logger.warning(f"Timeline JSON parse failed for {gene} — returning empty timeline")
    return Timeline(
        gene_symbol=gene,
        full_name=gene,
        discoveries=[],
        current_model="Parse failed — raw output in GeneRecord markdown_report",
    )


def mine_timeline(
    gene: str,
    model: str = "claude-sonnet-4-5",
    max_tokens: int = 8000,
    api_key: str | None = None,
    max_retries: int = 5,
) -> tuple[Timeline, dict]:
    """
    Stage 1: mine PubMed + bioRxiv and return a Timeline + cost dict.

    Returns (timeline, cost_dict).
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    logger.info(f"Pre-fetching context data for {gene}...")
    ctx = fetch_gene_context(gene)
    prefetch_data = fetch_gene_context_structured(gene)

    user_prompt = (
        f"Build the discovery timeline for the human gene **{gene}**.\n\n"
        f"Pre-fetched data:\n{ctx}\n\n"
        f"Search PubMed and bioRxiv thoroughly. Return the JSON timeline object only."
    )

    mcp_servers = []
    for name, cfg in MCP_SERVERS.items():
        entry = {"type": "url", "url": cfg["url"], "name": name}
        if cfg["auth"]:
            entry["authorization_token"] = key
        mcp_servers.append(entry)
    tools = [{"type": "mcp_toolset", "mcp_server_name": name} for name in MCP_SERVERS]

    t0 = time.time()
    for attempt in range(max_retries):
        try:
            response = client.beta.messages.create(
                model=model,
                max_tokens=max_tokens,
                system=SYSTEM_PROMPT,
                messages=[{"role": "user", "content": user_prompt}],
                mcp_servers=mcp_servers,
                tools=tools,
                betas=["mcp-client-2025-11-20"],
            )
            break
        except (anthropic.BadRequestError, anthropic.InternalServerError) as e:
            msg = str(e).lower()
            retryable = any(kw in msg for kw in ("timed out", "504", "502", "503", "500", "connection"))
            if attempt < max_retries - 1 and retryable:
                wait = 30 * (attempt + 1)
                logger.warning(f"MCP error (attempt {attempt+1}), retrying in {wait}s: {e}")
                time.sleep(wait)
            else:
                raise

    elapsed = time.time() - t0
    raw_text = "".join(b.text for b in response.content if hasattr(b, "text"))
    tool_calls = [
        {"tool": b.name, "input": b.input}
        for b in response.content if b.type == "mcp_tool_use"
    ]

    pricing = PRICING.get(model, {"input": 3.0, "output": 15.0})
    cost_usd = (
        response.usage.input_tokens * pricing["input"]
        + response.usage.output_tokens * pricing["output"]
    ) / 1_000_000

    logger.info(
        f"Stage 1 done in {elapsed:.1f}s — model: {model}, "
        f"MCP calls: {len(tool_calls)}, "
        f"input: {response.usage.input_tokens:,}, output: {response.usage.output_tokens:,}"
    )

    timeline = _parse_timeline(raw_text, gene)

    cost = {
        "sonnet_model": model,
        "sonnet_input_tokens": response.usage.input_tokens,
        "sonnet_output_tokens": response.usage.output_tokens,
        "sonnet_usd": round(cost_usd, 4),
        "sonnet_elapsed_seconds": round(elapsed, 1),
        "sonnet_tool_calls": tool_calls,
    }

    return timeline, cost, prefetch_data
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_annotate.py -v
```

Expected: 4 tests pass.

- [ ] **Step 5: Commit**

```bash
git add affine/annotate.py tests/test_annotate.py
git commit -m "feat: stage 1 — Sonnet + MCP mines Timeline"
```

---

## Task 3: Create `affine/synthesize.py` (Stage 2 — Opus → Narrative)

**Files:**
- Create: `affine/synthesize.py`
- Create: `tests/test_synthesize.py`

- [ ] **Step 1: Write failing tests for `_parse_narrative()`**

```python
# tests/test_synthesize.py
import json
from affine.synthesize import _parse_narrative

GOOD_JSON = {
    "narrative": "Understanding of CDCA3 began in 2003 when Ayad et al. identified Tome-1...",
    "tensions": [
        "The claim that CDCA3 is the primary Wee1 E3 ligase rests on Xenopus extract data; human cell validation is sparse.",
    ],
    "open_model": "CDCA3 acts as an SCF substrate receptor that ubiquitinates Wee1 at G2/M, with APC/C-Cdh1 providing reciprocal degradation in G1.",
}


def test_parse_narrative_clean_json():
    raw = json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert "Ayad" in n.narrative
    assert len(n.tensions) == 1


def test_parse_narrative_strips_fence():
    raw = "```json\n" + json.dumps(GOOD_JSON) + "\n```"
    n = _parse_narrative(raw, "CDCA3")
    assert n.open_model != ""


def test_parse_narrative_after_preamble():
    raw = "Here is my synthesis:\n\n" + json.dumps(GOOD_JSON)
    n = _parse_narrative(raw, "CDCA3")
    assert len(n.tensions) == 1


def test_parse_narrative_fallback():
    n = _parse_narrative("not json", "MYGENE")
    assert n.narrative != ""
    assert n.tensions == []
```

- [ ] **Step 2: Run tests to verify they fail**

```bash
pytest tests/test_synthesize.py -v
```

Expected: `ImportError` — `_parse_narrative` not defined yet.

- [ ] **Step 3: Create `affine/synthesize.py`**

```python
"""Stage 2: Opus synthesizes Timeline + prefetch → Narrative + tensions. No MCP."""

from __future__ import annotations

import json
import logging
import os
import re
import time

import anthropic

from .schemas import Narrative, Timeline

logger = logging.getLogger(__name__)

OPUS_MODEL = "claude-opus-4-6"
OPUS_PRICING = {"input": 15.0, "output": 75.0}

SYSTEM_PROMPT = """\
You are a critical molecular biology reviewer synthesizing a gene's discovery history.
You will receive a structured timeline of findings (with methods and confidence levels) plus
pre-fetched database context (DepMap, OpenCell, HPA, OMIM).

YOUR JOB:
1. Write a narrative arc — how understanding of this gene evolved from first discovery to present.
   The narrative should read like the opening of a high-quality review paper: dense, precise, historical.
2. Identify tensions — places where:
   - A finding is stated confidently but rests on a weak method (e.g., single shRNA, no rescue)
   - Two discoveries are in conflict or have not been reconciled
   - A claim from an older paper has not been replicated or validated in human cells
   - Computational predictions are cited as if experimentally confirmed
3. State the open model — the current best mechanistic understanding in 2-3 sentences.

BE A DEVIL'S ADVOCATE: if a finding has only Medium or Low confidence, say so explicitly in the tensions.
Do NOT plan experiments. Do NOT suggest future work. Only summarize and identify tensions.

Respond with a single JSON object — no prose around it:
{
  "narrative": str,       // prose arc, 3-6 paragraphs
  "tensions": [str],      // list of specific tension statements, each self-contained
  "open_model": str       // 2-3 sentence current mechanistic model
}
"""


def _parse_narrative(raw_text: str, gene: str) -> Narrative:
    """Extract Narrative from raw Opus output."""
    # Strategy 1: ```json ... ``` code fence
    fence = re.search(r"```json\s*\n(.*?)\n```", raw_text, re.DOTALL)
    if fence:
        try:
            return Narrative(**json.loads(fence.group(1).strip()))
        except Exception:
            pass

    # Strategy 2: from first {
    brace = raw_text.find("{")
    if brace != -1:
        try:
            return Narrative(**json.loads(raw_text[brace:]))
        except Exception:
            pass

    # Strategy 3: scan
    for match in re.finditer(r"\{", raw_text):
        try:
            return Narrative(**json.loads(raw_text[match.start():]))
        except Exception:
            continue

    logger.warning(f"Narrative JSON parse failed for {gene} — using raw text as narrative")
    return Narrative(
        narrative=raw_text[:2000],
        tensions=[],
        open_model="Parse failed — see narrative field for raw output",
    )


def synthesize_narrative(
    gene: str,
    timeline: Timeline,
    prefetch_data: dict,
    model: str = OPUS_MODEL,
    max_tokens: int = 4000,
    api_key: str | None = None,
) -> tuple[Narrative, dict]:
    """
    Stage 2: send Timeline + prefetch to Opus, return Narrative + cost dict.
    No MCP — Opus reasons from structured input only.
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    timeline_json = timeline.model_dump_json(indent=2)
    prefetch_summary = json.dumps(prefetch_data, indent=2)

    user_prompt = (
        f"Gene: {gene}\n\n"
        f"DISCOVERY TIMELINE:\n{timeline_json}\n\n"
        f"DATABASE CONTEXT (DepMap, OpenCell, HPA, OMIM):\n{prefetch_summary}\n\n"
        f"Write the narrative synthesis and identify tensions. Return JSON only."
    )

    t0 = time.time()
    response = client.messages.create(
        model=model,
        max_tokens=max_tokens,
        system=SYSTEM_PROMPT,
        messages=[{"role": "user", "content": user_prompt}],
    )
    elapsed = time.time() - t0

    raw_text = "".join(b.text for b in response.content if hasattr(b, "text"))

    cost_usd = (
        response.usage.input_tokens * OPUS_PRICING["input"]
        + response.usage.output_tokens * OPUS_PRICING["output"]
    ) / 1_000_000

    logger.info(
        f"Stage 2 done in {elapsed:.1f}s — model: {model}, "
        f"input: {response.usage.input_tokens:,}, output: {response.usage.output_tokens:,}"
    )

    narrative = _parse_narrative(raw_text, gene)

    cost = {
        "opus_model": model,
        "opus_input_tokens": response.usage.input_tokens,
        "opus_output_tokens": response.usage.output_tokens,
        "opus_usd": round(cost_usd, 4),
        "opus_elapsed_seconds": round(elapsed, 1),
    }

    return narrative, cost
```

- [ ] **Step 4: Run tests**

```bash
pytest tests/test_synthesize.py -v
```

Expected: 4 tests pass.

- [ ] **Step 5: Commit**

```bash
git add affine/synthesize.py tests/test_synthesize.py
git commit -m "feat: stage 2 — Opus synthesizes Narrative + tensions"
```

---

## Task 4: Rewrite `examples/annotate_gene.py`

**Files:**
- Modify: `examples/annotate_gene.py`

- [ ] **Step 1: Rewrite the CLI**

```python
#!/usr/bin/env python3
"""
Affine v2 — two-stage gene annotation pipeline.

Usage:
    python examples/annotate_gene.py CDCA3
    python examples/annotate_gene.py CDCA3 --sonnet-model claude-sonnet-4-5 --opus-model claude-opus-4-6
"""

import argparse
import json
import logging
import sys
from datetime import date
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s — %(message)s",
    datefmt="%H:%M:%S",
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from affine.annotate import mine_timeline
from affine.schemas import GeneRecord
from affine.synthesize import synthesize_narrative

RESULTS_DIR = Path(__file__).parent.parent / "results"


def main():
    parser = argparse.ArgumentParser(description="Affine v2 gene annotation pipeline")
    parser.add_argument("gene", help="Gene symbol (e.g. CDCA3)")
    parser.add_argument("--sonnet-model", default="claude-sonnet-4-5",
                        choices=["claude-sonnet-4-5", "claude-sonnet-4-6"],
                        help="Model for Stage 1 literature mining (default: claude-sonnet-4-5)")
    parser.add_argument("--opus-model", default="claude-opus-4-6",
                        choices=["claude-opus-4-6"],
                        help="Model for Stage 2 synthesis (default: claude-opus-4-6)")
    parser.add_argument("--sonnet-max-tokens", type=int, default=8000)
    parser.add_argument("--opus-max-tokens", type=int, default=4000)
    parser.add_argument("--skip-synthesis", action="store_true",
                        help="Run Stage 1 only (saves Timeline, skips Opus)")
    args = parser.parse_args()

    gene = args.gene.upper()

    # Stage 1
    print(f"\nStage 1 — Mining literature for {gene}...")
    timeline, cost1, prefetch_data = mine_timeline(
        gene=gene,
        model=args.sonnet_model,
        max_tokens=args.sonnet_max_tokens,
    )
    print(f"  {len(timeline.discoveries)} discoveries found")
    print(f"  Cost: ${cost1['sonnet_usd']:.4f} ({cost1['sonnet_input_tokens']:,} in / {cost1['sonnet_output_tokens']:,} out)")

    if args.skip_synthesis:
        print("\n[--skip-synthesis] Skipping Stage 2.")
        record = GeneRecord(
            gene=gene,
            timeline=timeline,
            narrative=None,
            prefetch_data=prefetch_data,
            cost=cost1,
            run_date=date.today().isoformat(),
        )
    else:
        # Stage 2
        print(f"\nStage 2 — Synthesizing narrative for {gene}...")
        narrative, cost2 = synthesize_narrative(
            gene=gene,
            timeline=timeline,
            prefetch_data=prefetch_data,
            model=args.opus_model,
            max_tokens=args.opus_max_tokens,
        )
        print(f"  {len(narrative.tensions)} tensions identified")
        print(f"  Cost: ${cost2['opus_usd']:.4f} ({cost2['opus_input_tokens']:,} in / {cost2['opus_output_tokens']:,} out)")

        total_usd = round(cost1["sonnet_usd"] + cost2["opus_usd"], 4)
        cost = {**cost1, **cost2, "total_usd": total_usd}

        record = GeneRecord(
            gene=gene,
            timeline=timeline,
            narrative=narrative,
            prefetch_data=prefetch_data,
            cost=cost,
            run_date=date.today().isoformat(),
        )

    # Save
    RESULTS_DIR.mkdir(exist_ok=True)
    out_path = RESULTS_DIR / f"{gene}.json"
    with open(out_path, "w") as f:
        json.dump(record.model_dump(), f, indent=2)

    print(f"\n{'='*60}")
    print(f"RUN SUMMARY — {gene}")
    print(f"  Discoveries:  {len(timeline.discoveries)}")
    if not args.skip_synthesis and record.narrative:
        print(f"  Tensions:     {len(record.narrative.tensions)}")
        print(f"  Total cost:   ${record.cost.get('total_usd', 0):.4f}")
    print(f"  Saved:        {out_path}")
    print(f"{'='*60}\n")

    if record.narrative:
        print("## Narrative\n")
        print(record.narrative.narrative)
        if record.narrative.tensions:
            print("\n## Tensions\n")
            for t in record.narrative.tensions:
                print(f"- {t}")


if __name__ == "__main__":
    main()
```

Note: `GeneRecord.narrative` must be `Optional[Narrative]` to support `--skip-synthesis`. Update `schemas.py`:

```python
from typing import Literal, Optional

class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline
    narrative: Optional[Narrative] = None   # None if --skip-synthesis
    prefetch_data: dict = {}
    cost: dict = {}
    run_date: str = ""
```

- [ ] **Step 2: Run a quick smoke test (no API call)**

```bash
python examples/annotate_gene.py --help
```

Expected: help text prints without error.

- [ ] **Step 3: Commit**

```bash
git add examples/annotate_gene.py affine/schemas.py
git commit -m "feat: annotate_gene.py v2 CLI — two-stage pipeline"
```

---

## Task 5: Rewrite `examples/build_viewer.py`

**Files:**
- Modify: `examples/build_viewer.py`

The viewer renders three panels per gene: timeline strip, narrative prose, tensions callout. The `prefetch_data` db-strip is unchanged.

- [ ] **Step 1: Rewrite `build_viewer.py`**

Replace the entire file with:

```python
#!/usr/bin/env python3
"""Build static HTML viewer from GeneRecord JSONs in results/."""

import json
import sys
from pathlib import Path

RESULTS_DIR = Path(__file__).parent.parent / "results"
OUT_FILE = RESULTS_DIR / "viewer.html"


def load_records() -> list[dict]:
    records = []
    for path in sorted(RESULTS_DIR.glob("*.json")):
        try:
            with open(path) as f:
                records.append(json.load(f))
        except Exception as e:
            print(f"  Skipping {path.name}: {e}", file=sys.stderr)
    return records


def _db_strip(gene: str, prefetch: dict) -> str:
    dm = prefetch.get("depmap", {})
    is_ess = dm.get("is_common_essential", False)
    dm_label = "Common Essential" if is_ess else "Not Common Essential"
    dm_cls = "badge-essential" if is_ess else "badge-not-essential"
    dm_url = dm.get("url", f"https://depmap.org/portal/gene/{gene}")
    depmap_html = (
        f'<span class="db-label">DepMap {dm.get("release","")}</span>'
        f'<span class="badge {dm_cls}">{dm_label}</span>'
        f'<a class="ext-link small" href="{dm_url}" target="_blank">portal ↗</a>'
    )

    oc = prefetch.get("opencell", {})
    oc_url = oc.get("url", f"https://opencell.czbiohub.org/gene/{gene}")
    if oc.get("profiled"):
        locs = " ".join(
            f'<span class="loc-badge" title="grade {e["grade"]}">{e["compartment"]}</span>'
            for e in oc.get("localizations", [])[:6]
        )
        oc_content = f'<div class="loc-badges">{locs}</div>'
    else:
        oc_content = '<span class="muted">Not in OpenCell</span>'
    opencell_html = (
        f'<span class="db-label">OpenCell</span>{oc_content}'
        f'<a class="ext-link small" href="{oc_url}" target="_blank">portal ↗</a>'
    )

    hpa = prefetch.get("hpa", {})
    hpa_url = hpa.get("url", f"https://www.proteinatlas.org/search/{gene}")
    if hpa.get("profiled") and hpa.get("locations"):
        hpa_locs = " ".join(
            f'<span class="loc-badge loc-{e["reliability"].lower()}" title="{e["reliability"]}">{e["location"]}</span>'
            for e in hpa["locations"][:6]
        )
        hpa_content = f'<div class="loc-badges">{hpa_locs}</div>'
    else:
        hpa_content = '<span class="muted">No HPA data</span>'
    hpa_html = (
        f'<span class="db-label">HPA</span>{hpa_content}'
        f'<a class="ext-link small" href="{hpa_url}" target="_blank">portal ↗</a>'
    )

    omim_entries = prefetch.get("omim", [])
    if omim_entries:
        omim_links = " · ".join(
            f'<a class="ext-link" href="{e["url"]}" target="_blank">{e["mim_id"]}: {e["title"][:50]}</a>'
            for e in omim_entries[:2]
        )
        omim_content = omim_links
    else:
        omim_content = '<span class="muted">No OMIM entry</span>'
    omim_html = f'<span class="db-label">OMIM</span>{omim_content}'

    return f"""<div class="db-strip">
        <div class="db-item">{depmap_html}</div>
        <div class="db-item">{opencell_html}</div>
        <div class="db-item">{hpa_html}</div>
        <div class="db-item">{omim_html}</div>
      </div>"""


def _timeline_strip(discoveries: list[dict]) -> str:
    if not discoveries:
        return '<p class="muted">No discoveries recorded.</p>'
    rows = ""
    for d in discoveries:
        year = d.get("year") or "?"
        finding = d.get("finding", "")
        method = d.get("method", "")
        conf = d.get("confidence", "Low")
        pmids = d.get("pmids", [])
        conf_cls = {"High": "conf-high", "Medium": "conf-med", "Low": "conf-low"}.get(conf, "conf-low")
        pmid_links = " ".join(
            f'<a class="ext-link small" href="https://pubmed.ncbi.nlm.nih.gov/{p}" target="_blank">PMID:{p}</a>'
            for p in pmids[:2]
        )
        rows += f"""<tr>
          <td class="year-cell">{year}</td>
          <td>{finding}</td>
          <td><span class="method-badge">{method}</span></td>
          <td><span class="badge {conf_cls}">{conf}</span></td>
          <td>{pmid_links}</td>
        </tr>"""
    return f"""<table class="timeline-table">
      <thead><tr><th>Year</th><th>Finding</th><th>Method</th><th>Confidence</th><th>PMIDs</th></tr></thead>
      <tbody>{rows}</tbody>
    </table>"""


def _tensions_block(tensions: list[str]) -> str:
    if not tensions:
        return ""
    items = "".join(f"<li>{t}</li>" for t in tensions)
    return f'<div class="tensions-box"><div class="tensions-label">Tensions & Epistemic Gaps</div><ul>{items}</ul></div>'


def build_html(records: list[dict]) -> str:
    gene_cards = ""
    for r in records:
        gene = r.get("gene", "?")
        tl = r.get("timeline", {})
        narr = r.get("narrative") or {}
        prefetch = r.get("prefetch_data", {})
        cost = r.get("cost", {})

        full_name = tl.get("full_name", "")
        aliases = ", ".join(tl.get("aliases", [])) or "—"
        locus = tl.get("chromosomal_locus") or "—"
        length = tl.get("protein_length_aa") or "—"
        mass = tl.get("protein_mass_kda") or "—"
        uniprot_id = tl.get("uniprot_id") or ""
        discoveries = tl.get("discoveries", [])
        current_model = tl.get("current_model", "")
        narrative_text = narr.get("narrative", "")
        tensions = narr.get("tensions", [])
        open_model = narr.get("open_model", "")
        total_usd = cost.get("total_usd", cost.get("sonnet_usd", 0))

        uniprot_link = (
            f'<a class="ext-link" href="https://www.uniprot.org/uniprot/{uniprot_id}" target="_blank">'
            f'UniProt: {uniprot_id}</a>' if uniprot_id else ""
        )

        gene_cards += f"""
    <div class="gene-card" id="{gene}">
      <div class="card-header">
        <div class="gene-title">
          <span class="gene-symbol">{gene}</span>
          <span class="gene-fullname">{full_name}</span>
        </div>
        <div class="card-meta">
          <span class="meta-item">Locus: {locus}</span>
          <span class="meta-item">{length} aa · {mass} kDa</span>
          <span class="meta-item">Aliases: {aliases}</span>
          {uniprot_link}
          <span class="meta-item muted">${total_usd:.4f}</span>
        </div>
      </div>

      {_db_strip(gene, prefetch)}

      <div class="section-label">Discovery Timeline</div>
      <div class="timeline-section">
        {_timeline_strip(discoveries)}
        {"<p class='current-model'><strong>Current model:</strong> " + current_model + "</p>" if current_model else ""}
      </div>

      {"<div class='section-label'>Narrative</div><div class='narrative-section'><p class='narrative-text'>" + narrative_text.replace(chr(10), "</p><p class='narrative-text'>") + "</p></div>" if narrative_text else ""}

      {_tensions_block(tensions)}
      {"<div class='open-model-box'><strong>Working model:</strong> " + open_model + "</div>" if open_model else ""}
    </div>
"""

    nav_links = "".join(
        f'<a href="#{r.get("gene","?")}" class="nav-link">{r.get("gene","?")}</a>'
        for r in records
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>Affine — Gene Records</title>
  <style>
    *, *::before, *::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
    body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; background: #f4f6f9; color: #1a1a2e; line-height: 1.6; }}
    header {{ background: linear-gradient(135deg, #1a1a2e 0%, #16213e 60%, #0f3460 100%); color: white; padding: 2rem 2.5rem 1.5rem; }}
    header h1 {{ font-size: 1.8rem; font-weight: 700; }}
    header p {{ color: #a0aec0; font-size: 0.9rem; margin-top: 0.3rem; }}
    nav {{ background: white; border-bottom: 1px solid #e2e8f0; padding: 0.75rem 2.5rem; display: flex; gap: 0.5rem; flex-wrap: wrap; position: sticky; top: 0; z-index: 100; }}
    .nav-link {{ text-decoration: none; background: #edf2f7; color: #2d3748; padding: 0.25rem 0.75rem; border-radius: 999px; font-size: 0.85rem; font-weight: 600; }}
    .nav-link:hover {{ background: #bee3f8; color: #2b6cb0; }}
    main {{ max-width: 1100px; margin: 2rem auto; padding: 0 1.5rem 4rem; }}
    .gene-card {{ background: white; border-radius: 12px; box-shadow: 0 1px 4px rgba(0,0,0,0.07); margin-bottom: 2rem; overflow: hidden; }}
    .card-header {{ padding: 1.25rem 1.5rem; border-bottom: 1px solid #edf2f7; display: flex; align-items: flex-start; justify-content: space-between; flex-wrap: wrap; gap: 0.75rem; }}
    .gene-symbol {{ font-size: 1.5rem; font-weight: 800; color: #1a1a2e; }}
    .gene-fullname {{ display: block; color: #718096; font-size: 0.95rem; margin-top: 0.1rem; }}
    .card-meta {{ display: flex; flex-wrap: wrap; gap: 0.5rem; align-items: center; font-size: 0.82rem; }}
    .meta-item {{ color: #718096; }}
    .muted {{ color: #a0aec0; }}
    .ext-link {{ color: #3182ce; text-decoration: none; font-weight: 500; }}
    .ext-link.small {{ font-size: 0.78rem; }}
    .badge {{ padding: 0.2rem 0.6rem; border-radius: 999px; font-size: 0.78rem; font-weight: 700; }}
    .conf-high {{ background: #c6f6d5; color: #276749; }}
    .conf-med  {{ background: #fefcbf; color: #7b6800; }}
    .conf-low  {{ background: #fed7d7; color: #9b2c2c; }}
    .badge-essential {{ background: #fed7d7; color: #9b2c2c; }}
    .badge-not-essential {{ background: #c6f6d5; color: #276749; }}
    .db-strip {{ display: flex; border-bottom: 1px solid #edf2f7; background: #f7fafc; }}
    .db-item {{ flex: 1; padding: 0.65rem 1rem; display: flex; align-items: center; gap: 0.4rem; flex-wrap: wrap; border-right: 1px solid #edf2f7; font-size: 0.82rem; }}
    .db-item:last-child {{ border-right: none; }}
    .db-label {{ font-weight: 700; font-size: 0.72rem; text-transform: uppercase; letter-spacing: 0.06em; color: #a0aec0; min-width: 55px; }}
    .loc-badges {{ display: flex; flex-wrap: wrap; gap: 0.25rem; }}
    .loc-badge {{ background: #ebf8ff; color: #2b6cb0; padding: 0.1rem 0.45rem; border-radius: 4px; font-size: 0.75rem; font-weight: 500; }}
    .loc-badge.loc-enhanced  {{ background: #c6f6d5; color: #276749; }}
    .loc-badge.loc-supported {{ background: #ebf8ff; color: #2b6cb0; }}
    .loc-badge.loc-approved  {{ background: #fefcbf; color: #7b6800; }}
    .loc-badge.loc-uncertain {{ background: #fed7d7; color: #9b2c2c; }}
    .section-label {{ font-size: 0.72rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.08em; color: #553c9a; padding: 0.9rem 1.5rem 0.3rem; }}
    .timeline-section {{ padding: 0 1.5rem 1.25rem; overflow-x: auto; }}
    .timeline-table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
    .timeline-table th {{ text-align: left; padding: 0.35rem 0.6rem; background: #f7fafc; color: #718096; font-weight: 600; border-bottom: 1px solid #e2e8f0; }}
    .timeline-table td {{ padding: 0.4rem 0.6rem; border-bottom: 1px solid #f0f4f8; vertical-align: top; }}
    .timeline-table tr:last-child td {{ border-bottom: none; }}
    .year-cell {{ font-weight: 700; color: #2d3748; white-space: nowrap; }}
    .method-badge {{ background: #e9d8fd; color: #553c9a; padding: 0.1rem 0.4rem; border-radius: 4px; font-size: 0.75rem; font-family: monospace; }}
    .current-model {{ margin-top: 0.75rem; font-size: 0.88rem; color: #4a5568; background: #f7fafc; padding: 0.6rem 0.8rem; border-radius: 6px; border-left: 3px solid #553c9a; }}
    .narrative-section {{ padding: 0 1.5rem 1.25rem; }}
    .narrative-text {{ font-size: 0.9rem; color: #2d3748; margin-bottom: 0.75rem; }}
    .tensions-box {{ margin: 0 1.5rem 1.25rem; background: #fffaf0; border: 1px solid #f6e05e; border-radius: 8px; padding: 1rem 1.25rem; }}
    .tensions-label {{ font-size: 0.72rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.08em; color: #b7791f; margin-bottom: 0.5rem; }}
    .tensions-box ul {{ list-style: none; }}
    .tensions-box li {{ padding: 0.3rem 0; border-bottom: 1px solid #fefcbf; font-size: 0.88rem; color: #744210; }}
    .tensions-box li:last-child {{ border-bottom: none; }}
    .tensions-box li::before {{ content: "⚠ "; }}
    .open-model-box {{ margin: 0 1.5rem 1.25rem; background: #ebf8ff; border-left: 3px solid #3182ce; padding: 0.75rem 1rem; font-size: 0.88rem; color: #2c5282; border-radius: 0 6px 6px 0; }}
    footer {{ text-align: center; color: #a0aec0; font-size: 0.8rem; padding: 2rem; }}
  </style>
</head>
<body>
  <header>
    <h1>Affine</h1>
    <p>Gene teleology — discovery history, experimental methods, epistemic tensions</p>
  </header>
  <nav>{nav_links}</nav>
  <main>
    {gene_cards or '<p style="text-align:center;color:#a0aec0;margin-top:3rem;">No records found. Run annotate_gene.py first.</p>'}
  </main>
  <footer>Generated by Affine v2 · {len(records)} gene{"s" if len(records) != 1 else ""}</footer>
</body>
</html>"""


def main():
    print("Loading gene records...")
    records = load_records()
    if not records:
        print("No JSON files found in results/.")
        sys.exit(1)
    print(f"Found {len(records)} record(s): {[r.get('gene', '?') for r in records]}")
    html = build_html(records)
    RESULTS_DIR.mkdir(exist_ok=True)
    OUT_FILE.write_text(html, encoding="utf-8")
    print(f"Viewer saved: {OUT_FILE}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Run a smoke test against existing results**

```bash
python examples/build_viewer.py
```

Expected: viewer builds without errors (may show partial data from old-format JSONs — that's fine).

- [ ] **Step 3: Commit**

```bash
git add examples/build_viewer.py
git commit -m "feat: viewer v2 — timeline strip, narrative, tensions panel"
```

---

## Task 6: End-to-End Test with CDCA3 and CKAP2L

- [ ] **Step 1: Clear old results**

```bash
rm -f /lab/barcheese01/mdiberna/annotator/results/CDCA3.json
rm -f /lab/barcheese01/mdiberna/annotator/results/CKAP2L.json
```

- [ ] **Step 2: Run CDCA3**

```bash
eval "$(conda shell.bash hook)" && conda activate annotator
python examples/annotate_gene.py CDCA3
```

Expected output includes:
- "X discoveries found" (expect 8–15)
- "Y tensions identified" (expect 2–6)
- "Saved: .../results/CDCA3.json"
- Cost printed

- [ ] **Step 3: Run CKAP2L**

```bash
python examples/annotate_gene.py CKAP2L
```

Same expectations.

- [ ] **Step 4: Verify JSON structure**

```bash
python -c "
import json
for gene in ['CDCA3', 'CKAP2L']:
    with open(f'results/{gene}.json') as f:
        d = json.load(f)
    assert 'timeline' in d
    assert 'narrative' in d
    assert len(d['timeline']['discoveries']) > 0
    assert len(d['narrative']['tensions']) > 0
    print(f'{gene}: {len(d[\"timeline\"][\"discoveries\"])} discoveries, {len(d[\"narrative\"][\"tensions\"])} tensions, \${d[\"cost\"].get(\"total_usd\",0):.4f}')
"
```

- [ ] **Step 5: Build viewer**

```bash
python examples/build_viewer.py
```

Expected: `viewer.html` generated, open and verify three panels render per gene.

- [ ] **Step 6: Final commit**

```bash
git add results/  # if not gitignored
git commit -m "feat: affine v2 end-to-end — CDCA3 and CKAP2L pipeline validated"
```

---

## Self-Review

**Spec coverage:**
- ✅ `GeneRecord`, `Timeline`, `Narrative`, `Discovery` schemas — Task 1
- ✅ Stage 1 Sonnet + MCP → Timeline — Task 2
- ✅ Stage 2 Opus (no MCP) → Narrative + tensions — Task 3
- ✅ `annotate_gene.py` CLI — Task 4
- ✅ Viewer: timeline strip, narrative, tensions, db-strip from raw prefetch — Task 5
- ✅ End-to-end test with CDCA3 and CKAP2L — Task 6
- ✅ `batch.py` deferred — noted in spec, not in plan
- ✅ `prefetch.py` unchanged — not touched

**Placeholder scan:** None found.

**Type consistency:**
- `mine_timeline()` returns `(Timeline, dict, dict)` — used correctly in `annotate_gene.py`
- `synthesize_narrative()` returns `(Narrative, dict)` — used correctly
- `GeneRecord.narrative: Optional[Narrative]` — consistent with `--skip-synthesis` path
- `_parse_timeline` / `_parse_narrative` signatures match their test calls
