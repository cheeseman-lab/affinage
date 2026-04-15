# Affine v2 — Gene Teleology Pipeline

**Date**: 2026-04-10  
**Status**: Approved for implementation  
**Scope**: Two-stage annotation pipeline (Sonnet timeline + Opus synthesis), updated schema and viewer. Database deferred.

---

## Goal

Replace the current single-call annotation with a two-stage pipeline that captures the *history* of a gene's function — what was discovered, when, by what experimental method, and where the evidence is in tension. Output is a permanent layered record per gene, stored as JSON.

Differentiator from UniProt: not just *what* we know, but *how* we know it and *how confidently*.

---

## Schema: `GeneRecord`

Replaces `GeneAnnotation` and `AnnotationResult`.

```python
class Discovery(BaseModel):
    year: int | None
    finding: str                          # what was established
    method: str                           # experimental method (Co-IP, shRNA KO, cryo-EM, etc.)
    confidence: Literal["High", "Medium", "Low"]
    pmids: list[str] = []

class Timeline(BaseModel):
    gene_symbol: str
    full_name: str
    uniprot_id: str | None
    aliases: list[str] = []
    chromosomal_locus: str | None
    protein_length_aa: int | None
    protein_mass_kda: float | None
    omim_id: str | None
    discoveries: list[Discovery]          # chronological, one entry per finding
    current_model: str                    # one-sentence summary of current consensus

class Narrative(BaseModel):
    narrative: str                        # Opus prose arc — how understanding evolved
    tensions: list[str]                   # explicit epistemic conflicts or overclaims
    open_model: str                       # current best working model of gene function

class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline                    # from Sonnet stage
    narrative: Narrative                  # from Opus stage
    prefetch_data: dict                   # DepMap, OpenCell, HPA, OMIM (raw)
    cost: dict                            # {sonnet_usd, opus_usd, total_usd, ...}
    run_date: str
```

---

## Pipeline

Two sequential API calls per gene:

### Stage 1 — Sonnet + MCP (literature mining)

- Uses PubMed + bioRxiv MCP tools
- System prompt instructs purely factual output: one `Discovery` per significant finding, method explicit, no interpretation
- Searches: founding paper, mechanistic papers, disease/clinical papers, recent preprints
- Cap at 4–8 MCP tool calls (PubMed reliability constraint)
- Returns: `Timeline` JSON + markdown header block

### Stage 2 — Opus (synthesis, no MCP)

- Input: `Timeline` JSON + `prefetch_data` (DepMap, OpenCell, HPA, OMIM)
- No MCP calls — Opus reasons only from the structured input Sonnet assembled
- System prompt instructs: write narrative arc, identify tensions between discoveries (e.g., a finding cited as definitive that rests on a single shRNA experiment), state current working model
- Devil's advocate posture: explicitly flag overclaims relative to method strength
- Returns: `Narrative` JSON + full markdown report

---

## File Structure

```
affine/
  annotate.py      # Stage 1: Sonnet + MCP → Timeline
  synthesize.py    # Stage 2: Opus → Narrative (new file)
  prefetch.py      # unchanged
  schemas.py       # GeneRecord, Timeline, Narrative, Discovery
examples/
  annotate_gene.py # runs both stages sequentially, saves GeneRecord JSON
  build_viewer.py  # updated for new schema
```

`batch.py` deferred — update after single-gene pipeline is validated.

---

## Viewer

Three panels per gene card:

1. **Timeline strip** — vertical chronological list: year | finding | method badge | confidence dot
2. **Narrative** — Opus prose, full width
3. **Tensions** — callout box, each tension as a distinct bullet

`prefetch_data` strip (DepMap badge, OpenCell compartments, HPA localization, OMIM links) remains as-is — rendered directly from raw data, not from LLM text.

---

## Cost Model

| Stage | Model | Est. tokens | Est. cost/gene |
|-------|-------|-------------|----------------|
| Sonnet (mining) | claude-sonnet-4-5 | ~230K in / 5K out | ~$0.77 |
| Opus (synthesis) | claude-opus-4-6 | ~20K in / 3K out | ~$0.53 |
| **Total** | | | **~$1.30/gene** |

Opus input is small (just the Timeline JSON + prefetch, no raw paper text) — this is why the two-stage split is cost-efficient vs. one Opus call doing everything.

20K genes estimate: ~$26,000 (vs. ~$110K all-Opus).

---

## Out of Scope

- Database / queryable index (deferred)
- REST API / MCP server (deferred)
- Batch API support (deferred until single-gene pipeline validated)
- Domain advisor layer (deferred)
- Extended thinking (blocked by MCP beta incompatibility; stub `thinking_trace` field for future)
