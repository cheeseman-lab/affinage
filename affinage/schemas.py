"""Pydantic schemas for Affinage gene records."""

from __future__ import annotations

from typing import Literal, Optional

from pydantic import BaseModel


class Discovery(BaseModel):
    year: int | None = None
    finding: str                          # what was established
    method: str                           # experimental method
    journal: str = ""                     # journal name
    confidence: Literal["High", "Medium", "Low"]
    confidence_rationale: str = ""        # method tier + replication status
    pmids: list[str] = []
    is_preprint: bool = False             # True if primary source is a preprint


class Timeline(BaseModel):
    discoveries: list[Discovery]          # chronological, one per mechanistic finding
    current_model: str                    # one-sentence mechanistic consensus


class TeleologyStep(BaseModel):
    year: int | None = None
    claim: str                            # what mechanistic question this answered
    evidence: str                         # method + system (one sentence)
    pmids: list[str] = []
    confidence: Literal["High", "Medium", "Low"]
    gaps: list[str] = []                  # what this does NOT establish


class Narrative(BaseModel):
    open_model: str                       # 2-3 sentence consensus with inline PMIDs
    teleology: list[TeleologyStep]        # causally-ordered mechanistic history


class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline                    # from Stage 1 — LLM-extracted discoveries
    narrative: Optional[Narrative] = None # from Stage 2 — LLM synthesis
    prefetch_data: dict = {}              # UniProt, DepMap, OpenCell, HPA, OMIM, HGNC — never LLM-generated
    corpus_meta: list[dict] = []          # paper metadata with citation counts (for viewer)
    cost: dict = {}
    run_date: str = ""
    stage1_raw: str = ""                  # raw Sonnet output for debugging
    stage2_raw: str = ""                  # raw Opus output for debugging
