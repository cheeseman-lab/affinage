"""Pydantic schemas for Affinage gene records."""

from __future__ import annotations

from typing import Literal, Optional

from pydantic import BaseModel, field_validator


def _none_to_empty_str(v):
    """Coerce a JSON null to "" for string fields. Opus occasionally emits
    `"evidence": null` (etc.) inside otherwise-valid JSON; without this a single
    null field would fail validation and discard an entire rich narrative (the
    CD8B/MOGAT2-class silent parse failures). An absent string slot is
    semantically equivalent to "" here, so coercing is lossless."""
    return "" if v is None else v


class Discovery(BaseModel):
    year: int | None = None
    finding: str = ""  # what was established
    method: str = ""  # experimental method
    journal: str = ""  # journal name
    confidence: Literal["High", "Medium", "Low"]
    confidence_rationale: str = ""  # method tier + replication status
    pmids: list[str] = []
    is_preprint: bool = False  # True if primary source is a preprint

    _coerce_strs = field_validator("finding", "method", "journal", "confidence_rationale",
                                   mode="before")(_none_to_empty_str)


class Timeline(BaseModel):
    discoveries: list[Discovery]  # chronological, one per mechanistic finding
    current_model: str  # one-sentence mechanistic consensus


class TeleologyStep(BaseModel):
    year: int | None = None
    claim: str = ""  # what mechanistic question this answered
    evidence: str = ""  # method + system (one sentence)
    pmids: list[str] = []
    confidence: Literal["High", "Medium", "Low"]
    gaps: list[str] = []  # what this does NOT establish

    _coerce_strs = field_validator("claim", "evidence", mode="before")(_none_to_empty_str)


class ControlledTerm(BaseModel):
    term_id: str  # e.g. "GO:0005634", "R-HSA-1640170"
    term_label: str = ""  # resolved post-hoc from cached vocab; Opus omits
    supporting_discovery_ids: list[int] = []  # indices into Timeline.discoveries


class MechanismProfile(BaseModel):
    molecular_activity: list[ControlledTerm] = []  # GO MF slim
    localization: list[ControlledTerm] = []  # GO CC slim
    pathway: list[ControlledTerm] = []  # Reactome Level 1
    complexes: list[str] = []  # free text (post-hoc CORUM match)
    partners: list[str] = []  # free text gene symbols (HGNC-normalized)
    other_free_text: list[str] = []  # vocab-gap signal


class Narrative(BaseModel):
    mechanistic_narrative: str  # 2-3 sentence consensus with inline PMIDs
    teleology: list[TeleologyStep]  # causally-ordered mechanistic history
    mechanism_profile: Optional[MechanismProfile] = None  # discrete slots for map substrate


class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline  # from Stage 1 — LLM-extracted discoveries
    narrative: Optional[Narrative] = None  # from Stage 2 — LLM synthesis
    prefetch_data: dict = {}  # Viewer bundle — UniProt, DepMap, OpenCell, HPA, OMIM, HGNC, AlphaFold, mouse models, sequence. NEVER seen by LLM stages.
    corpus_meta: list[dict] = []  # paper metadata with citation counts (for viewer)
    cost: dict = {}
    run_date: str = ""
    stage1_raw: str = ""  # raw Sonnet output for debugging
    stage2_raw: str = ""  # raw Opus output for debugging
