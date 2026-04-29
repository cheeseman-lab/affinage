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


class ControlledTerm(BaseModel):
    term_id: str                          # e.g. "GO:0005634", "R-HSA-1640170"
    term_label: str = ""                  # resolved post-hoc from cached vocab; Opus omits
    supporting_discovery_ids: list[int] = []  # indices into Timeline.discoveries


class MechanismProfile(BaseModel):
    molecular_activity: list[ControlledTerm] = []  # GO MF slim
    localization: list[ControlledTerm] = []        # GO CC slim
    pathway: list[ControlledTerm] = []             # Reactome Level 1
    complexes: list[str] = []             # free text (post-hoc CORUM match)
    partners: list[str] = []              # free text gene symbols (HGNC-normalized)
    other_free_text: list[str] = []       # vocab-gap signal


class Narrative(BaseModel):
    open_model: str                       # 2-3 sentence consensus with inline PMIDs
    teleology: list[TeleologyStep]        # causally-ordered mechanistic history
    mechanism_profile: Optional[MechanismProfile] = None  # discrete slots for map substrate


class GeneRecord(BaseModel):
    gene: str
    timeline: Timeline                    # from Stage 1 — LLM-extracted discoveries
    narrative: Optional[Narrative] = None # from Stage 2 — LLM synthesis
    prefetch_data: dict = {}              # Viewer bundle — UniProt, DepMap, OpenCell, HPA, OMIM, HGNC, AlphaFold, mouse models, sequence. NEVER seen by LLM stages; freely mutable via scripts/refresh_viewer_bundle.py
    corpus_meta: list[dict] = []          # paper metadata with citation counts (for viewer)
    cost: dict = {}
    run_date: str = ""
    stage1_raw: str = ""                  # raw Sonnet output for debugging
    stage2_raw: str = ""                  # raw Opus output for debugging
