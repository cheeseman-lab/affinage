"""Pydantic response models — slim mirrors of `affinage/schemas.py`.

We don't import `affinage` directly so the web service stays installable
without the heavy `affinage` package (no httpx, no anthropic, no torch).
The server returns plain dicts for full records (json.loads of stored JSON
blobs) which already match the GeneRecord shape; these models cover the
slim per-tool projections.
"""

from __future__ import annotations

from typing import Optional

from pydantic import BaseModel


class UniProtSummary(BaseModel):
    gene: str
    accession: Optional[str] = None
    full_name: Optional[str] = None
    length_aa: Optional[int] = None
    mass_kda: Optional[float] = None
    function_text: Optional[str] = None
    subcellular_location: Optional[str] = None
    url: Optional[str] = None


class DiscoveryRow(BaseModel):
    idx: int
    year: Optional[int] = None
    finding: str
    method: str
    journal: str = ""
    confidence: str
    confidence_rationale: str = ""
    is_preprint: int = 0
    pmids: list[str] = []


class TeleologyStep(BaseModel):
    step_idx: int
    year: Optional[int] = None
    claim: str
    evidence: str = ""
    confidence: str = ""
    pmids: list[str] = []
    gaps: list[str] = []


class MechanismTerm(BaseModel):
    term_id: str
    term_label: str = ""
    support_count: int = 0


class MechanismProfile(BaseModel):
    gene: str
    molecular_activity: list[MechanismTerm] = []
    localization: list[MechanismTerm] = []
    pathway: list[MechanismTerm] = []
    partners: list[str] = []
    complexes: list[str] = []


class PaperLookup(BaseModel):
    pmid: str
    title: str = ""
    journal: str = ""
    year: Optional[int] = None
    citations: Optional[int] = None
    is_preprint: int = 0
    url: str
    in_n_genes: int
    genes: list[str] = []


class CorpusPaper(BaseModel):
    pmid: str
    title: str = ""
    journal: str = ""
    year: Optional[int] = None
    citations: Optional[int] = None
    is_preprint: int = 0


class SearchHit(BaseModel):
    gene: str
    full_name: str = ""
    snippet: str = ""


class Health(BaseModel):
    status: str
    db_path: str
    genes: int
    gene_mechanistic_narrative: int


class Version(BaseModel):
    snapshot: str
    content_sha256: str
    corpus_cutoff: str
    run_date_min: str
    run_date_max: str
    genes: int
    service_version: str
