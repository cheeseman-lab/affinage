"""Incremental rerun logic: diff today's paper corpus against the last saved run.

Three outcomes per gene:
  - SKIP    → 0 new PMIDs, existing result is current; copy forward cheaply
  - RUN     → new PMIDs found, or no prior result; run full pipeline
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path

from .schemas import GeneRecord

logger = logging.getLogger(__name__)

RESULTS_DIR = Path("results")


class RunDecision(Enum):
    SKIP = "skip"
    RUN = "run"


@dataclass
class DiffResult:
    gene: str
    decision: RunDecision
    new_pmids: list[str]
    known_pmids: set[str]
    prior_record: GeneRecord | None
    reason: str


def get_latest_result(gene: str, results_dir: Path = RESULTS_DIR) -> GeneRecord | None:
    """Return the most recently saved GeneRecord for a gene, or None."""
    gene = gene.upper()
    candidates = sorted(results_dir.glob(f"{gene}_*.json"))
    if not candidates:
        return None
    path = candidates[-1]
    try:
        data = json.loads(path.read_text())
        return GeneRecord.model_validate(data)
    except Exception as e:
        logger.warning(f"Could not load {path}: {e}")
        return None


def _known_pmids(record: GeneRecord) -> set[str]:
    """Extract the set of PMIDs used in a prior run."""
    return {
        str(p["pmid"])
        for p in record.corpus_meta
        if p.get("pmid")
    }


def compute_diff(gene: str, today_papers: list[dict], results_dir: Path = RESULTS_DIR) -> DiffResult:
    """Compare today's fetched papers against the last saved run.

    today_papers: list of paper dicts with a 'pmid' key (from fetch.py).
    Returns a DiffResult with the run decision and PMID delta.
    """
    gene = gene.upper()
    today_pmids = {str(p["pmid"]) for p in today_papers if p.get("pmid")}

    prior = get_latest_result(gene, results_dir)
    if prior is None:
        return DiffResult(
            gene=gene,
            decision=RunDecision.RUN,
            new_pmids=sorted(today_pmids),
            known_pmids=set(),
            prior_record=None,
            reason="no prior result",
        )

    known = _known_pmids(prior)
    new_pmids = sorted(today_pmids - known)

    if not new_pmids:
        return DiffResult(
            gene=gene,
            decision=RunDecision.SKIP,
            new_pmids=[],
            known_pmids=known,
            prior_record=prior,
            reason=f"0 new PMIDs vs {len(known)} known",
        )

    return DiffResult(
        gene=gene,
        decision=RunDecision.RUN,
        new_pmids=new_pmids,
        known_pmids=known,
        prior_record=prior,
        reason=f"{len(new_pmids)} new PMIDs",
    )


def copy_forward(record: GeneRecord) -> GeneRecord:
    """Return a copy of record with run_date updated to now and cost zeroed."""
    data = record.model_dump()
    data["run_date"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    data["cost"] = {**record.cost, "skipped": True, "total_usd": 0.0}
    return GeneRecord.model_validate(data)
