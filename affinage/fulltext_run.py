"""Full-text "run all the way": full-text corpus → Stage 1 (1M context) →
Stage 2 → **standard-schema** annotation DB.

This is the uniform Layer-1 path for the ``fulltext`` bucket. It mirrors
``scripts/run_cohort.run_pipeline`` exactly — same alias filtering, same
zero-discovery retry, same ``GeneRecord`` → ``upsert_record`` write — so the
resulting DB has the identical 15 tables as ``100_gene.db`` and is
indistinguishable downstream (Prometheus, audit, figures). The ONLY differences
are sealed inside corpus acquisition:

  * the corpus is the open-access full-text cascade (``build_fulltext_corpus``)
    rather than abstracts, and
  * Stage 1 runs with the 1M-context beta so the larger corpus fits.

It replaces the old bespoke ``fulltext_annotations`` table written by
``run_fulltext_cohort.py --run-llm`` + ``run_fulltext_stage2.py``.

corpus_meta and the prompt aliases are read from the **v1 abstract prep**
(``results/.prep/{GENE}.json``) — that is where the citation-ranked paper list
and the HGNC alias bundle live. The full-text bodies are cached separately in
``results/.prep_fulltext``.
"""

from __future__ import annotations

import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

from affinage.annotate import mine_timeline
from affinage.fulltext import build_fulltext_corpus
from affinage.schemas import GeneRecord
from affinage.synthesize import OPUS_MODEL, synthesize_narrative

logger = logging.getLogger(__name__)

SONNET = "claude-sonnet-4-6"
OPUS = OPUS_MODEL

# 1M-context beta — the full-text corpus routinely exceeds the 200K default.
FULLTEXT_BETAS = ["context-1m-2025-08-07"]

# Per-gene full-text char budget for the paid run (mirrors run_fulltext_cohort).
DEFAULT_MAX_CHARS = 3_200_000

V1_PREP_DIR = Path("results/.prep")
FULLTEXT_PREP_DIR = Path("results/.prep_fulltext")
FULLTEXT_DB = Path("results/cohort/fulltext.db")


def fulltext_corpus_text(gene: str, ft_result: dict) -> str:
    """Render the full-text corpus into the numbered paper-block format Stage 1
    expects (same shape as ``annotate.format_corpus``, full-text body substituted
    where available)."""
    lines: list[str] = [f"RETRIEVED PAPERS FOR {gene} (full-text enriched):"]
    for j, paper in enumerate(ft_result.get("papers", []), 1):
        lines.append(
            f"\n[{j}] {paper.get('title', '')} | PMID:{paper.get('pmid')}"
            f" | source:{paper.get('source_used')}\n"
            f"    {paper.get('text', '')}"
        )
    return "\n".join(lines)


def _load_v1_prep(gene: str, v1_prep_dir: Path) -> tuple[list[dict], list[str]]:
    """Return ``(corpus_meta, raw_aliases)`` from the v1 abstract prep JSON.

    raw_aliases is the unfiltered HGNC alias+prev-symbol bundle; the caller is
    responsible for the ambiguous-alias filter."""
    p = v1_prep_dir / f"{gene.upper()}.json"
    if not p.exists() or p.stat().st_size == 0:
        return [], []
    try:
        data = json.loads(p.read_text())
    except Exception:
        return [], []
    corpus_meta = data.get("corpus_meta", []) or []
    hgnc = (data.get("prefetch_data", {}) or {}).get("hgnc", {}) or {}
    raw_aliases = list(hgnc.get("alias_symbol", []) or []) + list(hgnc.get("prev_symbol", []) or [])
    return corpus_meta, raw_aliases


def annotate_gene_fulltext(
    gene: str,
    *,
    v1_prep_dir: Path = V1_PREP_DIR,
    ft_prep_dir: Path = FULLTEXT_PREP_DIR,
    alias_owners: dict | None = None,
    api_key: str | None = None,
    sonnet: str = SONNET,
    opus: str = OPUS,
    max_chars: int = DEFAULT_MAX_CHARS,
) -> GeneRecord | None:
    """Annotate one gene from full text and return a standard ``GeneRecord``.

    Returns ``None`` (with a logged reason, never raising) on the known soft
    failures — no v1 corpus, empty corpus, or empty Stage-2 narrative — so a
    single bad gene cannot crash the bucket."""
    from affinage.alias_filter import unambiguous_aliases

    corpus_meta, raw_aliases = _load_v1_prep(gene, v1_prep_dir)
    if not corpus_meta:
        logger.warning("%s: no v1 corpus_meta — skipping", gene)
        return None

    ft = build_fulltext_corpus(gene, corpus_meta, prep_dir=ft_prep_dir, max_chars=max_chars)
    if not ft.get("papers"):
        logger.warning("%s: full-text corpus empty — skipping", gene)
        return None
    corpus_text = fulltext_corpus_text(gene, ft)
    if not corpus_text.strip():
        logger.warning("%s: rendered corpus blank — skipping", gene)
        return None

    aliases = unambiguous_aliases(gene, raw_aliases, alias_owners)

    timeline, c1, s1 = mine_timeline(
        gene,
        corpus_text,
        model=sonnet,
        betas=FULLTEXT_BETAS,
        aliases=aliases or None,
        api_key=api_key,
    )
    # Zero-discovery retry (universal — mirrors run_cohort / batch.py).
    if not timeline.discoveries and corpus_text.strip():
        logger.info("%s: 0 discoveries on first Stage-1 sample; retrying once", gene)
        t2, c1b, s1b = mine_timeline(
            gene,
            corpus_text,
            model=sonnet,
            betas=FULLTEXT_BETAS,
            aliases=aliases or None,
            api_key=api_key,
        )
        if t2.discoveries:
            timeline, s1 = t2, s1b
        for k in ("sonnet_input_tokens", "sonnet_output_tokens"):
            c1[k] = c1.get(k, 0) + c1b.get(k, 0)
        c1["sonnet_usd"] = round(c1.get("sonnet_usd", 0.0) + c1b.get("sonnet_usd", 0.0), 4)
        c1["stage1_retried"] = True

    narrative, c2, s2 = synthesize_narrative(gene, timeline, model=opus, api_key=api_key)
    if not (narrative.mechanistic_narrative or "").strip():
        logger.warning("%s: empty Stage-2 narrative — skipping upsert", gene)
        return None

    total_usd = round(c1.get("sonnet_usd", 0.0) + c2.get("opus_usd", 0.0), 6)
    return GeneRecord(
        gene=gene,
        timeline=timeline,
        narrative=narrative,
        prefetch_data={},
        corpus_meta=[],
        cost={"stage1": c1, "stage2": c2, "total_usd": total_usd},
        run_date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        stage1_raw=s1,
        stage2_raw=s2,
    )


def run_fulltext_pipeline(
    genes: list[str],
    db: Path = FULLTEXT_DB,
    *,
    v1_prep_dir: Path = V1_PREP_DIR,
    ft_prep_dir: Path = FULLTEXT_PREP_DIR,
    workers: int = 4,
    api_key: str | None = None,
    max_chars: int = DEFAULT_MAX_CHARS,
) -> dict:
    """Annotate *genes* from full text into a standard-schema *db*.

    Returns a summary dict with keys: db, ok, failed, n, seconds — matching
    ``run_cohort.run_pipeline``."""
    from affinage.corpus_filter import load_alias_owners
    from affinage.db import init_db, upsert_record

    init_db(db)
    alias_owners = load_alias_owners()

    def _one(gene: str) -> bool:
        record = annotate_gene_fulltext(
            gene,
            v1_prep_dir=v1_prep_dir,
            ft_prep_dir=ft_prep_dir,
            alias_owners=alias_owners,
            api_key=api_key,
            max_chars=max_chars,
        )
        if record is None:
            return False
        upsert_record(record, db)
        return True

    t0, ok, n_failed = time.time(), 0, 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(_one, g): g for g in genes}
        for fut in as_completed(futures):
            gene = futures[fut]
            try:
                ok += int(fut.result())
            except Exception as exc:  # one bad gene must not kill the run
                n_failed += 1
                logger.error("[ERROR] %s: %s", gene, exc)
    return {
        "db": str(db),
        "ok": ok,
        "failed": n_failed,
        "n": len(genes),
        "seconds": round(time.time() - t0),
    }
