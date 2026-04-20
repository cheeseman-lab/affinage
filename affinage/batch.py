"""Batch annotation using the Anthropic Message Batches API (50% cheaper).

Three phases:
  1. prefetch_all() — parallel Paperclip + metadata fetching, saves to disk
  2. submit_stage1_batch() / submit_stage2_batch() — submit batch requests
  3. poll_and_collect() — poll until done, parse results
"""

from __future__ import annotations

import json
import logging
import os
import time
from pathlib import Path

import anthropic
from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
from anthropic.types.messages.batch_create_params import Request

from .annotate import PRICING, _parse_timeline, mine_timeline
from .annotate import SYSTEM_PROMPT as STAGE1_PROMPT
from .fetch import fetch_papers, format_corpus, rank_papers
from .prefetch import fetch_gene_context, fetch_gene_context_structured
from .schemas import GeneRecord, Narrative, Timeline
from .synthesize import SYSTEM_PROMPT as STAGE2_PROMPT
from .synthesize import _parse_narrative

logger = logging.getLogger(__name__)

PREP_DIR = Path("results/.prep")

# Batch API pricing = 50% of standard
BATCH_DISCOUNT = 0.5


# ---------------------------------------------------------------------------
# Phase 1: Parallel prefetch + corpus to disk
# ---------------------------------------------------------------------------

def _prefetch_one_gene(gene: str, source: str = "pubmed") -> dict:
    """Prefetch all data for one gene. Returns the prep dict."""
    gene = gene.upper()
    prefetch_data = fetch_gene_context_structured(gene)
    prefetch_context = fetch_gene_context(gene)

    aliases = (
        prefetch_data.get("hgnc", {}).get("alias_symbol", []) +
        prefetch_data.get("hgnc", {}).get("prev_symbol", [])
    )
    full_name = prefetch_data.get("uniprot", {}).get("full_name", "")
    papers = fetch_papers(gene, aliases, full_name=full_name, source=source)
    papers = rank_papers(papers, gene)
    corpus = format_corpus(papers, gene)

    corpus_meta = [
        {
            "pmid": p.get("pmid", ""),
            "id": p.get("id", ""),
            "title": p.get("title", ""),
            "date": str(p.get("date", ""))[:10],
            "source": p.get("source", ""),
            "url": p.get("url", ""),
            "citation_count": p.get("citation_count", 0),
            "is_preprint": p.get("is_preprint", False),
        }
        for p in papers
    ]

    return {
        "gene": gene,
        "prefetch_data": prefetch_data,
        "prefetch_context": prefetch_context,
        "corpus": corpus,
        "corpus_meta": corpus_meta,
        "n_papers": len(papers),
        "n_pmids": sum(1 for p in papers if p.get("pmid")),
    }


def prefetch_all(genes: list[str], source: str = "pubmed") -> dict[str, Path]:
    """
    Sequential prefetch for all genes. Saves prep JSON per gene to disk.
    Sequential to avoid rate limits on PubMed/Paperclip and NCBI.
    Returns {gene: prep_path}.
    """
    PREP_DIR.mkdir(parents=True, exist_ok=True)
    genes = [g.upper() for g in genes]
    results: dict[str, Path] = {}

    logger.info(f"Prefetching {len(genes)} genes sequentially (source={source})...")
    for i, gene in enumerate(genes, 1):
        try:
            prep = _prefetch_one_gene(gene, source=source)
            path = PREP_DIR / f"{gene}.json"
            with open(path, "w") as f:
                json.dump(prep, f)
            results[gene] = path
            logger.info(f"  [{i}/{len(genes)}] {gene}: {prep['n_papers']} papers, {prep['n_pmids']} PMIDs")
        except Exception as e:
            logger.error(f"  [{i}/{len(genes)}] {gene}: prefetch failed — {e}")

    logger.info(f"Prefetch complete: {len(results)}/{len(genes)} genes ready")
    return results


# ---------------------------------------------------------------------------
# Phase 2: Submit batch requests
# ---------------------------------------------------------------------------

def submit_stage1_batch(
    prep_paths: dict[str, Path],
    model: str = "claude-sonnet-4-6",
    max_tokens: int = 16000,
    api_key: str | None = None,
) -> str:
    """Submit Stage 1 batch. Returns batch_id."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    requests_list = []
    for gene, path in sorted(prep_paths.items()):
        prep = json.loads(path.read_text())
        user_prompt = (
            f"Gene: {gene}\n\n"
            f"PRE-FETCHED METADATA:\n{prep['prefetch_context']}\n\n"
            f"{prep['corpus']}\n\n"
            f"Extract mechanistic discoveries from the abstracts above. Return JSON only."
        )
        requests_list.append(Request(
            custom_id=gene,
            params=MessageCreateParamsNonStreaming(
                model=model,
                max_tokens=max_tokens,
                system=STAGE1_PROMPT,
                messages=[{"role": "user", "content": user_prompt}],
            ),
        ))

    logger.info(f"Submitting Stage 1 batch: {len(requests_list)} genes, model={model}")
    batch = client.messages.batches.create(requests=requests_list)
    logger.info(f"Stage 1 batch submitted: {batch.id}")
    return batch.id


def submit_stage2_batch(
    stage1_results: dict[str, tuple[Timeline, str]],
    prep_paths: dict[str, Path],
    model: str = "claude-opus-4-6",
    max_tokens: int = 16000,
    api_key: str | None = None,
) -> str:
    """Submit Stage 2 batch. Returns batch_id."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    requests_list = []
    skipped_no_evidence = []
    for gene, (timeline, _raw, _usage) in sorted(stage1_results.items()):
        prep = json.loads(prep_paths[gene].read_text())

        if len(timeline.discoveries) == 0:
            skipped_no_evidence.append(gene)
            continue

        timeline_json = timeline.model_dump_json(indent=2)
        prefetch_summary = json.dumps(prep["prefetch_data"], indent=2)

        user_prompt = (
            f"Gene: {gene}\n\n"
            f"DISCOVERY TIMELINE:\n{timeline_json}\n\n"
            f"DATABASE CONTEXT:\n{prefetch_summary}\n\n"
            f"Produce the open_model and teleology. Return JSON only."
        )
        requests_list.append(Request(
            custom_id=gene,
            params=MessageCreateParamsNonStreaming(
                model=model,
                max_tokens=max_tokens,
                system=STAGE2_PROMPT,
                messages=[{"role": "user", "content": user_prompt}],
            ),
        ))

    if skipped_no_evidence:
        logger.info(f"Stage 2 skipped {len(skipped_no_evidence)} genes with 0 discoveries: {skipped_no_evidence}")

    logger.info(f"Submitting Stage 2 batch: {len(requests_list)} genes, model={model}")
    batch = client.messages.batches.create(requests=requests_list)
    logger.info(f"Stage 2 batch submitted: {batch.id}")
    return batch.id


# ---------------------------------------------------------------------------
# Phase 3: Poll and collect results
# ---------------------------------------------------------------------------

def poll_batch(
    batch_id: str,
    poll_interval: int = 30,
    api_key: str | None = None,
) -> None:
    """Poll until batch completes. Logs progress."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    while True:
        batch = client.messages.batches.retrieve(batch_id)
        counts = batch.request_counts
        logger.info(
            f"  Batch {batch_id}: {batch.processing_status} | "
            f"processing={counts.processing} succeeded={counts.succeeded} "
            f"errored={counts.errored}"
        )
        if batch.processing_status == "ended":
            return
        time.sleep(poll_interval)


def _compute_cost(model: str, input_tokens: int, output_tokens: int) -> float:
    """Batch-rate cost in USD (50% of standard pricing)."""
    pricing = PRICING.get(model, {"input": 3.0, "output": 15.0})
    usd = (input_tokens * pricing["input"] + output_tokens * pricing["output"]) / 1_000_000
    return round(usd * BATCH_DISCOUNT, 6)


def collect_stage1_results(
    batch_id: str,
    model: str = "claude-sonnet-4-6",
    api_key: str | None = None,
) -> dict[str, tuple[Timeline, str, dict]]:
    """Collect Stage 1 batch results.

    Returns {gene: (Timeline, raw_text, usage_dict)} where usage_dict has
    input_tokens, output_tokens, usd (batch-rate).
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    results: dict[str, tuple[Timeline, str, dict]] = {}
    for item in client.messages.batches.results(batch_id):
        gene = item.custom_id
        if item.result.type == "succeeded":
            msg = item.result.message
            raw = "".join(b.text for b in msg.content if hasattr(b, "text"))
            timeline = _parse_timeline(raw, gene)
            usage = {
                "model": model,
                "input_tokens": msg.usage.input_tokens,
                "output_tokens": msg.usage.output_tokens,
                "usd": _compute_cost(model, msg.usage.input_tokens, msg.usage.output_tokens),
            }
            results[gene] = (timeline, raw, usage)
        else:
            logger.warning(f"Stage 1 failed for {gene}: {item.result.type}")

    total_usd = sum(u["usd"] for _, _, u in results.values())
    logger.info(f"Stage 1 collected: {len(results)} genes, total cost ${total_usd:.4f}")
    return results


def retry_zero_discoveries(
    stage1_results: dict[str, tuple[Timeline, str, dict]],
    prep_paths: dict[str, Path],
    model: str = "claude-sonnet-4-6",
    max_tokens: int = 16000,
) -> None:
    """Re-run Stage 1 synchronously for genes with 0 discoveries but non-empty corpus.

    Mutates stage1_results in place, replacing entries that improve on retry.
    Sync retries pay full (non-batch) rates; the usage dict reflects that.
    """
    to_retry = []
    for gene, (timeline, _raw, _usage) in stage1_results.items():
        if len(timeline.discoveries) == 0 and gene in prep_paths:
            prep = json.loads(prep_paths[gene].read_text())
            if prep["n_papers"] > 5:
                to_retry.append(gene)

    if not to_retry:
        return

    logger.info(f"Retrying {len(to_retry)} genes with 0 discoveries: {to_retry}")
    for gene in to_retry:
        prep = json.loads(prep_paths[gene].read_text())
        relaxed_corpus = (
            prep["corpus"] + "\n\nNOTE: If any papers above describe direct experiments about "
            "this gene's molecular function, binding partners, cellular role, or phenotypic "
            "consequence of loss-of-function, include them even if mechanistic detail is limited."
        )
        try:
            timeline, sync_cost, raw = mine_timeline(
                gene=gene, corpus=relaxed_corpus,
                prefetch_context=prep["prefetch_context"],
                model=model, max_tokens=max_tokens,
            )
            if len(timeline.discoveries) > 0:
                logger.info(f"  {gene}: retry found {len(timeline.discoveries)} discoveries")
                # Combine original batch usage with sync retry usage
                _orig_timeline, _orig_raw, orig_usage = stage1_results[gene]
                retry_usage = {
                    "model": model,
                    "input_tokens": orig_usage["input_tokens"] + sync_cost["sonnet_input_tokens"],
                    "output_tokens": orig_usage["output_tokens"] + sync_cost["sonnet_output_tokens"],
                    "usd": round(orig_usage["usd"] + sync_cost["sonnet_usd"], 6),
                    "retried_sync": True,
                }
                stage1_results[gene] = (timeline, raw, retry_usage)
            else:
                logger.info(f"  {gene}: retry still 0 discoveries")
        except Exception as e:
            logger.warning(f"  {gene}: retry failed — {e}")


def collect_stage2_results(
    batch_id: str,
    model: str = "claude-opus-4-6",
    api_key: str | None = None,
) -> dict[str, tuple[Narrative, str, dict]]:
    """Collect Stage 2 batch results.

    Returns {gene: (Narrative, raw_text, usage_dict)}.
    """
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    results: dict[str, tuple[Narrative, str, dict]] = {}
    for item in client.messages.batches.results(batch_id):
        gene = item.custom_id
        if item.result.type == "succeeded":
            msg = item.result.message
            raw = "".join(b.text for b in msg.content if hasattr(b, "text"))
            narrative = _parse_narrative(raw, gene)
            usage = {
                "model": model,
                "input_tokens": msg.usage.input_tokens,
                "output_tokens": msg.usage.output_tokens,
                "usd": _compute_cost(model, msg.usage.input_tokens, msg.usage.output_tokens),
            }
            results[gene] = (narrative, raw, usage)
        else:
            logger.warning(f"Stage 2 failed for {gene}: {item.result.type}")

    total_usd = sum(u["usd"] for _, _, u in results.values())
    logger.info(f"Stage 2 collected: {len(results)} genes, total cost ${total_usd:.4f}")
    return results


def assemble_records(
    stage1_results: dict[str, tuple[Timeline, str, dict]],
    stage2_results: dict[str, tuple[Narrative, str, dict]],
    prep_paths: dict[str, Path],
    stage1_batch_id: str,
    stage2_batch_id: str,
) -> list[GeneRecord]:
    """Assemble final GeneRecords from batch results, including per-gene usage + cost."""
    from datetime import datetime
    empty_usage = {"model": "", "input_tokens": 0, "output_tokens": 0, "usd": 0.0}
    records = []
    for gene in sorted(stage1_results.keys()):
        timeline, raw1, s1_usage = stage1_results[gene]
        if timeline.discoveries:
            narrative, raw2, s2_usage = stage2_results.get(
                gene, (Narrative(open_model="Stage 2 failed", teleology=[]), "", empty_usage)
            )
        else:
            narrative = Narrative(open_model="No mechanistic discoveries found in literature.", teleology=[])
            raw2 = ""
            s2_usage = empty_usage
        prep = json.loads(prep_paths[gene].read_text())

        total_usd = round(s1_usage.get("usd", 0.0) + s2_usage.get("usd", 0.0), 6)

        record = GeneRecord(
            gene=gene,
            timeline=timeline,
            narrative=narrative,
            prefetch_data=prep["prefetch_data"],
            corpus_meta=prep.get("corpus_meta", []),
            cost={
                "stage1": s1_usage,
                "stage2": s2_usage,
                "total_usd": total_usd,
                "stage1_batch_id": stage1_batch_id,
                "stage2_batch_id": stage2_batch_id,
                "note": "batch pricing = 50% of standard",
            },
            run_date=datetime.now().isoformat(timespec="seconds"),
            stage1_raw=raw1,
            stage2_raw=raw2,
        )
        records.append(record)

    total = sum(r.cost.get("total_usd", 0.0) for r in records)
    logger.info(f"Assembled {len(records)} records, total batch cost ${total:.4f}")
    return records
