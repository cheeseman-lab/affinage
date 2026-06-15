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
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path

import anthropic
from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
from anthropic.types.messages.batch_create_params import Request

from .alias_filter import unambiguous_aliases
from .annotate import PRICING, _parse_timeline, build_stage1_user_prompt, mine_timeline
from .annotate import SYSTEM_PROMPT as STAGE1_PROMPT
from .corpus_filter import load_alias_owners, load_precision_inputs
from .fetch import fetch_papers, format_corpus, rank_papers
from .prefetch import fetch_viewer_bundle
from .pubmed import fetch_abstracts, search_pubmed
from .schemas import GeneRecord, Narrative, Timeline
from .synthesize import SYSTEM_PROMPT as STAGE2_PROMPT
from .synthesize import (
    _is_parse_failure,
    _parse_narrative,
    build_stage2_user_prompt,
    synthesize_narrative,
)

logger = logging.getLogger(__name__)

# Anthropic batch custom_id pattern. Gene symbols that violate it (e.g. cluster
# sentinels like PCDHA@) are skipped with a warning at submit time.
_CUSTOM_ID_RE = re.compile(r"^[a-zA-Z0-9_-]{1,64}$")

PREP_DIR = Path("results/.prep")

# Batch API pricing = 50% of standard
BATCH_DISCOUNT = 0.5


@lru_cache(maxsize=1)
def _alias_owners_cached() -> dict:
    """HGNC alias-collision map, loaded once. {} if the dump is absent → the
    ambiguous-alias filter degrades to a no-op (keeps all aliases)."""
    return load_alias_owners()


def _prompt_aliases(gene: str, hgnc: dict) -> list[str]:
    """The Stage-1 prompt aliases for a gene: HGNC alias+previous symbols filtered
    through unambiguous_aliases, so an ambiguous alias (claimed by another gene,
    e.g. MCT4) is never asserted to the model as 'the SAME gene'. Identical to the
    filtering run_cohort applies before mine_timeline — keeps the genome batch run
    prompt-identical to the winning cohort run."""
    raw = list(hgnc.get("alias_symbol", []) or []) + list(hgnc.get("prev_symbol", []) or [])
    return unambiguous_aliases(gene, raw, _alias_owners_cached())


# ---------------------------------------------------------------------------
# Phase 1: Parallel prefetch + corpus to disk
# ---------------------------------------------------------------------------


def _prefetch_one_gene(gene: str, source: str = "pubmed", precision: dict | None = None) -> dict:
    """Prefetch all data for one gene. Returns the prep dict.

    prefetch_data is the viewer bundle — stored on the record, rendered in the
    viewer, and NEVER shown to the LLM. No prefetch_context text field anymore.

    `precision` carries the catalog-denylist / alias-filter / fan-out inputs
    (canonical_universe, denylist, fanout) loaded once per run; None leaves the
    precision layer a no-op.
    """
    gene = gene.upper()
    prefetch_data = fetch_viewer_bundle(gene)

    aliases = prefetch_data.get("hgnc", {}).get("alias_symbol", []) + prefetch_data.get(
        "hgnc", {}
    ).get("prev_symbol", [])
    full_name = prefetch_data.get("uniprot", {}).get("full_name", "")
    precision = precision or {}
    papers = fetch_papers(
        gene,
        aliases,
        full_name=full_name,
        source=source,
        canonical_universe=precision.get("canonical_universe"),
        denylist=precision.get("denylist"),
        fanout=precision.get("fanout"),
    )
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
        "corpus": corpus,
        "corpus_meta": corpus_meta,
        "n_papers": len(papers),
        "n_pmids": sum(1 for p in papers if p.get("pmid")),
    }


def prefetch_all(
    genes: list[str],
    source: str = "pubmed",
    max_workers: int = 4,
    use_precision: bool = True,
    prep_dir: Path = PREP_DIR,
    refresh: bool = False,
) -> dict[str, Path]:
    """
    Parallel prefetch for all genes. Saves prep JSON per gene to disk.
    Uses a ThreadPoolExecutor; NCBI rate limit is enforced by the shared
    throttle in affinage._ncbi. Returns {gene: prep_path}.

    `use_precision` (default True) loads those inputs once and applies the
    precision layer to every fetch. Set False to reproduce the pre-layer corpus
    for comparison.

    `prep_dir` lets callers namespace the on-disk corpus cache; defaults to the
    module PREP_DIR.

    `refresh` (default False) re-fetches every gene even if a prep JSON already
    exists, overwriting the on-disk corpus. The default reuse makes partial-run
    restarts cheap; a maintenance rerun that must detect newly-published papers
    sets refresh=True so the diff compares against a current corpus rather than
    the stale cache that produced the prior record.
    """
    prep_dir.mkdir(parents=True, exist_ok=True)
    genes = [g.upper() for g in genes]
    results: dict[str, Path] = {}

    # Reuse existing prep JSONs on disk — _prefetch_one_gene re-hits PubMed
    # every call, so the cache here saves real HTTP work after a partial run.
    # refresh=True bypasses the cache so a fresh corpus is fetched.
    cached: list[str] = []
    todo: list[str] = []
    for gene in genes:
        path = prep_dir / f"{gene}.json"
        if not refresh and path.exists() and path.stat().st_size > 0:
            results[gene] = path
            cached.append(gene)
        else:
            todo.append(gene)
    if cached:
        logger.info(
            f"Reusing {len(cached)} existing prep JSONs from {prep_dir} "
            f"({len(todo)} genes still to fetch)"
        )

    if not todo:
        logger.info(f"Prefetch complete: {len(results)}/{len(genes)} genes ready (all cached)")
        return results

    logger.info(
        f"Prefetching {len(todo)} genes in parallel (workers={max_workers}, source={source})..."
    )

    precision = load_precision_inputs() if use_precision else None
    if precision:
        cu = precision["canonical_universe"]
        cu_desc = (
            f"{len(cu)} alias-collision tokens"
            if isinstance(cu, dict)
            else f"{len(cu)} canonical symbols"
        )
        logger.info(
            f"  precision layer active — {len(precision['denylist'])} catalog PMIDs, "
            f"{cu_desc}, fan-out for {len(precision['fanout'])} PMIDs"
        )

    def _run(gene: str) -> tuple[str, dict | None, Exception | None]:
        try:
            return gene, _prefetch_one_gene(gene, source=source, precision=precision), None
        except Exception as e:
            return gene, None, e

    n_done = 0
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futures = {ex.submit(_run, g): g for g in todo}
        for fut in as_completed(futures):
            gene, prep, err = fut.result()
            n_done += 1
            if err is not None or prep is None:
                logger.error(f"  [{n_done}/{len(todo)}] {gene}: prefetch failed — {err}")
                continue
            path = prep_dir / f"{gene}.json"
            with open(path, "w") as f:
                json.dump(prep, f)
            results[gene] = path
            logger.info(
                f"  [{n_done}/{len(todo)}] {gene}: "
                f"{prep['n_papers']} papers, {prep['n_pmids']} PMIDs"
            )

    logger.info(f"Prefetch complete: {len(results)}/{len(genes)} genes ready")
    return results


# ---------------------------------------------------------------------------
# Phase 2: Submit batch requests
# ---------------------------------------------------------------------------


def submit_stage1_batch(
    prep_paths: dict[str, Path],
    model: str = "claude-sonnet-4-6",
    max_tokens: int = 32000,
    api_key: str | None = None,
) -> str:
    """Submit Stage 1 batch. Returns batch_id."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    requests_list = []
    skipped_bad_id = []
    for gene, path in sorted(prep_paths.items()):
        if not _CUSTOM_ID_RE.match(gene):
            skipped_bad_id.append(gene)
            continue
        prep = json.loads(path.read_text())
        hgnc = prep.get("prefetch_data", {}).get("hgnc", {})
        aliases = _prompt_aliases(gene, hgnc)
        user_prompt = build_stage1_user_prompt(gene, prep["corpus"], aliases or None)
        requests_list.append(
            Request(
                custom_id=gene,
                params=MessageCreateParamsNonStreaming(
                    model=model,
                    max_tokens=max_tokens,
                    system=STAGE1_PROMPT,
                    messages=[{"role": "user", "content": user_prompt}],
                ),
            )
        )

    if skipped_bad_id:
        logger.warning(
            f"Stage 1 skipped {len(skipped_bad_id)} genes whose symbols violate "
            f"Anthropic custom_id pattern [a-zA-Z0-9_-]{{1,64}}: {skipped_bad_id}"
        )
    logger.info(f"Submitting Stage 1 batch: {len(requests_list)} genes, model={model}")
    batch = client.messages.batches.create(requests=requests_list)
    logger.info(f"Stage 1 batch submitted: {batch.id}")
    return batch.id


def submit_stage2_batch(
    stage1_results: dict[str, tuple[Timeline, str]],
    prep_paths: dict[str, Path],
    model: str = "claude-opus-4-8",
    max_tokens: int = 16000,
    api_key: str | None = None,
) -> str:
    """Submit Stage 2 batch. Returns batch_id."""
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    client = anthropic.Anthropic(api_key=key)

    requests_list = []
    skipped_no_evidence = []
    for gene, (timeline, _raw, _usage) in sorted(stage1_results.items()):
        if len(timeline.discoveries) == 0:
            skipped_no_evidence.append(gene)
            continue

        user_prompt = build_stage2_user_prompt(gene, timeline)
        requests_list.append(
            Request(
                custom_id=gene,
                params=MessageCreateParamsNonStreaming(
                    model=model,
                    max_tokens=max_tokens,
                    system=STAGE2_PROMPT,
                    messages=[{"role": "user", "content": user_prompt}],
                ),
            )
        )

    if skipped_no_evidence:
        logger.info(
            f"Stage 2 skipped {len(skipped_no_evidence)} genes with 0 discoveries: "
            f"{skipped_no_evidence}"
        )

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
                # Persist stop_reason so the audit (R10) / narrative_status can
                # classify refusals from stored data — the sync path stored this,
                # the batch path previously dropped it (cohort↔genome divergence).
                "stage1_stop_reason": msg.stop_reason,
            }
            results[gene] = (timeline, raw, usage)
        else:
            logger.warning(f"Stage 1 failed for {gene}: {item.result.type}")

    total_usd = sum(u["usd"] for _, _, u in results.values())
    logger.info(f"Stage 1 collected: {len(results)} genes, total cost ${total_usd:.4f}")
    return results


def _is_generic_name(gene: str, name: str | None) -> bool:
    """A UniProt full_name carrying no retrieval signal beyond the symbol itself —
    missing, 'Uncharacterized…'/'Putative uncharacterized…', or just the symbol
    (optionally 'Protein {GENE}'). Such a name cannot seed a useful re-retrieval."""
    if not name:
        return True
    nm = name.strip()
    if re.fullmatch(r"(protein )?" + re.escape(gene), nm, re.I):
        return True
    return nm.lower().startswith(("uncharacterized", "putative uncharacterized"))


def _name_corpus(gene: str, full_name: str) -> tuple[str, list[dict]]:
    """Retrieve a fresh corpus by UniProt protein NAME, bypassing the symbol.

    Returns (corpus_text, corpus_meta) in the same shape _prefetch_one_gene
    produces, so a recovery can overwrite a gene's prep provenance cleanly.
    """
    pmids = search_pubmed(full_name, [], max_results=40)
    papers = fetch_abstracts(pmids) if pmids else []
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
    return corpus, corpus_meta


def _combine_usage(orig_usage: dict, sync_cost: dict, model: str) -> dict:
    """Fold a synchronous Stage-1 retry's usage into the original batch usage."""
    return {
        "model": model,
        "input_tokens": orig_usage.get("input_tokens", 0) + sync_cost.get("sonnet_input_tokens", 0),
        "output_tokens": orig_usage.get("output_tokens", 0)
        + sync_cost.get("sonnet_output_tokens", 0),
        "usd": round(orig_usage.get("usd", 0.0) + sync_cost.get("sonnet_usd", 0.0), 6),
        "retried_sync": True,
    }


def retry_zero_discoveries(
    stage1_results: dict[str, tuple[Timeline, str, dict]],
    prep_paths: dict[str, Path],
    model: str = "claude-sonnet-4-6",
    max_tokens: int = 16000,
) -> None:
    """Rescue Stage-1 genes that returned 0 discoveries, in two escalating steps.

    Step 1 (same corpus): resample Stage 1 once on the existing corpus — a single
    Sonnet sample can miss an on-target paper in a noisy corpus. Behaviourally
    identical to run_cohort's inline retry, so the genome run resamples exactly the
    set the winning cohort run would.

    Step 2 (re-retrieval by name): a gene still at 0 with a distinctive UniProt
    full_name had its literature missed by the *symbol* search (off-target or empty
    corpus); resampling the same bad corpus cannot fix that. Retrieve a fresh corpus
    BY PROTEIN NAME, inject the name into the Stage-1 aliases, and re-run. The
    canonical symbol stays the prompt subject, so off-target name hits are still
    rejected. On success the gene's prep corpus/corpus_meta are rewritten so the
    final record's provenance matches the corpus the discoveries came from.

    Mutates stage1_results (and, for name recoveries, the on-disk prep) in place.
    Sync retries pay full (non-batch) rates; usage dicts reflect that.
    """
    # ---- Step 1: same-corpus resample (non-empty corpora only) ----
    same_corpus = []
    for gene, (timeline, _raw, _usage) in stage1_results.items():
        if len(timeline.discoveries) == 0 and gene in prep_paths:
            prep = json.loads(prep_paths[gene].read_text())
            if (prep.get("corpus") or "").strip():
                same_corpus.append(gene)

    if same_corpus:
        logger.info(
            f"Retrying {len(same_corpus)} genes with 0 discoveries (same corpus): {same_corpus}"
        )
        for gene in same_corpus:
            prep = json.loads(prep_paths[gene].read_text())
            hgnc = prep.get("prefetch_data", {}).get("hgnc", {})
            aliases = _prompt_aliases(gene, hgnc)
            try:
                timeline, sync_cost, raw = mine_timeline(
                    gene=gene,
                    corpus=prep["corpus"],
                    model=model,
                    max_tokens=max_tokens,
                    aliases=aliases or None,
                )
                if len(timeline.discoveries) > 0:
                    logger.info(
                        f"  {gene}: same-corpus retry found {len(timeline.discoveries)} discoveries"
                    )
                    _t, _r, orig_usage = stage1_results[gene]
                    stage1_results[gene] = (
                        timeline,
                        raw,
                        _combine_usage(orig_usage, sync_cost, model),
                    )
                else:
                    logger.info(f"  {gene}: same-corpus retry still 0 discoveries")
            except Exception as e:
                logger.warning(f"  {gene}: same-corpus retry failed — {e}")

    # ---- Step 2: re-retrieval by UniProt name (genes still at 0) ----
    name_candidates = []
    for gene, (timeline, _raw, _usage) in stage1_results.items():
        if len(timeline.discoveries) > 0 or gene not in prep_paths:
            continue
        prep = json.loads(prep_paths[gene].read_text())
        full_name = (prep.get("prefetch_data", {}).get("uniprot") or {}).get("full_name")
        if not _is_generic_name(gene, full_name):
            name_candidates.append((gene, full_name))

    if not name_candidates:
        return

    logger.info(
        f"Re-retrieving {len(name_candidates)} still-0 genes by UniProt name: "
        f"{[g for g, _ in name_candidates]}"
    )
    for gene, full_name in name_candidates:
        prep = json.loads(prep_paths[gene].read_text())
        hgnc = prep.get("prefetch_data", {}).get("hgnc", {})
        # Inject the protein name so Stage 1 accepts on-target name-retrieved papers;
        # the symbol is still the subject, so off-target hits are rejected.
        aliases = [full_name] + _prompt_aliases(gene, hgnc)
        try:
            corpus, corpus_meta = _name_corpus(gene, full_name)
            if not corpus.strip():
                logger.info(f"  {gene}: name search returned no corpus")
                continue
            timeline, sync_cost, raw = mine_timeline(
                gene=gene,
                corpus=corpus,
                model=model,
                max_tokens=max_tokens,
                aliases=aliases,
            )
            if len(timeline.discoveries) == 0:
                logger.info(
                    f"  {gene}: still 0 discoveries after name re-retrieval "
                    f"({len(corpus_meta)} papers)"
                )
                continue
            logger.info(
                f"  {gene}: name re-retrieval recovered {len(timeline.discoveries)} discoveries "
                f"from {len(corpus_meta)} papers"
            )
            _t, _r, orig_usage = stage1_results[gene]
            usage = _combine_usage(orig_usage, sync_cost, model)
            usage["name_recovered"] = True
            stage1_results[gene] = (timeline, raw, usage)
            # Rewrite prep provenance so the record's corpus_meta matches the corpus
            # these discoveries came from (collect_stage2_results reads it from disk).
            prep["corpus"] = corpus
            prep["corpus_meta"] = corpus_meta
            prep["n_papers"] = len(corpus_meta)
            prep["n_pmids"] = sum(1 for m in corpus_meta if m.get("pmid"))
            prep["name_recovery"] = {"query": full_name}
            prep_paths[gene].write_text(json.dumps(prep))
        except Exception as e:
            logger.warning(f"  {gene}: name re-retrieval failed — {e}")


def collect_stage2_results(
    batch_id: str,
    model: str = "claude-opus-4-8",
    api_key: str | None = None,
    stage1_results: dict[str, tuple[Timeline, str, dict]] | None = None,
) -> dict[str, tuple[Narrative, str, dict]]:
    """Collect Stage 2 batch results.

    If stage1_results is provided, mechanism_profile is validated against each
    gene's Timeline (drops terms with out-of-range supporting_discovery_ids).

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
            timeline = stage1_results.get(gene, (None,))[0] if stage1_results else None
            narrative = _parse_narrative(raw, gene, timeline=timeline)
            usage = {
                "model": model,
                "input_tokens": msg.usage.input_tokens,
                "output_tokens": msg.usage.output_tokens,
                "usd": _compute_cost(model, msg.usage.input_tokens, msg.usage.output_tokens),
                # See Stage-1 note: persist stop_reason so refusals are classifiable
                # from stored data (batch path used to drop it vs the sync path).
                "stage2_stop_reason": msg.stop_reason,
            }
            results[gene] = (narrative, raw, usage)
        else:
            logger.warning(f"Stage 2 failed for {gene}: {item.result.type}")

    # Re-synthesize batch parse-failures via the sync path, which resamples on
    # malformed JSON (e.g. the model split the record into two top-level objects).
    # Minimal spend (only the ~1% that failed) and a clean object — no merge. Same
    # recovery the cohort/sync path gets, so the genome run doesn't silently lose
    # otherwise-good annotations.
    if stage1_results:
        for gene, (narrative, raw, usage) in list(results.items()):
            if not _is_parse_failure(narrative):
                continue
            timeline = stage1_results.get(gene, (None,))[0]
            if timeline is None:
                continue
            logger.info(f"  {gene}: Stage-2 batch result unparseable — re-synthesizing (sync)")
            try:
                narr2, cost2, raw2 = synthesize_narrative(gene, timeline, model=model, api_key=key)
            except Exception as e:
                logger.warning(f"  {gene}: re-synthesis failed — {e}")
                continue
            if not _is_parse_failure(narr2):
                results[gene] = (
                    narr2,
                    raw2,
                    {
                        "model": model,
                        "input_tokens": usage["input_tokens"] + cost2.get("opus_input_tokens", 0),
                        "output_tokens": usage["output_tokens"]
                        + cost2.get("opus_output_tokens", 0),
                        "usd": round(usage["usd"] + cost2.get("opus_usd", 0.0), 6),
                        "resynth_parse_fail": True,
                    },
                )
                logger.info(f"  {gene}: recovered on re-synthesis")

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
                gene,
                (Narrative(mechanistic_narrative="Stage 2 failed", teleology=[]), "", empty_usage),
            )
        else:
            narrative = Narrative(
                mechanistic_narrative="No mechanistic discoveries found in literature.",
                teleology=[],
            )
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
