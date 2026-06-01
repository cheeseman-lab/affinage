"""Round 2 retry pass: re-annotate R1∪R2∪R3-flagged genes with an
augmented corpus and the round-2 prompts.

Architecture:

  - **Selection**: triggers on R1 (zero-discovery), R2 (symmetric-alias),
    and R3 (corpus-disjointness) structural rules from `affinage.qc_rules`.
  - **Corpus**: augmented = original [Title]-search corpus ∪ gene2pubmed PMIDs,
    deduped. Both sources are shown to Stage 1; the round-2 prompt tells the
    LLM to classify each paper as KEEP/EXCLUDE before extracting discoveries.
  - **Stage 1 prompt**: `affinage.annotate.SYSTEM_PROMPT_ROUND2` — adds an
    upfront classify-then-extract instruction targeting alias collisions and
    alt-locus products.
  - **Stage 2 prompt**: `affinage.synthesize.SYSTEM_PROMPT_ROUND2` — accepts
    UniProt full_name as a passive identity anchor with refusal instructions.
  - **Persistence**: writes to a new `gene_round2` table (parallel to
    `gene_retry`) and overwrites the canonical `genes` row with v2 outputs.

Idempotent: a gene already in `gene_round2` is skipped on re-run.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

_env_file = REPO / ".env"
if _env_file.exists():
    from dotenv import load_dotenv

    load_dotenv(_env_file)

import anthropic
from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
from anthropic.types.messages.batch_create_params import Request

from affinage.annotate import (
    SYSTEM_PROMPT_ROUND2 as STAGE1_PROMPT_ROUND2,
)
from affinage.annotate import (
    _parse_timeline,
)
from affinage.batch import _compute_cost
from affinage.citations import fetch_citation_counts
from affinage.db import (
    DB_PATH,
    get_record,
    has_retry,
    has_round2,
    init_db,
    upsert_record,
    upsert_round2,
)
from affinage.fetch import format_corpus, rank_papers
from affinage.pubmed import (
    fetch_abstracts,
    lookup_entrez_id,
    search_gene2pubmed,
)
from affinage.qc_rules import (
    r1_trigger_set,
    r2_trigger_set,
    r3_trigger_from_corpora,
    title_corpus_pmids,
)
from affinage.schemas import GeneRecord, Narrative, Timeline
from affinage.synthesize import (
    SYSTEM_PROMPT_ROUND2 as STAGE2_PROMPT_ROUND2,
)
from affinage.synthesize import (
    _parse_narrative,
    format_timeline_for_synthesis,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger("run_round2")

PREP_DIR = REPO / "results" / ".prep_round2"
PREP_V1_DIR = REPO / "results" / ".prep"
G2P_DIR = REPO / "results" / ".g2p_pmids"

STAGE1_MODEL = "claude-sonnet-4-6"
STAGE2_MODEL = "claude-opus-4-8"
STAGE1_MAX_TOKENS = 16000
STAGE2_MAX_TOKENS = 16000

# Anthropic batch API has a 256 MB per-batch payload limit. The original
# genome run used chunk_size=2000 for an avg ~80 KB corpus. Round 2 corpus
# is augmented (avg ~130 KB), so chunk smaller.
STAGE1_CHUNK_SIZE = 1500
STAGE2_CHUNK_SIZE = 1500
G2P_NEW_PAPERS_CAP = 30  # cap on new gene2pubmed papers added beyond v1

_CUSTOM_ID_RE = re.compile(r"^[a-zA-Z0-9_-]{1,64}$")


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------


def select_pool(db_path: Path) -> tuple[list[str], dict[str, str]]:
    """Return (genes, rules_fired_per_gene) for the Round 2 retry pool.

    Pool = R1 ∪ R2 ∪ R3 (all structurally-flagged genes get the unified
    Round 2 treatment) − genes already in `gene_round2` (idempotent).

    R1 = n_discoveries=0 AND not yet retried — a pure structural condition
    in the pre-R1 baseline DB. We compute it as `n_discoveries=0` here
    because gene_retry is empty in the restored baseline.
    """
    r1 = r1_trigger_set(db_path)
    r2 = r2_trigger_set(db_path)
    g2p_corpora: dict[str, set[str]] = {}
    for p in G2P_DIR.glob("*.json"):
        try:
            g2p_corpora[p.stem] = set(json.loads(p.read_text()))
        except Exception:
            continue
    title_corpora = title_corpus_pmids(db_path)
    r3 = r3_trigger_from_corpora(title_corpora, g2p_corpora)

    rules: dict[str, str] = {}
    for g in sorted(r1 | r2 | r3):
        if has_round2(g, db_path=db_path):
            continue
        labels = []
        if g in r1:
            labels.append("R1")
        if g in r2:
            labels.append("R2")
        if g in r3:
            labels.append("R3")
        rules[g] = ",".join(labels)
    log.info(
        "Pool: R1=%d, R2=%d, R3=%d, R1∪R2∪R3=%d, already_R2_retried=%d, FINAL=%d",
        len(r1),
        len(r2),
        len(r3),
        len(r1 | r2 | r3),
        sum(1 for g in (r1 | r2 | r3) if has_round2(g, db_path=db_path)),
        len(rules),
    )
    return sorted(rules), rules


# ---------------------------------------------------------------------------
# Augmented prefetch (title ∪ g2p)
# ---------------------------------------------------------------------------


def _load_v1_prep(gene: str) -> dict | None:
    p = PREP_V1_DIR / f"{gene}.json"
    if not p.exists() or p.stat().st_size == 0:
        return None
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def _augment_one_gene(gene: str) -> dict | None:
    """Build the augmented corpus prep for one gene.

    1. Load the original v1 prep (title-search corpus + abstracts).
    2. Resolve Entrez ID and fetch its gene2pubmed PMID set.
    3. Fetch abstracts for the *new* PMIDs (those not in v1).
    4. Merge, rank, format, and write a per-gene prep JSON to PREP_DIR.
    """
    record = get_record(gene)
    if record is None:
        log.warning("  %s: no DB record, skipping", gene)
        return None

    v1_papers: list[dict] = []
    v1_pmids: set[str] = set()
    v1_meta = record.corpus_meta or []
    v1_lookup = {str(m.get("pmid")): m for m in v1_meta if m.get("pmid")}
    v1_pmids = set(v1_lookup.keys())

    v1_prep = _load_v1_prep(gene)
    if v1_prep and v1_prep.get("corpus_meta"):
        for p in v1_prep["corpus_meta"]:
            pmid = str(p.get("pmid") or "")
            if pmid:
                v1_papers.append(p)

    # Prefer cached gene2pubmed PMIDs (already fetched genome-wide for the
    # Haiku audit). Falls back to NCBI esearch+elink if no cache exists.
    cache_path = G2P_DIR / f"{gene}.json"
    eid: str | None = None
    g2p_pmids: list[str] = []
    if cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            g2p_pmids = list(json.loads(cache_path.read_text()))
            eid = "cached"
        except Exception:
            g2p_pmids = []
    if not g2p_pmids:
        eid = lookup_entrez_id(gene)
        if eid:
            g2p_pmids = search_gene2pubmed(eid)
    new_pmids = [p for p in g2p_pmids if p and p not in v1_pmids]
    new_papers: list[dict] = fetch_abstracts(new_pmids) if new_pmids else []
    if new_papers:
        new_pmids_clean = [p["pmid"] for p in new_papers if p.get("pmid")]
        counts = fetch_citation_counts(new_pmids_clean) if new_pmids_clean else {}
        for p in new_papers:
            p["citation_count"] = counts.get(p.get("pmid", ""), 0)
            p["is_preprint"] = False
            p["source_track"] = "gene2pubmed"
        # Cap g2p additions to keep batch payloads under the 256MB limit.
        new_papers.sort(key=lambda p: -p.get("citation_count", 0))
        new_papers = new_papers[:G2P_NEW_PAPERS_CAP]

    # Reload v1 paper abstracts from disk if present so format_corpus has them.
    # (record.corpus_meta does not store abstracts; v1 prep cache does.)
    if v1_prep and "corpus" in v1_prep:
        v1_corpus_text = v1_prep["corpus"]
    else:
        v1_corpus_text = ""

    # Build merged corpus_meta (v1 + new g2p) with source_track tags
    v1_meta_tagged = []
    for m in v1_meta:
        tagged = dict(m)
        tagged.setdefault("source_track", "pubmed_title")
        v1_meta_tagged.append(tagged)
    new_meta = [
        {
            "pmid": p.get("pmid", ""),
            "id": p.get("id", ""),
            "title": p.get("title", ""),
            "date": str(p.get("date", ""))[:10],
            "source": p.get("source", ""),
            "url": p.get("url", ""),
            "citation_count": p.get("citation_count", 0),
            "is_preprint": p.get("is_preprint", False),
            "source_track": "gene2pubmed",
        }
        for p in new_papers
    ]
    merged_meta = v1_meta_tagged + new_meta

    # Format the augmented corpus: v1 corpus block (already formatted with
    # abstracts) followed by a "ADDITIONAL gene2pubmed papers" block for new
    # papers. If v1 corpus is missing, fall back to formatting both from meta.
    if v1_corpus_text and new_papers:
        new_papers_ranked = rank_papers(list(new_papers), gene)
        new_corpus_text = format_corpus(new_papers_ranked, gene)
        # Replace the header from the new block so the augmented section is
        # explicitly labeled.
        new_corpus_text = new_corpus_text.replace(
            f"RETRIEVED PAPERS FOR {gene}:",
            f"ADDITIONAL gene2pubmed-CURATED PAPERS FOR {gene}:",
            1,
        )
        corpus = v1_corpus_text + "\n" + new_corpus_text
    elif v1_corpus_text:
        corpus = v1_corpus_text
    else:
        # No v1 cache — format whatever metadata we have (no abstracts, but
        # better than nothing).
        all_papers = v1_meta_tagged + new_meta
        corpus = format_corpus(all_papers, gene)

    return {
        "gene": gene,
        "entrez_id": eid,
        "corpus": corpus,
        "corpus_meta": merged_meta,
        "v1_size": len(v1_meta_tagged),
        "v2_added": len(new_meta),
        "n_papers": len(merged_meta),
        "n_pmids": sum(1 for m in merged_meta if m.get("pmid")),
        "uniprot_full_name": (record.prefetch_data or {}).get("uniprot", {}).get("full_name", ""),
    }


def augment_all(genes: list[str], max_workers: int = 4) -> dict[str, Path]:
    PREP_DIR.mkdir(parents=True, exist_ok=True)
    out: dict[str, Path] = {}
    todo: list[str] = []
    for g in genes:
        p = PREP_DIR / f"{g}.json"
        if p.exists() and p.stat().st_size > 0:
            out[g] = p
        else:
            todo.append(g)
    if out:
        log.info("Reusing %d augmented preps from %s", len(out), PREP_DIR)
    if not todo:
        return out

    log.info("Augmenting %d genes (workers=%d)", len(todo), max_workers)
    n_done = 0
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {ex.submit(_augment_one_gene, g): g for g in todo}
        for fut in as_completed(futs):
            gene = futs[fut]
            n_done += 1
            try:
                prep = fut.result()
            except Exception as e:
                log.error("  [%d/%d] %s: augmentation failed — %s", n_done, len(todo), gene, e)
                continue
            if prep is None:
                continue
            p = PREP_DIR / f"{gene}.json"
            p.write_text(json.dumps(prep))
            out[gene] = p
            log.info(
                "  [%d/%d] %s: v1=%d  +g2p=%d  total=%d",
                n_done,
                len(todo),
                gene,
                prep["v1_size"],
                prep["v2_added"],
                prep["n_papers"],
            )
    log.info("Augmentation complete: %d/%d", len(out), len(genes))
    return out


# ---------------------------------------------------------------------------
# Stage 1 / Stage 2 batch with round-2 prompts
# ---------------------------------------------------------------------------


def _client(api_key: str | None = None) -> anthropic.Anthropic:
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    if not key:
        raise RuntimeError("ANTHROPIC_API_KEY missing")
    return anthropic.Anthropic(api_key=key)


def _stage1_request(gene: str, prep: dict) -> Request:
    system = STAGE1_PROMPT_ROUND2.replace("{GENE_PLACEHOLDER}", gene)
    user = (
        f"Gene: {gene}\n\n"
        f"{prep['corpus']}\n\n"
        f"Apply the ROUND-2 GUARD: classify each paper as KEEP or EXCLUDE, "
        f"then extract discoveries only from KEPT papers. Return JSON only."
    )
    return Request(
        custom_id=gene,
        params=MessageCreateParamsNonStreaming(
            model=STAGE1_MODEL,
            max_tokens=STAGE1_MAX_TOKENS,
            system=system,
            messages=[{"role": "user", "content": user}],
        ),
    )


def submit_round2_stage1_chunks(prep_paths: dict[str, Path]) -> list[str]:
    """Submit Stage 1 in chunks to stay under Anthropic's 256MB batch limit.

    Returns list of batch IDs.
    """
    client = _client()
    skipped = []
    requests_list: list[Request] = []
    for gene, path in sorted(prep_paths.items()):
        if not _CUSTOM_ID_RE.match(gene):
            skipped.append(gene)
            continue
        prep = json.loads(path.read_text())
        requests_list.append(_stage1_request(gene, prep))
    if skipped:
        log.warning("Skipped %d genes with invalid custom_id: %s", len(skipped), skipped)

    batch_ids: list[str] = []
    for i in range(0, len(requests_list), STAGE1_CHUNK_SIZE):
        chunk = requests_list[i : i + STAGE1_CHUNK_SIZE]
        log.info("Submitting Stage 1 chunk %d (%d genes)", i // STAGE1_CHUNK_SIZE + 1, len(chunk))
        batch = client.messages.batches.create(requests=chunk)
        batch_ids.append(batch.id)
        log.info("  → batch %s", batch.id)
    return batch_ids


def _stage2_request(gene: str, timeline: Timeline, prep: dict) -> Request:
    full_name = prep.get("uniprot_full_name", "") or "<no UniProt full_name>"
    system = STAGE2_PROMPT_ROUND2.replace("{GENE_PLACEHOLDER}", gene)
    timeline_json = format_timeline_for_synthesis(timeline)
    user = (
        f"Gene: {gene}\n"
        f"Canonical UniProt name (identity anchor): {full_name}\n\n"
        f"DISCOVERY TIMELINE (each discovery has an 'idx' — use these for "
        f"mechanism_profile.supporting_discovery_ids):\n{timeline_json}\n\n"
        f"Produce mechanistic_narrative, teleology, and mechanism_profile. If the timeline "
        f"does not match the canonical {gene} protein, output the refusal block "
        f"per the ROUND-2 IDENTITY ANCHOR. Return JSON only."
    )
    return Request(
        custom_id=gene,
        params=MessageCreateParamsNonStreaming(
            model=STAGE2_MODEL,
            max_tokens=STAGE2_MAX_TOKENS,
            system=system,
            messages=[{"role": "user", "content": user}],
        ),
    )


def submit_round2_stage2_chunks(
    stage1_results: dict[str, tuple[Timeline, str, dict]],
    prep_paths: dict[str, Path],
) -> list[str]:
    """Submit Stage 2 in chunks. Returns list of batch IDs."""
    client = _client()
    requests_list: list[Request] = []
    for gene, (timeline, _raw, _usage) in sorted(stage1_results.items()):
        if len(timeline.discoveries) == 0:
            continue
        if gene not in prep_paths:
            continue
        prep = json.loads(prep_paths[gene].read_text())
        requests_list.append(_stage2_request(gene, timeline, prep))

    batch_ids: list[str] = []
    for i in range(0, len(requests_list), STAGE2_CHUNK_SIZE):
        chunk = requests_list[i : i + STAGE2_CHUNK_SIZE]
        log.info("Submitting Stage 2 chunk %d (%d genes)", i // STAGE2_CHUNK_SIZE + 1, len(chunk))
        batch = client.messages.batches.create(requests=chunk)
        batch_ids.append(batch.id)
        log.info("  → batch %s", batch.id)
    return batch_ids


def poll(batch_id: str, poll_interval: int = 60) -> None:
    client = _client()
    while True:
        b = client.messages.batches.retrieve(batch_id)
        c = b.request_counts
        log.info(
            "  Batch %s: %s | proc=%d ok=%d err=%d",
            batch_id,
            b.processing_status,
            c.processing,
            c.succeeded,
            c.errored,
        )
        if b.processing_status == "ended":
            return
        time.sleep(poll_interval)


def collect_stage1(batch_id: str) -> dict[str, tuple[Timeline, str, dict]]:
    client = _client()
    out: dict[str, tuple[Timeline, str, dict]] = {}
    for item in client.messages.batches.results(batch_id):
        gene = item.custom_id
        if item.result.type != "succeeded":
            log.warning("Stage 1 failed for %s: %s", gene, item.result.type)
            continue
        msg = item.result.message
        raw = "".join(b.text for b in msg.content if hasattr(b, "text"))
        timeline = _parse_timeline(raw, gene)
        usage = {
            "model": STAGE1_MODEL,
            "input_tokens": msg.usage.input_tokens,
            "output_tokens": msg.usage.output_tokens,
            "usd": _compute_cost(STAGE1_MODEL, msg.usage.input_tokens, msg.usage.output_tokens),
        }
        out[gene] = (timeline, raw, usage)
    total = sum(u["usd"] for _, _, u in out.values())
    log.info("Stage 1 collected: %d genes, $%.4f", len(out), total)
    return out


def collect_stage2(
    batch_id: str,
    stage1_results: dict[str, tuple[Timeline, str, dict]],
) -> dict[str, tuple[Narrative, str, dict]]:
    client = _client()
    out: dict[str, tuple[Narrative, str, dict]] = {}
    for item in client.messages.batches.results(batch_id):
        gene = item.custom_id
        if item.result.type != "succeeded":
            log.warning("Stage 2 failed for %s: %s", gene, item.result.type)
            continue
        msg = item.result.message
        raw = "".join(b.text for b in msg.content if hasattr(b, "text"))
        timeline = stage1_results.get(gene, (None,))[0]
        narrative = _parse_narrative(raw, gene, timeline=timeline)
        usage = {
            "model": STAGE2_MODEL,
            "input_tokens": msg.usage.input_tokens,
            "output_tokens": msg.usage.output_tokens,
            "usd": _compute_cost(STAGE2_MODEL, msg.usage.input_tokens, msg.usage.output_tokens),
        }
        out[gene] = (narrative, raw, usage)
    total = sum(u["usd"] for _, _, u in out.values())
    log.info("Stage 2 collected: %d genes, $%.4f", len(out), total)
    return out


# ---------------------------------------------------------------------------
# Persistence
# ---------------------------------------------------------------------------


def persist(
    prep_paths: dict[str, Path],
    rules: dict[str, str],
    stage1_results: dict[str, tuple[Timeline, str, dict]],
    stage2_results: dict[str, tuple[Narrative, str, dict]],
    db_path: Path = DB_PATH,
) -> dict:
    triggered_at = datetime.now().isoformat(timespec="seconds")
    summary = {"n_processed": 0, "n_recovered": 0, "n_refused": 0, "total_usd": 0.0}

    for gene, p in sorted(prep_paths.items()):
        prep = json.loads(p.read_text())
        v1_size = prep.get("v1_size", 0)
        v2_added = prep.get("v2_added", 0)
        v2_size = prep.get("n_papers", 0)
        s1 = stage1_results.get(gene)
        s2 = stage2_results.get(gene)
        cost_usd = 0.0
        n_disc_v2 = 0
        stage1_raw_v2 = ""
        stage2_raw_v2 = ""
        note = ""
        record = get_record(gene)

        if s1 is None:
            note = "stage1_missing"
        else:
            timeline_v2, raw1, s1_usage = s1
            n_disc_v2 = len(timeline_v2.discoveries)
            stage1_raw_v2 = raw1
            cost_usd += s1_usage.get("usd", 0.0)

        if record is not None and s1 is not None:
            cost = dict(record.cost or {})
            cost["round2_stage1"] = s1_usage
            cost["round2_rules_fired"] = rules.get(gene, "")

            if n_disc_v2 > 0 and s2 is not None:
                narrative_v2, raw2, s2_usage = s2
                stage2_raw_v2 = raw2
                cost_usd = round(cost_usd + s2_usage.get("usd", 0.0), 6)
                cost["round2_stage2"] = s2_usage
                cost["total_usd"] = round(cost.get("total_usd", 0.0) + cost_usd, 6)

                updated = GeneRecord(
                    gene=gene,
                    timeline=timeline_v2,
                    narrative=narrative_v2,
                    prefetch_data=record.prefetch_data,
                    corpus_meta=prep["corpus_meta"],
                    cost=cost,
                    run_date=record.run_date,
                    stage1_raw=record.stage1_raw
                    + "\n\n--- ROUND 2 (R2/R3, augmented corpus) ---\n\n"
                    + raw1,
                    stage2_raw=record.stage2_raw
                    + "\n\n--- ROUND 2 (R2/R3, augmented corpus) ---\n\n"
                    + raw2,
                )
                upsert_record(updated, db_path=db_path)
                summary["n_recovered"] += 1
                note = "recovered"
            else:
                # Round 2 returned 0 discoveries. Overwrite the (likely
                # hallucinated) v1 narrative with a refusal — the correct
                # empty narrative is strictly better than a confidently-wrong
                # one. We carry Stage 1's current_model so the viewer shows
                # the explanation.
                cost["total_usd"] = round(cost.get("total_usd", 0.0) + cost_usd, 6)
                refusal_text = (
                    timeline_v2.current_model
                    if timeline_v2 and getattr(timeline_v2, "current_model", "")
                    else (
                        f"No mechanistic findings about {gene} in available literature "
                        f"after Round 2 augmented-corpus re-annotation; original v1 "
                        f"narrative was flagged by structural QC ({rules.get(gene, '')})."
                    )
                )
                empty_narrative = Narrative(mechanistic_narrative=refusal_text, teleology=[])
                updated = GeneRecord(
                    gene=gene,
                    timeline=Timeline(discoveries=[], current_model=refusal_text),
                    narrative=empty_narrative,
                    prefetch_data=record.prefetch_data,
                    corpus_meta=prep["corpus_meta"],
                    cost=cost,
                    run_date=record.run_date,
                    stage1_raw=record.stage1_raw
                    + "\n\n--- ROUND 2 (R2/R3, augmented corpus) ---\n\n"
                    + raw1,
                    stage2_raw=record.stage2_raw
                    + "\n\n--- ROUND 2 (refusal — no on-target evidence) ---\n",
                )
                upsert_record(updated, db_path=db_path)
                summary["n_refused"] += 1
                note = "round2_zero_discoveries_overwritten"

        upsert_round2(
            gene=gene,
            triggered_at=triggered_at,
            rules_fired=rules.get(gene, ""),
            corpus_v1_size=v1_size,
            corpus_v2_size=v2_size,
            corpus_v2_new=v2_added,
            n_disc_v1=record.timeline.discoveries.__len__() if record else 0,
            n_disc_v2=n_disc_v2,
            stage1_raw_v2=stage1_raw_v2,
            stage2_raw_v2=stage2_raw_v2,
            cost_usd=cost_usd,
            note=note,
            db_path=db_path,
        )
        summary["n_processed"] += 1
        summary["total_usd"] = round(summary["total_usd"] + cost_usd, 6)

    return summary


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--limit", type=int, default=None, help="Cap genes processed (for smoke testing)."
    )
    ap.add_argument(
        "--genes", nargs="+", default=None, help="Explicit gene list, overrides selection."
    )
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument(
        "--prep-only", action="store_true", help="Run augmentation only; do not submit batches."
    )
    ap.add_argument(
        "--stage1-batch-id", default=None, help="Reuse an existing Stage 1 batch (skip submit)."
    )
    ap.add_argument(
        "--stage2-batch-id", default=None, help="Reuse an existing Stage 2 batch (skip submit)."
    )
    ap.add_argument("--poll-interval", type=int, default=60)
    ap.add_argument("--db", type=Path, default=DB_PATH)
    args = ap.parse_args()

    init_db(args.db)

    if args.genes:
        all_genes = [g.upper() for g in args.genes]
        genes = []
        rules = {}
        r2 = r2_trigger_set(args.db)
        g2p_corpora = {p.stem: set(json.loads(p.read_text())) for p in G2P_DIR.glob("*.json")}
        title_corpora = title_corpus_pmids(args.db)
        r3 = r3_trigger_from_corpora(title_corpora, g2p_corpora)
        for g in all_genes:
            if has_round2(g, db_path=args.db):
                continue
            if has_retry(g, db_path=args.db):
                continue
            labels = []
            if g in r2:
                labels.append("R2")
            if g in r3:
                labels.append("R3")
            if not labels:
                labels.append("manual")
            genes.append(g)
            rules[g] = ",".join(labels)
        log.info("Manual gene list: %d genes", len(genes))
    else:
        genes, rules = select_pool(args.db)

    if args.limit:
        genes = genes[: args.limit]
        rules = {g: rules[g] for g in genes}

    if not genes:
        log.info("Empty pool; nothing to do.")
        return

    log.info("Round 2 pool: %d genes", len(genes))

    # Augment
    prep_paths = augment_all(genes, max_workers=args.workers)
    if args.prep_only:
        log.info("--prep-only set; stopping.")
        return

    # Stage 1 — chunked
    if args.stage1_batch_id:
        s1_batch_ids = args.stage1_batch_id.split(",")
        log.info("Reusing Stage 1 batches: %s", s1_batch_ids)
    else:
        s1_batch_ids = submit_round2_stage1_chunks(prep_paths)
        log.info(
            "Stage 1 submitted across %d batches: %s", len(s1_batch_ids), ",".join(s1_batch_ids)
        )
    s1: dict = {}
    for bid in s1_batch_ids:
        poll(bid, poll_interval=args.poll_interval)
        s1.update(collect_stage1(bid))
    log.info("Stage 1 total: %d genes", len(s1))

    # Stage 2 — chunked
    s1_for_s2 = {g: r for g, r in s1.items() if len(r[0].discoveries) > 0}
    if s1_for_s2:
        if args.stage2_batch_id:
            s2_batch_ids = args.stage2_batch_id.split(",")
            log.info("Reusing Stage 2 batches: %s", s2_batch_ids)
        else:
            s2_batch_ids = submit_round2_stage2_chunks(s1_for_s2, prep_paths)
            log.info(
                "Stage 2 submitted across %d batches: %s", len(s2_batch_ids), ",".join(s2_batch_ids)
            )
        s2: dict = {}
        for bid in s2_batch_ids:
            poll(bid, poll_interval=args.poll_interval)
            s2.update(collect_stage2(bid, s1_for_s2))
        log.info("Stage 2 total: %d genes", len(s2))
    else:
        log.info("No Stage 1 results with discoveries; skipping Stage 2.")
        s2 = {}

    summary = persist(prep_paths, rules, s1, s2, db_path=args.db)
    log.info("Round 2 complete:\n%s", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
