"""Generate ablation variants of the annotation pipeline on a fixed gene cohort.

A *variant* is defined by which model runs each stage, and whether the two-stage
structure is used at all. Everything else is held fixed: the SAME cached corpus
(results/.prep) feeds every variant, so differences are attributable to the
model/architecture, not retrieval. Each variant is written to its OWN small
SQLite DB (results/ablation/{name}.db) — the 2GB production DB is untouched, and
the judges (run_faithfulness_eval.py / run_pairwise_eval.py) point at a variant
DB via --db.

Variants:
  SO  Sonnet -> Opus    (production baseline)
  SS  Sonnet -> Sonnet
  OO  Opus   -> Opus
  OS  Opus   -> Sonnet
  direct_opus / direct_sonnet  — skip Stage 1; one call reads the corpus and
      emits the narrative directly (tests whether the extraction stage helps).

    python scripts/run_ablation.py --variants SO SS OO OS --limit 100
    python scripts/run_ablation.py --variants direct_opus --limit 100
"""

from __future__ import annotations

import argparse
import os
import random
import sqlite3
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import anthropic

from affinage.annotate import mine_timeline
from affinage.db import init_db, upsert_record
from affinage.eval_faithfulness import load_corpus
from affinage.schemas import GeneRecord, Narrative, Timeline
from affinage.synthesize import _parse_narrative, synthesize_narrative

SONNET = "claude-sonnet-4-6"
OPUS = "claude-opus-4-8"


@dataclass
class Variant:
    name: str
    stage1_model: str | None  # None -> skip extraction (direct corpus -> narrative)
    stage2_model: str


VARIANTS: dict[str, Variant] = {
    "SO": Variant("SO", SONNET, OPUS),
    "SS": Variant("SS", SONNET, SONNET),
    "OO": Variant("OO", OPUS, OPUS),
    "OS": Variant("OS", OPUS, SONNET),
    "direct_opus": Variant("direct_opus", None, OPUS),
    "direct_sonnet": Variant("direct_sonnet", None, SONNET),
}

# Direct (no-Stage-1) system prompt: the extraction filter folded into the
# synthesis task so the model goes corpus -> narrative in one call. Deliberately
# reuses the same evidence bar and output contract as the two-stage path so the
# comparison is fair.
_DIRECT_SYSTEM = """\
You are a molecular biology reviewer. You receive a corpus of paper abstracts for
a gene and must produce its mechanistic annotation in ONE step.

Use ONLY direct experimental evidence (substrate/partner/complex identification,
enzymatic/catalytic mechanism, structure, epistasis, PTMs with writer/eraser,
direct localization with functional consequence, loss-of-function with a defined
phenotype). EXCLUDE expression/survival/biomarker correlations, GWAS/eQTL, pure
phenotype with no mechanism, pan-gene catalog papers, and non-protein locus
products. Never promote a rejected hypothesis or a negative result to a fact.

Then synthesize directly into the SAME JSON object the two-stage pipeline emits:
{"mechanistic_narrative": str, "teleology": [...], "mechanism_profile": {...}}
Tone: authoritative, declarative. Cite PMIDs inline as [PMID:NNN]. Keep the
narrative to ~1000 characters. If the corpus contains no on-target mechanistic
evidence, set mechanistic_narrative to "Insufficient on-target evidence to
synthesize a narrative." and leave teleology/mechanism_profile empty."""


def _direct_annotate(gene: str, corpus: str, model: str, api_key: str) -> tuple[Narrative, str]:
    """One-call corpus -> narrative (skip Stage 1). Returns (narrative, raw)."""
    client = anthropic.Anthropic(api_key=api_key)
    resp = client.messages.create(
        model=model,
        max_tokens=8000,
        system=_DIRECT_SYSTEM,
        messages=[{"role": "user", "content": f"Gene: {gene}\n\n{corpus}\n\nReturn JSON only."}],
    )
    raw = "".join(b.text for b in resp.content if hasattr(b, "text"))
    return _parse_narrative(raw, gene), raw


def build_cohort(db_path: Path, n: int, seed: int) -> list[str]:
    """n genes stratified by corpus size (sparse/moderate/rich), each with a
    cached corpus so no re-fetch is needed."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    sizes = dict(
        con.execute("SELECT gene, COUNT(*) FROM gene_corpus_paper GROUP BY gene").fetchall()
    )
    con.close()
    have_corpus = [g for g in sizes if (Path("results/.prep") / f"{g}.json").exists()]
    bins = {"sparse": [], "moderate": [], "rich": []}
    for g in have_corpus:
        s = sizes[g]
        bins["sparse" if s < 5 else "moderate" if s <= 20 else "rich"].append(g)
    random.seed(seed)
    per = max(1, n // 3)
    cohort: list[str] = []
    for genes in bins.values():
        cohort += random.sample(genes, min(per, len(genes)))
    return cohort[:n]


def run_variant(variant: Variant, cohort: list[str], out_dir: Path, workers: int) -> dict:
    api_key = os.environ.get("ANTHROPIC_API_KEY", "")
    out_db = out_dir / f"{variant.name}.db"
    init_db(out_db)

    def _one(gene: str) -> tuple[str, bool]:
        corpus = load_corpus(gene)
        if not corpus:
            return gene, False
        prep_path = Path("results/.prep") / f"{gene}.json"
        aliases: list[str] = []
        if prep_path.exists():
            import json as _json_ablation
            _prep = _json_ablation.loads(prep_path.read_text())
            hgnc = _prep.get("prefetch_data", {}).get("hgnc", {})
            aliases = hgnc.get("alias_symbol", []) + hgnc.get("prev_symbol", [])
        if variant.stage1_model is None:
            narrative, s2_raw = _direct_annotate(gene, corpus, variant.stage2_model, api_key)
            timeline = Timeline(discoveries=[], current_model="(direct: Stage 1 skipped)")
            s1_raw = ""
        else:
            timeline, _c1, s1_raw = mine_timeline(
                gene, corpus, model=variant.stage1_model, aliases=aliases or None
            )
            narrative, _c2, s2_raw = synthesize_narrative(
                gene, timeline, model=variant.stage2_model
            )
        rec = GeneRecord(
            gene=gene,
            timeline=timeline,
            narrative=narrative,
            corpus_meta=[],
            cost={"variant": variant.name},
            run_date=datetime.now(timezone.utc).isoformat(),
            stage1_raw=s1_raw,
            stage2_raw=s2_raw,
        )
        upsert_record(rec, out_db)
        return gene, True

    ok = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(_one, g) for g in cohort]):
            gene, done = fut.result()
            ok += int(done)
    return {"variant": variant.name, "db": str(out_db), "ok": ok,
            "n": len(cohort), "seconds": round(time.time() - t0)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", nargs="+", default=["SO", "SS", "OO", "OS"],
                    choices=list(VARIANTS))
    ap.add_argument("--limit", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--db", type=Path, default=Path("results/affinage.db"))
    ap.add_argument("--out-dir", type=Path, default=Path("results/ablation"))
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    cohort = build_cohort(args.db, args.limit, args.seed)
    # Persist the cohort so every variant (and the judges) use the identical set.
    (args.out_dir / "cohort.txt").write_text("\n".join(cohort) + "\n")
    print(f"cohort: {len(cohort)} genes (stratified by corpus size) -> {args.out_dir}/cohort.txt")

    for vname in args.variants:
        print(f"\n=== variant {vname} ({VARIANTS[vname]}) ===")
        report = run_variant(VARIANTS[vname], cohort, args.out_dir, args.workers)
        print(report)


if __name__ == "__main__":
    main()
