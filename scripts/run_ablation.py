"""Model-sweep ablation of the annotation pipeline on a fixed gene cohort.

A *variant* is defined by which model runs each stage (and whether the two-stage
structure is used at all). Everything else is held fixed: the SAME cached corpus
(results/.prep) and the SAME cohort feed every variant, so differences are
attributable to the model/architecture, not retrieval. Each variant is written to
its own SQLite DB (results/ablation/{name}.db); the judges
(run_faithfulness_eval.py / run_pairwise_eval.py) point at a variant DB via --db.

Variants are named `<stage1>_<stage2>` by model short-code (e.g. `s46_o48` is the
canonical Sonnet 4.6 -> Opus 4.8), or `direct_<stage2>` for the no-Stage-1 path.

The two-stage path uses the production `mine_timeline` + `synthesize_narrative`
(so every variant inherits index-citation, the V2 synthesis contract, the
zero-discovery retry, and full cost/stop_reason tracking). The `direct_*` path
skips Stage 1 by construction, so it has no discovery timeline and therefore
cannot use index-citation — it cites raw PMIDs and is R7-checked like any other
narrative (that is the point of the architecture ablation).

  # comprehensive one-factor sweep (Stage-2 generation curve + Stage-1 extractor)
  python scripts/run_ablation.py --sweep --limit 100

  # explicit variants by code
  python scripts/run_ablation.py --variants s46_o48 o48_o48 direct_o48 --limit 100

  # custom cross-product
  python scripts/run_ablation.py --stage1 s45 s46 --stage2 o47 o48 --limit 100
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import anthropic

from affinage.annotate import PRICING, mine_timeline
from affinage.batch import PREP_DIR
from affinage.db import init_db, upsert_record
from affinage.eval_faithfulness import load_corpus
from affinage.schemas import GeneRecord, Narrative, Timeline
from affinage.synthesize import _parse_narrative, synthesize_narrative

logger = logging.getLogger(__name__)

# Model short-code -> full API id. Every id must have a PRICING entry (annotate.py)
# so per-variant cost reporting works.
MODELS: dict[str, str] = {
    "s45": "claude-sonnet-4-5",
    "s46": "claude-sonnet-4-6",
    "h45": "claude-haiku-4-5-20251001",
    "o45": "claude-opus-4-5",
    "o46": "claude-opus-4-6",
    "o47": "claude-opus-4-7",
    "o48": "claude-opus-4-8",
}


@dataclass
class Variant:
    name: str
    stage1_model: str | None  # None -> direct (skip Stage 1)
    stage2_model: str


def make_variant(stage1_code: str | None, stage2_code: str) -> Variant:
    """Build a Variant from short codes. stage1_code in (None, 'direct') -> direct path."""
    s2 = MODELS[stage2_code]
    if stage1_code in (None, "direct"):
        return Variant(f"direct_{stage2_code}", None, s2)
    return Variant(f"{stage1_code}_{stage2_code}", MODELS[stage1_code], s2)


def build_sweep(
    stage1_fixed: str = "s46",
    stage2_fixed: str = "o48",
    stage2_pool: tuple[str, ...] = ("o45", "o46", "o47", "o48", "s46", "h45"),
    stage1_pool: tuple[str, ...] = ("s45", "s46", "h45", "o48"),
    include_direct: bool = True,
) -> dict[str, Variant]:
    """Comprehensive ONE-FACTOR sweep (not a full cross-product):
      - Stage-2 sweep: vary the synthesis model, Stage 1 fixed at `stage1_fixed`
        (the Opus-generation quality curve + Sonnet/Haiku synthesizers);
      - Stage-1 sweep: vary the extraction model, Stage 2 fixed at `stage2_fixed`;
      - direct variants (no Stage 1) at the two fixed models.
    The canonical `stage1_fixed`_`stage2_fixed` sits at the intersection and is
    emitted once (dict dedupes by name)."""
    variants: dict[str, Variant] = {}
    for s2 in stage2_pool:
        v = make_variant(stage1_fixed, s2)
        variants[v.name] = v
    for s1 in stage1_pool:
        v = make_variant(s1, stage2_fixed)
        variants[v.name] = v
    # Complete the classic model-pairing square (SO/SS/OO already covered above):
    # add OS = stage2_fixed-model as extractor, stage1_fixed-model as synthesizer.
    os_v = make_variant(stage2_fixed, stage1_fixed)
    variants[os_v.name] = os_v
    if include_direct:
        for s2 in dict.fromkeys((stage2_fixed, stage1_fixed)):
            v = make_variant("direct", s2)
            variants[v.name] = v
    return variants


# Direct (no-Stage-1) system prompt: the extraction filter folded into the synthesis
# task so the model goes corpus -> narrative in one call. Mirrors the two-stage
# evidence bar and the V2 compressed-overview contract; no length cap. Direct has no
# timeline, so it cites raw PMIDs (and is R7-checked) — the cost of skipping Stage 1.
_DIRECT_SYSTEM = """\
You are a molecular biology reviewer. You receive a corpus of paper abstracts for a
gene and must produce its mechanistic annotation in ONE step. Synthesize using sound
biological reasoning, but every gene-specific factual claim and every citation must
come from the corpus — never introduce a fact or PMID the corpus does not contain.

Use ONLY direct experimental evidence (substrate/partner/complex identification,
enzymatic/catalytic mechanism, structure, epistasis, PTMs with writer/eraser, direct
localization with functional consequence, loss-of-function with a defined phenotype).
EXCLUDE expression/survival/biomarker correlations, GWAS/eQTL, pure phenotype with no
mechanism, pan-gene catalog papers, and non-protein locus products. Never promote a
rejected hypothesis or a negative result to a fact.

The narrative is the COMPRESSED overview: distill the corpus into a few thematic
claims about what the gene does and how. Cite supporting PMIDs inline as [PMID:NNN].
If the corpus contains no on-target mechanistic evidence, set mechanistic_narrative to
"Insufficient on-target evidence to synthesize a narrative." and leave teleology /
mechanism_profile empty.

Return the SAME JSON object the two-stage pipeline emits:
{"mechanistic_narrative": str, "teleology": [...], "mechanism_profile": {...}}"""


def _usd(cost: dict) -> float:
    """Sum every '*_usd' value in a stage cost dict (key prefix is a stage-role label,
    not necessarily the model name, but the dollar amount is computed from PRICING)."""
    return sum(v for k, v in cost.items() if k.endswith("_usd") and isinstance(v, (int, float)))


def _direct_annotate(
    gene: str, corpus: str, model: str, api_key: str
) -> tuple[Narrative, dict, str]:
    """One-call corpus -> narrative (skip Stage 1). Returns (narrative, cost, raw)."""
    client = anthropic.Anthropic(api_key=api_key)
    resp = client.messages.create(
        model=model,
        max_tokens=16000,
        system=_DIRECT_SYSTEM,
        messages=[{"role": "user", "content": f"Gene: {gene}\n\n{corpus}\n\nReturn JSON only."}],
    )
    raw = "".join(b.text for b in resp.content if hasattr(b, "text"))
    price = PRICING.get(model, {"input": 0.0, "output": 0.0})
    cost = {
        "direct_model": model,
        "direct_usd": round(
            (resp.usage.input_tokens * price["input"] + resp.usage.output_tokens * price["output"])
            / 1_000_000,
            6,
        ),
        "stage2_stop_reason": resp.stop_reason,
    }
    return _parse_narrative(raw, gene), cost, raw  # timeline=None -> raw PMIDs, no index resolve


def load_cohort(out_dir: Path, db_path: Path, n: int, seed: int) -> list[str]:
    """Use the canonical cohort (results/cohort/cohort.txt) so the ablation matches the
    100-gene production run exactly; fall back to a fresh stratified sample if absent."""
    canonical = Path("results/cohort/cohort.txt")
    if canonical.exists():
        genes = [g.strip() for g in canonical.read_text().splitlines() if g.strip()]
        return genes[:n] if n else genes
    return _build_stratified_cohort(db_path, n, seed)


def _build_stratified_cohort(db_path: Path, n: int, seed: int) -> list[str]:
    import random
    import sqlite3

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    sizes = dict(
        con.execute("SELECT gene, COUNT(*) FROM gene_corpus_paper GROUP BY gene").fetchall()
    )
    con.close()
    have = [g for g in sizes if (PREP_DIR / f"{g}.json").exists()]
    bins: dict[str, list[str]] = {"sparse": [], "moderate": [], "rich": []}
    for g in have:
        s = sizes[g]
        bins["sparse" if s < 5 else "moderate" if s <= 20 else "rich"].append(g)
    random.seed(seed)
    per = max(1, n // 3)
    cohort: list[str] = []
    for genes in bins.values():
        cohort += random.sample(genes, min(per, len(genes)))
    return cohort[:n]


@lru_cache(maxsize=1)
def _alias_owners_cached() -> dict:
    from affinage.corpus_filter import load_alias_owners

    return load_alias_owners()


def _aliases_for(gene: str) -> list[str]:
    """Gene's HGNC aliases for the prompt, with ambiguous (shared-with-another-gene)
    aliases removed so the model is never told a wrong-gene token is the same gene."""
    from affinage.alias_filter import unambiguous_aliases

    prep_path = PREP_DIR / f"{gene}.json"
    if not prep_path.exists():
        return []
    hgnc = json.loads(prep_path.read_text()).get("prefetch_data", {}).get("hgnc", {})
    raw = hgnc.get("alias_symbol", []) + hgnc.get("prev_symbol", [])
    return unambiguous_aliases(gene, raw, _alias_owners_cached())


def run_variant(variant: Variant, cohort: list[str], out_dir: Path, workers: int) -> dict:
    api_key = os.environ.get("ANTHROPIC_API_KEY", "")
    out_db = out_dir / f"{variant.name}.db"
    init_db(out_db)

    def _one(gene: str) -> bool:
        corpus = load_corpus(gene, prep_dir=PREP_DIR)
        if not corpus:
            return False
        if variant.stage1_model is None:
            narrative, cdir, s2 = _direct_annotate(gene, corpus, variant.stage2_model, api_key)
            timeline = Timeline(discoveries=[], current_model="(direct: Stage 1 skipped)")
            s1 = ""
            cost = {"variant": variant.name, "stage2": cdir, "total_usd": _usd(cdir)}
        else:
            aliases = _aliases_for(gene)
            timeline, c1, s1 = mine_timeline(
                gene, corpus, model=variant.stage1_model, aliases=aliases or None
            )
            # Zero-discovery retry (parity with run_cohort): one resample on empty.
            if not timeline.discoveries and corpus.strip():
                t2, c1b, s1b = mine_timeline(
                    gene, corpus, model=variant.stage1_model, aliases=aliases or None
                )
                if t2.discoveries:
                    timeline, s1 = t2, s1b
                for k, v in c1b.items():
                    if isinstance(v, (int, float)):
                        c1[k] = c1.get(k, 0) + v
            narrative, c2, s2 = synthesize_narrative(gene, timeline, model=variant.stage2_model)
            cost = {
                "variant": variant.name,
                "stage1": c1,
                "stage2": c2,
                "total_usd": round(_usd(c1) + _usd(c2), 6),
            }
        upsert_record(
            GeneRecord(
                gene=gene,
                timeline=timeline,
                narrative=narrative,
                prefetch_data={},
                corpus_meta=[],
                cost=cost,
                run_date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                stage1_raw=s1,
                stage2_raw=s2,
            ),
            out_db,
        )
        return True

    t0, ok, failed = time.time(), 0, 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(_one, g): g for g in cohort}
        for fut in as_completed(futures):
            try:
                ok += int(fut.result())
            except Exception as exc:
                failed += 1
                print(f"  [ERROR] {futures[fut]}: {exc}", flush=True)
    return {
        "variant": variant.name,
        "db": str(out_db),
        "ok": ok,
        "failed": failed,
        "n": len(cohort),
        "seconds": round(time.time() - t0),
    }


def _resolve_variants(args) -> dict[str, Variant]:
    if args.sweep:
        return build_sweep(include_direct=not args.no_direct)
    if args.stage1 or args.stage2:
        s1s = args.stage1 or ["s46"]
        s2s = args.stage2 or ["o48"]
        out: dict[str, Variant] = {}
        for s1 in s1s:
            for s2 in s2s:
                v = make_variant(s1, s2)
                out[v.name] = v
        return out
    if args.variants:
        out = {}
        for name in args.variants:
            if name.startswith("direct_"):
                v = make_variant("direct", name.split("_", 1)[1])
            else:
                s1, s2 = name.split("_", 1)
                v = make_variant(s1, s2)
            out[v.name] = v
        return out
    return build_sweep()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", action="store_true", help="run the comprehensive one-factor sweep")
    ap.add_argument("--variants", nargs="+", help="explicit variant names, e.g. s46_o48 direct_o48")
    ap.add_argument("--stage1", nargs="+", help="stage-1 model codes for a custom cross-product")
    ap.add_argument("--stage2", nargs="+", help="stage-2 model codes for a custom cross-product")
    ap.add_argument("--no-direct", action="store_true", help="exclude direct_* from the sweep")
    ap.add_argument("--limit", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--db", type=Path, default=Path("results/affinage.db"))
    ap.add_argument("--out-dir", type=Path, default=Path("results/ablation"))
    args = ap.parse_args()

    env_file = Path(__file__).parent.parent / ".env"
    if env_file.exists():
        from dotenv import load_dotenv

        load_dotenv(env_file)
    if not os.environ.get("ANTHROPIC_API_KEY"):
        raise SystemExit("ANTHROPIC_API_KEY not set")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    cohort = load_cohort(args.out_dir, args.db, args.limit, args.seed)
    (args.out_dir / "cohort.txt").write_text("\n".join(cohort) + "\n")
    variants = _resolve_variants(args)
    print(f"cohort: {len(cohort)} genes | variants ({len(variants)}): {', '.join(variants)}")

    for vname, variant in variants.items():
        s1 = variant.stage1_model or "direct"
        print(f"\n=== {vname}  (S1={s1} S2={variant.stage2_model}) ===")
        print(run_variant(variant, cohort, args.out_dir, args.workers))


if __name__ == "__main__":
    main()
