"""Reusable orchestration of the deterministic post-pass concordance
rules (R1-R6) defined in :mod:`affinage.audit_rules`.

This module runs the pure rules over every annotated gene in a database
and returns the flagged-row dicts. It performs the DB IO that
``audit_rules`` deliberately does not — ``audit_rules`` stays pure regex
and set logic.

The reason for the ``context_db`` split: variant annotation DBs (produced
by the cohort runner with ``prefetch_data={}``) carry the narrative text
and its cited PMIDs but have NO ``gene_hgnc_alias`` and NO ``gene_uniprot``
rows. R1/R3 need aliases and R5 needs the UniProt function length, all of
which are GENE-INTRINSIC (same gene → same aliases/UniProt regardless of
which variant produced the narrative). So the narrative text and
narrative-cited PMIDs are read from ``narrative_db`` while aliases and the
UniProt function length are read from ``context_db``. The g2p disk cache
and the HGNC symbol set are gene-intrinsic too and read the same way
regardless. With ``context_db=None`` the behavior is identical to the
single-DB script (both sources are the same DB).
"""

from __future__ import annotations

import json
import re
import sqlite3
from pathlib import Path

from affinage import audit_rules
from affinage.eval_faithfulness import corpus_pmids as parse_corpus_pmids

REPO = Path(__file__).resolve().parents[1]
G2P_DIR = REPO / "results" / ".g2p_pmids"
HGNC_LIST = REPO / "data" / "genes.txt"
PREP_DIR = REPO / "results" / ".prep"


def _band(n: int) -> str:
    if n == 0:
        return "empty"
    if n < 200:
        return "sparse"
    if n < 1000:
        return "medium"
    return "rich"


def _load_g2p(gene: str) -> set[str]:
    """Read the curated gene2pubmed PMID set for a gene from the disk
    cache populated by the structural-QC layer. Returns an empty set
    if the gene was not probed."""
    f = G2P_DIR / f"{gene}.json"
    if not f.exists():
        return set()
    try:
        return set(map(str, json.loads(f.read_text())))
    except Exception:
        return set()


def _load_corpus_pmids(gene: str, prep_dir: Path) -> set[str] | None:
    """Load corpus PMIDs for a gene from the prep cache, or None if absent."""
    f = prep_dir / f"{gene.upper()}.json"
    if not f.exists():
        return None
    try:
        data = json.loads(f.read_text())
        corpus = data.get("corpus") or ""
        return parse_corpus_pmids(corpus) if corpus else set()
    except Exception:
        return None


def _load_prep_aliases(gene: str, prep_dir: Path) -> list[str]:
    """Full HGNC alias + previous-symbol list from the prep cache (the complete
    source R1's corpus-grounding arm needs; the DB's gene_hgnc_alias table is
    often unpopulated for cohort/variant DBs). Empty list if absent."""
    f = prep_dir / f"{gene.upper()}.json"
    if not f.exists():
        return []
    try:
        hg = (json.loads(f.read_text()).get("prefetch_data", {}) or {}).get("hgnc", {}) or {}
        return list(hg.get("alias_symbol", []) or []) + list(hg.get("prev_symbol", []) or [])
    except Exception:
        return []


def detect_flags(
    narrative_db: Path,
    context_db: Path | None = None,
    prep_dir: Path | None = None,
) -> list[dict]:
    """Run R1-R10 over every annotated gene and return the flagged-row dicts.

    Keys per returned row: Gene, Tier, Verdict, Subtype, UniProt_Band,
    Rules_Fired, Issue.

    narrative_db: source of the narrative text AND the narrative-cited
                  PMIDs (gene_mechanistic_narrative, discovery_pmid) —
                  variant-specific.
    context_db:   source of GENE-INTRINSIC context (gene_hgnc_alias
                  aliases, gene_uniprot function length / up_chars).
                  Defaults to narrative_db, preserving the single-DB
                  script behavior exactly.
    prep_dir:     directory of per-gene prep JSON cache (for R7 corpus-PMID
                  lookup). Defaults to PREP_DIR (results/.prep). When the
                  gene's prep JSON doesn't exist, R7 silently returns None.
    """
    ctx_db = narrative_db if context_db is None else context_db
    _prep_dir = prep_dir if prep_dir is not None else PREP_DIR

    ncon = sqlite3.connect(narrative_db)
    ncon.row_factory = sqlite3.Row
    ccon = sqlite3.connect(ctx_db)
    ccon.row_factory = sqlite3.Row

    try:
        # Two universes:
        #   `annotated`  — genes Affinage produced a mechanistic_narrative for
        #   `hgnc`       — full HGNC protein-coding symbol list (data/genes.txt)
        # R1/R3 use `hgnc` so we can tell whether a "named" symbol denotes
        # a real different gene (paralog drift) or a non-canonical synonym
        # of the same gene (e.g. previous symbol).
        annotated = {
            r["gene"]
            for r in ncon.execute("SELECT gene FROM gene_mechanistic_narrative").fetchall()
        }
        if HGNC_LIST.exists():
            hgnc = {ln.strip().upper() for ln in HGNC_LIST.read_text().splitlines() if ln.strip()}
        else:
            hgnc = annotated

        # Alias-owners collision map (token -> claiming symbols), for R1's
        # corpus-grounding arm. {} if the HGNC dump is absent → that arm no-ops.
        from .corpus_filter import load_alias_owners
        from .eval_faithfulness import load_corpus

        alias_owners = load_alias_owners()

        # Aliases per gene (gene-intrinsic) — used for R1/R3.
        # Missing table = graceful degradation (variant DBs lack gene_hgnc_alias).
        aliases_by_gene: dict[str, list[str]] = {}
        try:
            for r in ccon.execute("SELECT gene, alias FROM gene_hgnc_alias").fetchall():
                aliases_by_gene.setdefault(r["gene"], []).append(r["alias"])
        except sqlite3.OperationalError:
            pass

        # UniProt function length per gene (gene-intrinsic) — used for R5 and the
        # UniProt_Band. Prefer the denormalized gene_uniprot table when present
        # (cohort/variant DBs); otherwise fall back to the uniprot.function string
        # inside each record's prefetch_data_json, which upsert_record always
        # writes. The genome/freshly-built DBs have no gene_uniprot table, so
        # without this fallback R5 silently never fires and every UniProt_Band is
        # wrong — the data is present on the record, just not denormalized.
        up_chars_by_gene: dict[str, int] = {}
        try:
            for r in ccon.execute(
                "SELECT gene, COALESCE(LENGTH(function_text), 0) AS up_chars FROM gene_uniprot"
            ).fetchall():
                up_chars_by_gene[r["gene"]] = r["up_chars"]
        except sqlite3.OperationalError:
            pass
        try:
            for r in ncon.execute("SELECT gene, prefetch_data_json FROM genes").fetchall():
                if up_chars_by_gene.get(r["gene"]) or not r["prefetch_data_json"]:
                    continue
                try:
                    fn = (json.loads(r["prefetch_data_json"]).get("uniprot") or {}).get("function")
                except Exception:
                    fn = None
                if fn:
                    up_chars_by_gene[r["gene"]] = len(fn)
        except sqlite3.OperationalError:
            pass

        # Per-gene corpus PMID set from corpus_meta_json — the AUTHORITATIVE
        # record of the corpus the model actually saw (R7's grounding set). The
        # prep-cache corpus can be stale (rewritten on name-recovery); corpus_meta
        # is what Stage 2 read. R7 checks against the union of both so a citation
        # is only flagged ungrounded when it is in NEITHER source.
        corpus_meta_pmids: dict[str, set[str]] = {}
        corpus_titles: dict[str, list[str]] = {}  # for R5 on-target-title count
        try:
            for r in ncon.execute("SELECT gene, corpus_meta_json FROM genes").fetchall():
                if not r["corpus_meta_json"]:
                    continue
                try:
                    papers = json.loads(r["corpus_meta_json"])
                    corpus_meta_pmids[r["gene"]] = {
                        str(p["pmid"]) for p in papers if isinstance(p, dict) and p.get("pmid")
                    }
                    corpus_titles[r["gene"]] = [
                        p.get("title", "") for p in papers if isinstance(p, dict)
                    ]
                except Exception:
                    pass
        except sqlite3.OperationalError:
            pass

        # R5 recall-miss inputs (gene-intrinsic, deterministic):
        #  - UniProt FUNCTION evidence tier (experimental vs homology/curator/...),
        #    a reproducible ECO-code parse from fetch_uniprot_evidence.py. Missing
        #    file → R5 silently never fires (graceful).
        #  - the PMIDs UniProt cites for FUNCTION, to test corpus presence.
        # Prefer the in-DB gene_uniprot_evidence table (deterministic ECO parse,
        # loaded by scripts/load_eval_into_db.py) so R5 is reproducible from the
        # DB alone; fall back to the results/uniprot_evidence.csv export when the
        # table is absent (older DB snapshots).
        uniprot_experimental: dict[str, bool] = {}
        try:
            for r in ccon.execute("SELECT gene, tier FROM gene_uniprot_evidence").fetchall():
                uniprot_experimental[r["gene"]] = r["tier"] == "experimental"
        except sqlite3.OperationalError:
            ev_csv = REPO / "results" / "uniprot_evidence.csv"
            if ev_csv.exists():
                import csv as _csv

                for row in _csv.DictReader(ev_csv.open()):
                    uniprot_experimental[row["gene"]] = (
                        row.get("function_evidence_tier") == "experimental"
                    )
        uniprot_func_pmids: dict[str, set[str]] = {}
        try:
            for r in ccon.execute("SELECT gene, function_text FROM gene_uniprot").fetchall():
                if r["function_text"]:
                    uniprot_func_pmids[r["gene"]] = set(
                        re.findall(r"PubMed:(\d+)", r["function_text"])
                    )
        except sqlite3.OperationalError:
            pass

        # Per-gene narrative-cited PMID set (variant-specific) — used for R6.
        narrative_pmids: dict[str, set[str]] = {}
        try:
            for r in ncon.execute("SELECT gene, pmid FROM discovery_pmid").fetchall():
                narrative_pmids.setdefault(r["gene"], set()).add(str(r["pmid"]))
        except sqlite3.OperationalError:
            pass

        # Memorization probe results per gene (for R9).
        # Gracefully handle absence of the table (older DBs without probes).
        probe_by_gene: dict[str, dict] = {}
        try:
            for r in ncon.execute("SELECT * FROM gene_memorization_probe").fetchall():
                probe_by_gene[r["gene"]] = dict(r)
        except sqlite3.OperationalError:
            pass  # Table doesn't exist yet — R9 will silently return None

        # Cost JSON per gene — used for R10 (stop_reason).
        # Gracefully handle absence of the genes table or cost_json column.
        cost_by_gene: dict[str, dict] = {}
        try:
            for r in ncon.execute("SELECT gene, cost_json FROM genes").fetchall():
                if r["cost_json"]:
                    try:
                        cost_by_gene[r["gene"]] = json.loads(r["cost_json"])
                    except Exception:
                        pass
        except sqlite3.OperationalError:
            pass  # Table or column absent — R10 will silently return None

        # Stage-1 discovery count per gene — used for R10 to distinguish a
        # silent parse-failure / over-refusal (≥1 discovery but no narrative)
        # from a correct refusal on an empty timeline. Missing table → 0.
        ndisc_by_gene: dict[str, int] = {}
        try:
            for r in ncon.execute(
                "SELECT gene, COUNT(*) AS n FROM gene_discovery GROUP BY gene"
            ).fetchall():
                ndisc_by_gene[r["gene"]] = r["n"]
        except sqlite3.OperationalError:
            pass

        rows_out: list[dict] = []

        for gene_row in ncon.execute(
            """
            SELECT gene, mechanistic_narrative AS narrative
            FROM gene_mechanistic_narrative
            ORDER BY gene
            """
        ).fetchall():
            gene = gene_row["gene"]
            text = gene_row["narrative"] or ""
            up_chars = up_chars_by_gene.get(gene, 0)

            # R7: corpus PMIDs the model saw = corpus_meta_json (authoritative) ∪
            # prep-cache corpus. None only when BOTH sources are absent → silent skip.
            prep_corpus = _load_corpus_pmids(gene, _prep_dir)
            meta_corpus = corpus_meta_pmids.get(gene)
            if prep_corpus is None and meta_corpus is None:
                corpus_shown = None
            else:
                corpus_shown = (prep_corpus or set()) | (meta_corpus or set())
            # R1 corpus-grounding arm: the corpus text the model read (None → skip)
            # and the FULL prep alias list (the DB alias table is often empty for
            # cohort/variant DBs, which would otherwise count only the canonical
            # symbol and false-flag genes known by a protein-name, e.g. SLC25A5→ANT2).
            corpus_text = load_corpus(gene, prep_dir=_prep_dir)
            corpus_aliases = _load_prep_aliases(gene, _prep_dir)
            # R1's alias arm and R3 suppress same-gene synonyms (protein names,
            # previous symbols) using the gene's HGNC alias list. The DB
            # gene_hgnc_alias table is absent in genome/variant DBs (graceful
            # degradation → empty aliases_by_gene), which silently disables that
            # suppression and false-flags renamed genes (FMR1→FMRP, TIMCC→FAM136A).
            # Merge in the .prep aliases (alias_symbol + prev_symbol) — the same
            # source R1's corpus-grounding arm already uses.
            gene_aliases = list(aliases_by_gene.get(gene, [])) + corpus_aliases
            probe_result = probe_by_gene.get(gene)

            # R10: stop_reason keys from cost_json. Production batch.py nests under
            # `{"stage1": {...}, "stage2": {...}}` namespaces; sync paths may also
            # store at top level. Check both; None when absent → silent.
            cost_dict = cost_by_gene.get(gene, {})
            stage1_stop_reason = (cost_dict.get("stage1") or {}).get(
                "stage1_stop_reason"
            ) or cost_dict.get("stage1_stop_reason")
            stage2_stop_reason = (cost_dict.get("stage2") or {}).get(
                "stage2_stop_reason"
            ) or cost_dict.get("stage2_stop_reason")
            # Fallback signal for R10 when stop_reason was not stored: a near-empty
            # Stage-2 output means the model declined (refusal) vs. a real
            # parse-failure that generated a full (unparseable) narrative.
            stage2_output_tokens = (cost_dict.get("stage2") or {}).get("output_tokens", 0) or 0

            flags: list[audit_rules.Flag] = []
            for f in (
                audit_rules.r1_alias_collision(
                    gene,
                    text,
                    gene_aliases,
                    hgnc,
                    corpus=corpus_text,
                    alias_owners=alias_owners,
                    corpus_aliases=corpus_aliases,
                    n_discoveries=ndisc_by_gene.get(gene, 0),
                ),
                audit_rules.r2_cross_species(gene, text),
                audit_rules.r3_paralog_opener(gene, text, gene_aliases, hgnc),
                audit_rules.r4_alt_product(gene, text, uniprot_chars=up_chars),
                audit_rules.r5_recall_miss(
                    gene,
                    n_discoveries=ndisc_by_gene.get(gene, 0),
                    uniprot_chars=up_chars,
                    uniprot_experimental=uniprot_experimental.get(gene, False),
                    n_ontarget_titles=sum(
                        1
                        for t in corpus_titles.get(gene, [])
                        if any(
                            re.search(
                                r"(?<![A-Z0-9])" + re.escape(a) + r"(?![A-Z0-9])",
                                (t or "").upper(),
                            )
                            for a in {gene.upper(), *(x.upper() for x in gene_aliases)}
                            if len(a) >= 3
                        )
                    ),
                    uniprot_pmid_in_corpus=len(
                        uniprot_func_pmids.get(gene, set()) & corpus_meta_pmids.get(gene, set())
                    ),
                ),
                audit_rules.r6_narrative_corpus_disjoint(
                    gene, narrative_pmids.get(gene, set()), _load_g2p(gene)
                ),
                audit_rules.r7_confabulated_citations(
                    gene, text, corpus_shown if corpus_shown is not None else set()
                )
                if corpus_shown is not None
                else None,
                audit_rules.r8_uncited_synthesis(gene, text),
                audit_rules.r9_memorization_probe(gene, probe_result),
                audit_rules.r10_generation_failure(
                    gene,
                    stage1_stop_reason,
                    stage2_stop_reason,
                    narrative_text=text,
                    n_discoveries=ndisc_by_gene.get(gene, 0),
                    stage2_output_tokens=stage2_output_tokens,
                ),
            ):
                if f is not None:
                    flags.append(f)

            # A generation failure (R10: refusal / parse-failure) has no usable
            # narrative, so every other rule would be analysing a stub ("Parse
            # failed", a refusal sentinel). If R10 fired it is the ONLY meaningful
            # flag — drop the rest so refusals/parse-failures are never
            # double-labelled into IDENTITY/GROUNDING categories.
            if any(f.rule == "R10" for f in flags):
                flags = [f for f in flags if f.rule == "R10"]

            tier, label, subtype = audit_rules.assign_tier(flags)
            if not tier:
                continue

            issue = "; ".join(f"{f.rule}: {f.detail}" for f in flags)
            rules_fired = ",".join(sorted({f.rule for f in flags}))

            rows_out.append(
                {
                    "Gene": gene,
                    "Tier": tier,
                    "Verdict": label,
                    "Subtype": subtype,
                    "UniProt_Band": _band(up_chars),
                    "Rules_Fired": rules_fired,
                    "Issue": issue,
                }
            )

        return rows_out
    finally:
        ncon.close()
        ccon.close()
