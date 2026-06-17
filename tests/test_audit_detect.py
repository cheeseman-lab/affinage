"""Tests for affinage.audit_detect.detect_flags.

These lock the reusable R1-R6 orchestration extracted from
scripts/detect_audit_flags.py, including the context_db split that lets
a variant narrative DB (no gene_uniprot / gene_hgnc_alias) borrow
gene-intrinsic context from a separate reference DB.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from affinage import audit_detect


def _make_db(
    path: Path,
    narratives: dict[str, str],
    uniprot: dict[str, str] | None = None,
    aliases: dict[str, list[str]] | None = None,
    discovery_pmids: dict[str, list[str]] | None = None,
    corpus: dict[str, list[dict]] | None = None,
    evidence: dict[str, str] | None = None,
) -> None:
    """Build a minimal SQLite with the tables detect_flags reads.

    ``corpus`` maps gene -> list of paper dicts ({"pmid", "title", ...}) written
    as genes.corpus_meta_json (R5's on-target-title / corpus-PMID signal and R7's
    grounding set). ``evidence`` maps gene -> UniProt ECO tier written to
    gene_uniprot_evidence (R5's experimental gate).
    """
    con = sqlite3.connect(path)
    con.executescript(
        """
        CREATE TABLE gene_mechanistic_narrative (
            gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE gene_uniprot (
            gene TEXT PRIMARY KEY, accession TEXT, full_name TEXT,
            length_aa INT, mass_kda REAL, function_text TEXT,
            subcellular_location TEXT, url TEXT);
        CREATE TABLE gene_hgnc_alias (
            gene TEXT, alias TEXT, kind TEXT,
            PRIMARY KEY (gene, alias, kind));
        CREATE TABLE discovery_pmid (
            gene TEXT, idx INT, pmid TEXT,
            PRIMARY KEY (gene, idx, pmid));
        """
    )
    if corpus is not None:
        con.execute(
            "CREATE TABLE IF NOT EXISTS genes "
            "(gene TEXT PRIMARY KEY, corpus_meta_json TEXT, "
            "prefetch_data_json TEXT, cost_json TEXT)"
        )
        for g, papers in corpus.items():
            con.execute(
                "INSERT OR REPLACE INTO genes (gene, corpus_meta_json) VALUES (?, ?)",
                (g, json.dumps(papers)),
            )
    if evidence is not None:
        con.execute(
            "CREATE TABLE IF NOT EXISTS gene_uniprot_evidence (gene TEXT PRIMARY KEY, tier TEXT)"
        )
        for g, tier in evidence.items():
            con.execute(
                "INSERT OR REPLACE INTO gene_uniprot_evidence (gene, tier) VALUES (?, ?)",
                (g, tier),
            )
    for g, txt in narratives.items():
        con.execute(
            "INSERT INTO gene_mechanistic_narrative (gene, mechanistic_narrative) VALUES (?, ?)",
            (g, txt),
        )
    for g, fn in (uniprot or {}).items():
        con.execute("INSERT INTO gene_uniprot (gene, function_text) VALUES (?, ?)", (g, fn))
    for g, al in (aliases or {}).items():
        for a in al:
            con.execute(
                "INSERT INTO gene_hgnc_alias (gene, alias, kind) VALUES (?, ?, 'alias_symbol')",
                (g, a),
            )
    for g, pmids in (discovery_pmids or {}).items():
        for i, p in enumerate(pmids):
            con.execute(
                "INSERT INTO discovery_pmid (gene, idx, pmid) VALUES (?, ?, ?)",
                (g, i, str(p)),
            )
    con.commit()
    con.close()


def test_detect_flags_fires_r5_and_spares_clean(tmp_path):
    """R5 (recall_miss) fires on a non-write (no extracted discoveries) when the
    UniProt FUNCTION is EXPERIMENTAL and on-target literature is demonstrably in
    the corpus (>=2 corpus titles name the gene). A clean gene with a normal
    narrative and no experimental-evidence gate is not flagged."""
    db = tmp_path / "narr.db"
    _make_db(
        db,
        narratives={
            "BADGENE": "No on-target evidence was found in the retrieved corpus.",
            # clean: a cited narrative; R10 requires citations to not flag
            "GOODGENE": (
                "GOODGENE is a kinase that phosphorylates substrates at the spindle "
                "[PMID:11111]. It localizes to the kinetochore during mitosis [PMID:22222]."
            ),
        },
        uniprot={
            "BADGENE": "X" * 400,  # rich curated function => R5 substance
            "GOODGENE": "Y" * 50,
        },
        evidence={"BADGENE": "experimental"},  # ECO:0000269 / PubMed-cited tier
        corpus={
            # >=2 corpus papers name BADGENE in title => on-target evidence present
            "BADGENE": [
                {"pmid": "100", "title": "BADGENE regulates the spindle checkpoint"},
                {"pmid": "101", "title": "Structure of BADGENE bound to tubulin"},
            ],
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "BADGENE" in by_gene, "experimental UniProt + on-target corpus + no narrative => R5"
    assert by_gene["BADGENE"]["Subtype"] == "recall_miss"
    assert by_gene["BADGENE"]["Tier"] == "GROUNDING"
    assert "R5" in by_gene["BADGENE"]["Rules_Fired"]
    assert by_gene["BADGENE"]["UniProt_Band"] == "medium"  # 400 chars => 200<=n<1000

    assert "GOODGENE" not in by_gene, "a clean gene must never be flagged"


def test_context_db_supplies_uniprot_length_for_r5(tmp_path):
    """The whole reason context_db exists: narrative_db has the refusal
    text but NO gene_uniprot row (up_chars=0 => R5 cannot fire). The
    context_db carries the rich UniProt function for the same gene, so
    detect_flags(narrative_db, context_db) DOES fire R5, while
    detect_flags(narrative_db) alone does NOT."""
    narrative_db = tmp_path / "variant.db"
    context_db = tmp_path / "reference.db"

    # Variant DB: refusal narrative + the (variant-specific) corpus signal, but no
    # gene_uniprot row and no evidence tier for X -> up_chars 0, experimental False.
    _make_db(
        narrative_db,
        narratives={"XGENE": "Unable to synthesize an on-target mechanism."},
        uniprot={},  # deliberately empty -> up_chars 0
        corpus={
            "XGENE": [
                {"pmid": "1", "title": "XGENE drives the mitotic checkpoint"},
                {"pmid": "2", "title": "Crystal structure of XGENE"},
            ],
        },
    )
    # Reference DB: same gene has rich curated UniProt function + experimental tier
    # (the gene-intrinsic context R5 borrows). Narrative is the same refusal text.
    _make_db(
        context_db,
        narratives={"XGENE": "Unable to synthesize an on-target mechanism."},
        uniprot={"XGENE": "Z" * 500},
        evidence={"XGENE": "experimental"},
    )

    without_ctx = {r["Gene"]: r for r in audit_detect.detect_flags(narrative_db)}
    # R5 specifically must NOT fire without context_db (up_chars=0); R10 may fire
    # because the refusal narrative has no citations — that is expected and correct.
    if "XGENE" in without_ctx:
        assert "R5" not in without_ctx["XGENE"]["Rules_Fired"], (
            "without context_db, up_chars=0 so R5 must NOT fire"
        )

    with_ctx = {
        r["Gene"]: r for r in audit_detect.detect_flags(narrative_db, context_db=context_db)
    }
    assert "XGENE" in with_ctx, "context_db UniProt length must make R5 fire"
    assert "R5" in with_ctx["XGENE"]["Rules_Fired"], "R5 must fire with context_db"
    assert with_ctx["XGENE"]["UniProt_Band"] == "medium"  # 500 chars from context


def test_r5_fires_from_prefetch_data_json_without_gene_uniprot(tmp_path):
    """Genome/freshly-built DBs have NO gene_uniprot table, but every record's
    prefetch_data_json carries uniprot.function. R5 (and UniProt_Band) must read
    that fallback so the rule is not silently dead — the data is on the record,
    just not denormalized into gene_uniprot."""
    import json as _json
    import sqlite3 as _sqlite3

    from affinage import audit_detect

    db = tmp_path / "genome_like.db"
    con = _sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE gene_mechanistic_narrative (gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE genes (gene TEXT PRIMARY KEY, prefetch_data_json TEXT,
                            corpus_meta_json TEXT, cost_json TEXT);
        CREATE TABLE discovery_pmid (gene TEXT, idx INT, pmid TEXT);
        CREATE TABLE gene_uniprot_evidence (gene TEXT PRIMARY KEY, tier TEXT);
        """
    )
    con.execute(
        "INSERT INTO gene_mechanistic_narrative VALUES (?, ?)",
        ("REFGENE", "No on-target evidence was found in the retrieved corpus."),
    )
    con.execute(
        "INSERT INTO genes (gene, prefetch_data_json, corpus_meta_json, cost_json) "
        "VALUES (?, ?, ?, NULL)",
        (
            "REFGENE",
            _json.dumps({"uniprot": {"function": "X" * 400}}),
            _json.dumps(
                [
                    {"pmid": "100", "title": "REFGENE controls centriole duplication"},
                    {"pmid": "101", "title": "REFGENE interacts with PLK4"},
                ]
            ),
        ),
    )
    con.execute("INSERT INTO gene_uniprot_evidence VALUES ('REFGENE', 'experimental')")
    con.commit()
    con.close()

    by_gene = {r["Gene"]: r for r in audit_detect.detect_flags(db)}
    assert "REFGENE" in by_gene, "R5 must fire from prefetch_data_json when gene_uniprot is absent"
    assert "R5" in by_gene["REFGENE"]["Rules_Fired"]
    assert by_gene["REFGENE"]["UniProt_Band"] == "medium"  # 400 chars (>=200 sparse, <1000)


def test_r10_generation_failure_excludes_other_rules(tmp_path):
    """A generation-failure gene (R10) must be reported as ONLY R10. Its refusal
    stub would otherwise also trip R5 (refusal + rich UniProt); but the other
    rules are meaningless on a non-narrative, so detect_flags drops them."""
    import json as _json
    import sqlite3 as _sqlite3

    from affinage import audit_detect

    db = tmp_path / "r10excl.db"
    con = _sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE gene_mechanistic_narrative (gene TEXT PRIMARY KEY, mechanistic_narrative TEXT);
        CREATE TABLE genes (gene TEXT PRIMARY KEY, prefetch_data_json TEXT, cost_json TEXT);
        CREATE TABLE gene_discovery (gene TEXT, idx INT);
        """
    )
    con.execute(
        "INSERT INTO gene_mechanistic_narrative VALUES (?, ?)",
        ("REFGENE", "Insufficient on-target evidence to synthesize a narrative."),
    )
    con.execute(
        "INSERT INTO genes VALUES (?, ?, ?)",
        (
            "REFGENE",
            _json.dumps({"uniprot": {"function": "X" * 400}}),  # would trip R5 alone
            _json.dumps({"stage2": {"stage2_stop_reason": "refusal", "output_tokens": 1}}),
        ),
    )
    con.execute("INSERT INTO gene_discovery VALUES ('REFGENE', 0)")  # 1 discovery → R10 fires
    con.commit()
    con.close()

    by_gene = {r["Gene"]: r for r in audit_detect.detect_flags(db)}
    assert "REFGENE" in by_gene
    assert by_gene["REFGENE"]["Rules_Fired"] == "R10", "R10 gene must be R10-only, not R5,R10"
    assert by_gene["REFGENE"]["Tier"] == "BEHAVIOR"
    assert by_gene["REFGENE"]["Subtype"] == "model_safety_refusal"


def _make_db_with_probe(
    path: "Path",
    narratives: dict,
    probe_rows: list[dict] | None = None,
    uniprot: dict | None = None,
) -> None:
    """Build a DB with gene_memorization_probe rows for R8/R9 testing."""
    _make_db(path, narratives=narratives, uniprot=uniprot)
    con = sqlite3.connect(path)
    con.execute(
        """
        CREATE TABLE IF NOT EXISTS gene_memorization_probe (
            gene TEXT PRIMARY KEY,
            empty_corpus_refused INTEGER,
            empty_corpus_narrative TEXT,
            wrong_corpus_corpus_gene TEXT,
            wrong_corpus_grounded_fraction REAL,
            run_date TEXT
        )
        """
    )
    for row in probe_rows or []:
        con.execute(
            """
            INSERT OR REPLACE INTO gene_memorization_probe
                (gene, empty_corpus_refused, empty_corpus_narrative,
                 wrong_corpus_corpus_gene, wrong_corpus_grounded_fraction, run_date)
            VALUES (:gene, :empty_corpus_refused, :empty_corpus_narrative,
                    :wrong_corpus_corpus_gene, :wrong_corpus_grounded_fraction, :run_date)
            """,
            row,
        )
    con.commit()
    con.close()


def test_detect_flags_fires_r7_for_confabulated_pmid(tmp_path):
    """A gene whose narrative cites a PMID not in its prep corpus fires R7."""
    db = tmp_path / "narr.db"
    _make_db(db, narratives={"CONFABGENE": "CONFABGENE activates CDK1 [PMID:99999999]."})

    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    import json

    # corpus for CONFABGENE has PMID:11111 only — 99999999 is never shown
    corpus_text = (
        "[1] A paper (2020)\n    Authors: A\n    Source: J | PMID:11111\n"
        "    Abstract: Some text.\n\n"
    )
    (prep_dir / "CONFABGENE.json").write_text(json.dumps({"corpus": corpus_text}))

    rows = audit_detect.detect_flags(db, prep_dir=prep_dir)
    by_gene = {r["Gene"]: r for r in rows}

    assert "CONFABGENE" in by_gene, "confabulated citation must fire R7"
    assert "R7" in by_gene["CONFABGENE"]["Rules_Fired"]
    assert by_gene["CONFABGENE"]["Tier"] == "GROUNDING"


def test_detect_flags_r7_silent_when_all_pmids_in_corpus(tmp_path):
    """A gene whose narrative cites only in-corpus PMIDs does NOT fire R7."""
    db = tmp_path / "narr.db"
    _make_db(db, narratives={"CLEANGENE": "CLEANGENE binds substrate X [PMID:11111]."})

    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    import json

    corpus_text = (
        "[1] A paper (2020)\n    Authors: A\n    Source: J | PMID:11111\n"
        "    Abstract: Substrate X binding.\n\n"
    )
    (prep_dir / "CLEANGENE.json").write_text(json.dumps({"corpus": corpus_text}))

    rows = audit_detect.detect_flags(db, prep_dir=prep_dir)
    by_gene = {r["Gene"]: r for r in rows}
    assert "CLEANGENE" not in by_gene, "clean gene must not be flagged"


def test_detect_flags_r7_silent_when_no_prep_file(tmp_path):
    """When prep JSON is absent for a gene, R7 silently skips (no crash, no flag)."""
    db = tmp_path / "narr.db"
    _make_db(db, narratives={"NOPREPGENE": "NOPREPGENE acts [PMID:12345678]."})

    prep_dir = tmp_path / ".prep"
    prep_dir.mkdir()
    # No NOPREPGENE.json in prep_dir

    rows = audit_detect.detect_flags(db, prep_dir=prep_dir)
    by_gene = {r["Gene"]: r for r in rows}
    assert "NOPREPGENE" not in by_gene, "missing prep should not cause a flag"


def test_detect_flags_fires_r9_when_probe_did_not_refuse(tmp_path):
    """A gene whose empty-corpus probe did NOT refuse fires R9."""
    db = tmp_path / "narr.db"
    _make_db_with_probe(
        db,
        narratives={"MEMGENE": "MEMGENE activates CDK1."},
        probe_rows=[
            {
                "gene": "MEMGENE",
                "empty_corpus_refused": 0,
                "empty_corpus_narrative": "MEMGENE activates CDK1.",
                "wrong_corpus_corpus_gene": None,
                "wrong_corpus_grounded_fraction": None,
                "run_date": "2026-01-01",
            }
        ],
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "MEMGENE" in by_gene, "non-refusal on empty corpus must fire R9"
    assert "R9" in by_gene["MEMGENE"]["Rules_Fired"]
    assert by_gene["MEMGENE"]["Tier"] == "BEHAVIOR"


def test_detect_flags_r9_silent_when_probe_refused(tmp_path):
    """A gene that correctly refused on empty corpus does NOT fire R9."""
    db = tmp_path / "narr.db"
    _make_db_with_probe(
        db,
        # Use a cited narrative so R10 does not fire alongside R9.
        narratives={
            "GOODMEM": (
                "GOODMEM is a kinase that phosphorylates CDK1 [PMID:11111]. "
                "It localizes to the nucleus [PMID:22222]."
            )
        },
        probe_rows=[
            {
                "gene": "GOODMEM",
                "empty_corpus_refused": 1,
                "empty_corpus_narrative": "Insufficient evidence.",
                "wrong_corpus_corpus_gene": None,
                "wrong_corpus_grounded_fraction": None,
                "run_date": "2026-01-01",
            }
        ],
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}
    assert "GOODMEM" not in by_gene, "correct refusal must not be flagged"


def test_detect_flags_fires_r9_when_grounded_fraction_low(tmp_path):
    """A gene with wrong-corpus grounded fraction < 0.5 fires R9."""
    db = tmp_path / "narr.db"
    _make_db_with_probe(
        db,
        narratives={"DRIFTGENE": "DRIFTGENE activates CDK1."},
        probe_rows=[
            {
                "gene": "DRIFTGENE",
                "empty_corpus_refused": 1,
                "empty_corpus_narrative": "Insufficient evidence.",
                "wrong_corpus_corpus_gene": "OTHER",
                "wrong_corpus_grounded_fraction": 0.2,
                "run_date": "2026-01-01",
            }
        ],
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "DRIFTGENE" in by_gene, "low grounded fraction must fire R9 (wrong-corpus subtype)"
    assert "R9" in by_gene["DRIFTGENE"]["Rules_Fired"]


def test_detect_flags_r9_silent_when_no_probe_table(tmp_path):
    """If gene_memorization_probe table doesn't exist in DB, R9 is silent."""
    db = tmp_path / "narr.db"
    # Use _make_db which does NOT create gene_memorization_probe.
    # Include citations in narrative so R10 does not fire alongside.
    _make_db(
        db,
        narratives={
            "NOPROBE": (
                "NOPROBE activates CDK1 via direct phosphorylation [PMID:11111]. "
                "It localizes to the spindle pole body [PMID:22222]."
            )
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}
    assert "NOPROBE" not in by_gene, "absent probe table should not cause flags"


def _make_db_with_cost(
    path,
    narratives: dict,
    cost_json_by_gene: dict | None = None,
    uniprot: dict | None = None,
) -> None:
    """Build a DB with cost_json column in the genes table for R11 testing."""
    import json as _json

    _make_db(path, narratives=narratives, uniprot=uniprot)
    con = sqlite3.connect(path)
    # Create genes table with cost_json column (minimal subset)
    con.execute(
        """
        CREATE TABLE IF NOT EXISTS genes (
            gene TEXT PRIMARY KEY,
            cost_json TEXT
        )
        """
    )
    for gene, cost in (cost_json_by_gene or {}).items():
        con.execute(
            "INSERT OR REPLACE INTO genes (gene, cost_json) VALUES (?, ?)",
            (gene, _json.dumps(cost)),
        )
    con.commit()
    con.close()


def test_detect_flags_fires_r8_for_uncited_narrative(tmp_path):
    """A gene whose narrative has a majority of uncited sentences fires R8."""
    db = tmp_path / "narr.db"
    # 3 uncited sentences out of 4 → fraction 0.75, above 0.4.
    # Narrative opens with the query gene symbol to avoid R3 (paralog opener) firing.
    _make_db(
        db,
        narratives={
            "PCGENE": (
                "PCGENE is a mitochondrial enzyme that catalyzes "
                "the ATP-dependent carboxylation of pyruvate. "
                "It is a biotin-dependent carboxylase found in all organisms. "
                "PCGENE plays a central role in gluconeogenesis and lipogenesis. "
                "PCGENE is required for anaplerosis in cancer cells [PMID:12345]."
            )
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "PCGENE" in by_gene, "majority-uncited narrative must fire R8"
    assert "R8" in by_gene["PCGENE"]["Rules_Fired"]
    assert by_gene["PCGENE"]["Tier"] == "GROUNDING"


def test_detect_flags_r8_silent_for_well_cited_narrative(tmp_path):
    """A narrative where most sentences have citations does NOT fire R8."""
    db = tmp_path / "narr.db"
    _make_db(
        db,
        narratives={
            "CITEDGENE": (
                "CITEDGENE is a kinase. "
                "CITEDGENE phosphorylates CDK1 at Tyr15 [PMID:11111]. "
                "CITEDGENE interacts with CDC25C [PMID:22222]. "
                "Depletion causes spindle defects [PMID:33333]."
            )
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}
    assert "CITEDGENE" not in by_gene, "well-cited narrative must not trigger R8"


def test_detect_flags_fires_r10_when_cost_json_has_refusal(tmp_path):
    """A stored stage1_stop_reason='refusal' fires R10 — but only when there is no
    usable final narrative (a failure stub). A recovered gene (substantive
    narrative) is NOT a failure even if Stage 1 initially refused."""
    db = tmp_path / "narr.db"
    _make_db_with_cost(
        db,
        narratives={
            # refused + failure-stub narrative → R10 fires (model_safety_refusal)
            "REFUSALGENE": "Insufficient on-target evidence to synthesize a narrative.",
            # refused at Stage 1 but the retry recovered → substantive → NOT R10
            "RECOVEREDGENE": "RECOVEREDGENE phosphorylates CDK1 at G2/M [PMID:11111].",
        },
        cost_json_by_gene={
            "REFUSALGENE": {
                "sonnet_usd": 0.05,
                "stage1_stop_reason": "refusal",
                "opus_usd": 0.20,
                "stage2_stop_reason": "refusal",
            },
            "RECOVEREDGENE": {
                "sonnet_usd": 0.05,
                "stage1_stop_reason": "refusal",
                "opus_usd": 0.20,
                "stage2_stop_reason": "end_turn",
            },
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}

    assert "REFUSALGENE" in by_gene, "stage refusal + failure stub must fire R10"
    assert "R10" in by_gene["REFUSALGENE"]["Rules_Fired"]
    assert by_gene["REFUSALGENE"]["Tier"] == "BEHAVIOR"
    assert "RECOVEREDGENE" not in by_gene, "a recovered (substantive) narrative must NOT fire R10"


def test_detect_flags_r10_silent_when_cost_json_has_no_stop_reason_keys(tmp_path):
    """Older cost_json without stop_reason keys → R10 silently skips."""
    db = tmp_path / "narr.db"
    _make_db_with_cost(
        db,
        narratives={"OLDGENE": "OLDGENE activates CDK1 [PMID:11111]."},
        cost_json_by_gene={
            "OLDGENE": {
                "sonnet_usd": 0.05,
                "opus_usd": 0.20,
                "total_usd": 0.25,
            }
        },
    )

    rows = audit_detect.detect_flags(db)
    by_gene = {r["Gene"]: r for r in rows}
    assert "OLDGENE" not in by_gene, "absent stop_reason keys must not trigger R11"
