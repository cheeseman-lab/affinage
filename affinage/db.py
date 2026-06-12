"""SQLite storage layer for GeneRecord persistence."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .memorization_probes import EmptyCorpusResult, WrongCorpusResult

from .schemas import GeneRecord

DB_PATH = Path("results/affinage.db")

_CREATE_TABLE = """
CREATE TABLE IF NOT EXISTS genes (
    gene               TEXT PRIMARY KEY,
    run_date           TEXT NOT NULL,
    n_discoveries      INTEGER NOT NULL DEFAULT 0,
    total_usd          REAL NOT NULL DEFAULT 0.0,
    timeline_json      TEXT NOT NULL,
    narrative_json     TEXT,
    prefetch_data_json TEXT NOT NULL DEFAULT '{}',
    corpus_meta_json   TEXT NOT NULL DEFAULT '[]',
    cost_json          TEXT NOT NULL DEFAULT '{}',
    stage1_raw         TEXT NOT NULL DEFAULT '',
    stage2_raw         TEXT NOT NULL DEFAULT ''
)
"""

_CREATE_RETRY_TABLE = """
CREATE TABLE IF NOT EXISTS gene_retry (
    gene               TEXT PRIMARY KEY,
    triggered_at       TEXT NOT NULL,
    entrez_id          TEXT,
    corpus_v1_size     INTEGER NOT NULL DEFAULT 0,
    corpus_v2_size     INTEGER NOT NULL DEFAULT 0,
    corpus_v2_new      INTEGER NOT NULL DEFAULT 0,
    n_disc_v1          INTEGER NOT NULL DEFAULT 0,
    n_disc_v2          INTEGER NOT NULL DEFAULT 0,
    stage1_raw_v2      TEXT NOT NULL DEFAULT '',
    cost_usd           REAL NOT NULL DEFAULT 0.0,
    note               TEXT NOT NULL DEFAULT ''
)
"""

# Output-side concordance flags (R1–R10). A denormalized projection of
# the deterministic detector in affinage/audit_rules.py — re-running
# scripts/detect_audit_flags.py recomputes this table from the DB. The
# web service reads it to render audit-flag chips + banners.
_CREATE_AUDIT_FLAG_TABLE = """
CREATE TABLE IF NOT EXISTS gene_audit_flag (
    gene               TEXT PRIMARY KEY,
    tier               TEXT NOT NULL,           -- e.g. '1_REWRITE'
    verdict            TEXT NOT NULL DEFAULT '',-- human-readable tier label
    subtype            TEXT NOT NULL DEFAULT '',-- alias_collision / paralog / etc.
    uniprot_band       TEXT NOT NULL DEFAULT '',-- empty / sparse / medium / rich
    rules_fired        TEXT NOT NULL DEFAULT '',-- ',' joined R-rule IDs
    issue              TEXT NOT NULL DEFAULT '' -- one-line diagnostic
)
"""

# Denormalized projection tables — derived from genes.narrative_json and
# genes.timeline_json by _reindex_gene_narrative_tables. Created here so
# every fresh DB (including variant DBs at results/cohort/) has these tables
# from the start and upsert_record fully populates them without silent-skip.

_CREATE_GENE_MECHANISTIC_NARRATIVE_TABLE = """
CREATE TABLE IF NOT EXISTS gene_mechanistic_narrative (
        gene TEXT PRIMARY KEY,
        mechanistic_narrative TEXT
    )
"""

_CREATE_GENE_DISCOVERY_TABLE = """
CREATE TABLE IF NOT EXISTS gene_discovery (
    gene TEXT, idx INT,
    year INT, finding TEXT, method TEXT, journal TEXT,
    confidence TEXT, confidence_rationale TEXT, is_preprint INT,
    PRIMARY KEY (gene, idx)
)
"""

_CREATE_GENE_DISCOVERY_YEAR_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_discovery_year ON gene_discovery(year)"
)
_CREATE_GENE_DISCOVERY_CONFIDENCE_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_discovery_confidence ON gene_discovery(confidence)"
)

_CREATE_DISCOVERY_PMID_TABLE = """
CREATE TABLE IF NOT EXISTS discovery_pmid (
    gene TEXT, idx INT, pmid TEXT,
    PRIMARY KEY (gene, idx, pmid)
)
"""

_CREATE_DISCOVERY_PMID_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_discovery_pmid_pmid ON discovery_pmid(pmid)"
)

_CREATE_GENE_TELEOLOGY_TABLE = """
CREATE TABLE IF NOT EXISTS gene_teleology (
    gene TEXT, step_idx INT,
    year INT, claim TEXT, evidence TEXT, confidence TEXT,
    PRIMARY KEY (gene, step_idx)
)
"""

_CREATE_GENE_TELEOLOGY_YEAR_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_teleology_year ON gene_teleology(year)"
)

_CREATE_TELEOLOGY_PMID_TABLE = """
CREATE TABLE IF NOT EXISTS teleology_pmid (
    gene TEXT, step_idx INT, pmid TEXT,
    PRIMARY KEY (gene, step_idx, pmid)
)
"""

_CREATE_TELEOLOGY_PMID_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_teleology_pmid_pmid ON teleology_pmid(pmid)"
)

_CREATE_TELEOLOGY_GAP_TABLE = """
CREATE TABLE IF NOT EXISTS teleology_gap (
    gene TEXT, step_idx INT, gap_idx INT, gap TEXT,
    PRIMARY KEY (gene, step_idx, gap_idx)
)
"""

_CREATE_GENE_TERM_TABLE = """
CREATE TABLE IF NOT EXISTS gene_term (
    gene TEXT, axis TEXT, term_id TEXT, term_label TEXT, support_count INT,
    PRIMARY KEY (gene, axis, term_id)
)
"""

_CREATE_GENE_TERM_TERM_INDEX = "CREATE INDEX IF NOT EXISTS ix_gene_term_term ON gene_term(term_id)"
_CREATE_GENE_TERM_AXIS_INDEX = "CREATE INDEX IF NOT EXISTS ix_gene_term_axis ON gene_term(axis)"

_CREATE_GENE_PARTNER_TABLE = """
CREATE TABLE IF NOT EXISTS gene_partner (
    gene TEXT, partner TEXT,
    PRIMARY KEY (gene, partner)
)
"""

_CREATE_GENE_PARTNER_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_partner_partner ON gene_partner(partner)"
)

_CREATE_GENE_COMPLEX_TABLE = """
CREATE TABLE IF NOT EXISTS gene_complex (
    gene TEXT, complex_name TEXT,
    PRIMARY KEY (gene, complex_name)
)
"""

_CREATE_GENE_COMPLEX_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_complex_name ON gene_complex(complex_name)"
)

_CREATE_GENE_CORPUS_PAPER_TABLE = """
CREATE TABLE IF NOT EXISTS gene_corpus_paper (
    gene TEXT, pmid TEXT,
    title TEXT, journal TEXT, year INT,
    citations INT, is_preprint INT,
    PRIMARY KEY (gene, pmid)
)
"""

_CREATE_GENE_CORPUS_PAPER_PMID_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_corpus_paper_pmid ON gene_corpus_paper(pmid)"
)
_CREATE_GENE_CORPUS_PAPER_CITATIONS_INDEX = (
    "CREATE INDEX IF NOT EXISTS ix_gene_corpus_paper_citations ON gene_corpus_paper(citations)"
)


_CREATE_GENE_MEMORIZATION_PROBE_TABLE = """
CREATE TABLE IF NOT EXISTS gene_memorization_probe (
    gene                          TEXT PRIMARY KEY,
    empty_corpus_refused          INTEGER,
    empty_corpus_narrative        TEXT,
    wrong_corpus_corpus_gene      TEXT,
    wrong_corpus_grounded_fraction REAL,
    run_date                      TEXT
)
"""


def init_db(db_path: Path = DB_PATH) -> None:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_path) as conn:
        conn.execute(_CREATE_TABLE)
        conn.execute(_CREATE_RETRY_TABLE)
        conn.execute(_CREATE_AUDIT_FLAG_TABLE)
        # Denormalized narrative projection tables (populated by upsert_record
        # via _reindex_gene_narrative_tables). IF NOT EXISTS makes this
        # idempotent on production DBs that already have them.
        conn.execute(_CREATE_GENE_MECHANISTIC_NARRATIVE_TABLE)
        conn.execute(_CREATE_GENE_DISCOVERY_TABLE)
        conn.execute(_CREATE_GENE_DISCOVERY_YEAR_INDEX)
        conn.execute(_CREATE_GENE_DISCOVERY_CONFIDENCE_INDEX)
        conn.execute(_CREATE_DISCOVERY_PMID_TABLE)
        conn.execute(_CREATE_DISCOVERY_PMID_INDEX)
        conn.execute(_CREATE_GENE_TELEOLOGY_TABLE)
        conn.execute(_CREATE_GENE_TELEOLOGY_YEAR_INDEX)
        conn.execute(_CREATE_TELEOLOGY_PMID_TABLE)
        conn.execute(_CREATE_TELEOLOGY_PMID_INDEX)
        conn.execute(_CREATE_TELEOLOGY_GAP_TABLE)
        conn.execute(_CREATE_GENE_TERM_TABLE)
        conn.execute(_CREATE_GENE_TERM_TERM_INDEX)
        conn.execute(_CREATE_GENE_TERM_AXIS_INDEX)
        conn.execute(_CREATE_GENE_PARTNER_TABLE)
        conn.execute(_CREATE_GENE_PARTNER_INDEX)
        conn.execute(_CREATE_GENE_COMPLEX_TABLE)
        conn.execute(_CREATE_GENE_COMPLEX_INDEX)
        conn.execute(_CREATE_GENE_CORPUS_PAPER_TABLE)
        conn.execute(_CREATE_GENE_CORPUS_PAPER_PMID_INDEX)
        conn.execute(_CREATE_GENE_CORPUS_PAPER_CITATIONS_INDEX)
        conn.execute(_CREATE_GENE_MEMORIZATION_PROBE_TABLE)


# Web-service projection tables — derived from genes.prefetch_data_json. The
# pipeline only writes the prefetch blob; the web service reads these flat
# tables, so freshly-built DBs (genome, ablation variants) must materialize
# them or gene pages/search/stats 500. Idempotent: drop + rebuild.
_CREATE_GENE_UNIPROT_TABLE = """
CREATE TABLE gene_uniprot (
    gene TEXT PRIMARY KEY,
    accession TEXT,
    full_name TEXT,
    length_aa INTEGER,
    mass_kda REAL,
    function_text TEXT,
    subcellular_location TEXT,
    url TEXT
)
"""

_CREATE_GENE_HGNC_ALIAS_TABLE = """
CREATE TABLE gene_hgnc_alias (
    gene TEXT,
    alias TEXT,
    kind TEXT
)
"""

_CREATE_GENE_OMIM_TABLE = """
CREATE TABLE gene_omim (
    gene TEXT,
    mim_id TEXT,
    title TEXT,
    url TEXT
)
"""


def _subcellular_to_str(val) -> str | None:
    if val is None or val == "" or val == []:
        return None
    if isinstance(val, str):
        return val
    if isinstance(val, list):
        parts = [str(x) for x in val if x]
        if all(isinstance(x, str) for x in val):
            return "; ".join(parts) or None
        return json.dumps(val)
    return json.dumps(val)


def materialize_web_projections(db_path: Path | str = DB_PATH) -> dict:
    """Build the web-service projection tables (gene_uniprot, gene_hgnc_alias,
    gene_omim) from genes.prefetch_data_json. Idempotent — drops and rebuilds all.

    Returns row counts {"gene_uniprot": n, "gene_hgnc_alias": n, "gene_omim": n}.
    """
    db_path = Path(db_path)
    n_uniprot = 0
    seen_alias: set[tuple[str, str, str]] = set()
    alias_rows: list[tuple[str, str, str]] = []
    omim_rows: list[tuple[str, str, str, str]] = []
    with sqlite3.connect(db_path) as conn:
        conn.execute("DROP TABLE IF EXISTS gene_uniprot")
        conn.execute("DROP TABLE IF EXISTS gene_hgnc_alias")
        conn.execute("DROP TABLE IF EXISTS gene_omim")
        conn.execute(_CREATE_GENE_UNIPROT_TABLE)
        conn.execute(_CREATE_GENE_HGNC_ALIAS_TABLE)
        conn.execute(_CREATE_GENE_OMIM_TABLE)
        rows = conn.execute("SELECT gene, prefetch_data_json FROM genes").fetchall()
        for gene, prefetch_json in rows:
            data = json.loads(prefetch_json or "{}")
            for entry in data.get("omim") or []:
                if isinstance(entry, dict):
                    omim_rows.append(
                        (gene, entry.get("mim_id"), entry.get("title"), entry.get("url"))
                    )
            up = data.get("uniprot") or {}
            if up:
                conn.execute(
                    "INSERT OR REPLACE INTO gene_uniprot VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                    (
                        gene,
                        up.get("accession"),
                        up.get("full_name"),
                        _as_int(up.get("length_aa")),
                        up.get("mass_kda"),
                        up.get("function"),  # web column: function_text
                        _subcellular_to_str(up.get("subcellular_location")),
                        up.get("url"),
                    ),
                )
                n_uniprot += 1
            hgnc = data.get("hgnc") or {}
            for kind, key in (("alias", "alias_symbol"), ("prev", "prev_symbol")):
                for sym in hgnc.get(key) or []:
                    sym = (sym or "").strip()
                    if not sym:
                        continue
                    k = (gene, sym, kind)
                    if k in seen_alias:
                        continue
                    seen_alias.add(k)
                    alias_rows.append(k)
        conn.executemany("INSERT INTO gene_hgnc_alias VALUES (?, ?, ?)", alias_rows)
        conn.executemany("INSERT INTO gene_omim VALUES (?, ?, ?, ?)", omim_rows)
        conn.commit()
    return {
        "gene_uniprot": n_uniprot,
        "gene_hgnc_alias": len(alias_rows),
        "gene_omim": len(omim_rows),
    }


def replace_audit_flags(rows: list[dict], db_path: Path = DB_PATH) -> None:
    """Replace the entire `gene_audit_flag` table with `rows`.

    Each row must have keys: gene, tier, verdict, subtype, uniprot_band,
    rules_fired, issue. Idempotent — call after re-running the deterministic
    detector to refresh the table.
    """
    with sqlite3.connect(db_path) as conn:
        conn.execute(_CREATE_AUDIT_FLAG_TABLE)
        conn.execute("DELETE FROM gene_audit_flag")
        conn.executemany(
            """
            INSERT INTO gene_audit_flag
                (gene, tier, verdict, subtype, uniprot_band, rules_fired, issue)
            VALUES (:gene, :tier, :verdict, :subtype, :uniprot_band, :rules_fired, :issue)
            """,
            rows,
        )
        conn.commit()


def upsert_memorization_probe(
    gene: str,
    ec_result: EmptyCorpusResult | None,
    wc_result: WrongCorpusResult | None,
    db_path: Path = DB_PATH,
) -> None:
    """Write one row per gene into gene_memorization_probe.

    ec_result: EmptyCorpusResult from run_empty_corpus_probe (may be None).
    wc_result: WrongCorpusResult from run_wrong_corpus_probe (may be None).
    Upserts idempotently; re-running overwrites the previous row.
    """
    import datetime

    run_date = datetime.datetime.utcnow().isoformat()
    ec_refused = (1 if ec_result.refused else 0) if ec_result is not None else None
    ec_narrative = ec_result.narrative if ec_result is not None else None
    wc_corpus_gene = wc_result.corpus_gene if wc_result is not None else None
    wc_fraction = wc_result.fraction_grounded if wc_result is not None else None

    with sqlite3.connect(db_path) as conn:
        conn.execute(_CREATE_GENE_MEMORIZATION_PROBE_TABLE)
        conn.execute(
            """
            INSERT OR REPLACE INTO gene_memorization_probe
                (gene, empty_corpus_refused, empty_corpus_narrative,
                 wrong_corpus_corpus_gene, wrong_corpus_grounded_fraction, run_date)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (gene, ec_refused, ec_narrative, wc_corpus_gene, wc_fraction, run_date),
        )


def upsert_retry(
    gene: str,
    triggered_at: str,
    entrez_id: str | None,
    corpus_v1_size: int,
    corpus_v2_size: int,
    corpus_v2_new: int,
    n_disc_v1: int,
    n_disc_v2: int,
    stage1_raw_v2: str,
    cost_usd: float,
    note: str = "",
    db_path: Path = DB_PATH,
) -> None:
    with sqlite3.connect(db_path) as conn:
        conn.execute(
            """
            INSERT OR REPLACE INTO gene_retry
              (gene, triggered_at, entrez_id, corpus_v1_size, corpus_v2_size,
               corpus_v2_new, n_disc_v1, n_disc_v2, stage1_raw_v2, cost_usd, note)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                gene,
                triggered_at,
                entrez_id,
                corpus_v1_size,
                corpus_v2_size,
                corpus_v2_new,
                n_disc_v1,
                n_disc_v2,
                stage1_raw_v2,
                cost_usd,
                note,
            ),
        )


def has_retry(gene: str, db_path: Path = DB_PATH) -> bool:
    with sqlite3.connect(db_path) as conn:
        row = conn.execute("SELECT 1 FROM gene_retry WHERE gene = ?", (gene,)).fetchone()
    return row is not None


def _as_int(x):
    if x is None:
        return None
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def _as_bool_int(x):
    if x is None:
        return None
    return 1 if x else 0


def _reindex_gene_narrative_tables(conn: sqlite3.Connection, record: GeneRecord) -> None:
    """Repopulate the denormalized per-gene tables that derive from
    narrative, timeline, mechanism_profile, and corpus_meta.

    Called by `upsert_record` so retries (R1, Round 2, etc.) keep these
    tables in sync with `genes.narrative_json`. Tables sourced from
    `prefetch_data` (`gene_uniprot`, `gene_depmap`, etc.) are NOT touched
    here — those are preserved verbatim across retries.
    """
    gene = record.gene
    data = record.model_dump()
    timeline = data.get("timeline") or {}
    narrative = data.get("narrative") or {}
    corpus = data.get("corpus_meta") or []

    # Delete prior rows for this gene from every table we'll repopulate.
    for tbl in (
        "gene_mechanistic_narrative",
        "gene_discovery",
        "discovery_pmid",
        "gene_teleology",
        "teleology_pmid",
        "teleology_gap",
        "gene_term",
        "gene_partner",
        "gene_complex",
        "gene_corpus_paper",
    ):
        try:
            conn.execute(f"DELETE FROM {tbl} WHERE gene = ?", (gene,))
        except sqlite3.OperationalError:
            # Defensive: init_db creates all these tables, so this branch
            # should never trigger in normal operation. Kept as a safety net
            # for any future tables added to the delete loop before init_db
            # is updated to match.
            pass

    # gene_mechanistic_narrative — denormalized projection of
    # narrative.mechanistic_narrative (the consensus paragraph).
    nar = (narrative or {}).get("mechanistic_narrative") if narrative else None
    if nar:
        try:
            conn.execute(
                "INSERT OR REPLACE INTO gene_mechanistic_narrative VALUES (?, ?)",
                (gene, nar),
            )
        except sqlite3.OperationalError:
            pass

    # gene_discovery + discovery_pmid
    for idx, d in enumerate(timeline.get("discoveries") or []):
        try:
            conn.execute(
                "INSERT OR IGNORE INTO gene_discovery VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    gene,
                    idx,
                    _as_int(d.get("year")),
                    d.get("finding") or "",
                    d.get("method") or "",
                    d.get("journal") or "",
                    d.get("confidence") or "",
                    d.get("confidence_rationale") or "",
                    _as_bool_int(d.get("is_preprint")),
                ),
            )
        except sqlite3.OperationalError:
            pass
        for pmid in d.get("pmids") or []:
            if pmid:
                try:
                    conn.execute(
                        "INSERT OR IGNORE INTO discovery_pmid VALUES (?, ?, ?)",
                        (gene, idx, str(pmid)),
                    )
                except sqlite3.OperationalError:
                    pass

    # gene_teleology + teleology_pmid + teleology_gap
    for step_idx, s in enumerate((narrative or {}).get("teleology") or []):
        try:
            conn.execute(
                "INSERT OR IGNORE INTO gene_teleology VALUES (?, ?, ?, ?, ?, ?)",
                (
                    gene,
                    step_idx,
                    _as_int(s.get("year")),
                    s.get("claim") or "",
                    s.get("evidence") or "",
                    s.get("confidence") or "",
                ),
            )
        except sqlite3.OperationalError:
            pass
        for pmid in s.get("pmids") or []:
            if pmid:
                try:
                    conn.execute(
                        "INSERT OR IGNORE INTO teleology_pmid VALUES (?, ?, ?)",
                        (gene, step_idx, str(pmid)),
                    )
                except sqlite3.OperationalError:
                    pass
        for gap_idx, g in enumerate(s.get("gaps") or []):
            if g:
                try:
                    conn.execute(
                        "INSERT OR IGNORE INTO teleology_gap VALUES (?, ?, ?, ?)",
                        (gene, step_idx, gap_idx, g),
                    )
                except sqlite3.OperationalError:
                    pass

    # gene_term, gene_partner, gene_complex (from narrative.mechanism_profile)
    profile = (narrative or {}).get("mechanism_profile") or {}
    for axis in ("molecular_activity", "localization", "pathway"):
        for term in profile.get(axis) or []:
            tid = term.get("term_id")
            if not tid:
                continue
            try:
                conn.execute(
                    "INSERT OR IGNORE INTO gene_term VALUES (?, ?, ?, ?, ?)",
                    (
                        gene,
                        axis,
                        tid,
                        term.get("term_label") or "",
                        len(term.get("supporting_discovery_ids") or []),
                    ),
                )
            except sqlite3.OperationalError:
                pass
    for p in profile.get("partners") or []:
        p = (p or "").strip().upper()
        if p:
            try:
                conn.execute("INSERT OR IGNORE INTO gene_partner VALUES (?, ?)", (gene, p))
            except sqlite3.OperationalError:
                pass
    for c in profile.get("complexes") or []:
        c = (c or "").strip()
        if c:
            try:
                conn.execute("INSERT OR IGNORE INTO gene_complex VALUES (?, ?)", (gene, c))
            except sqlite3.OperationalError:
                pass

    # gene_corpus_paper (from corpus_meta).
    #
    # Field-name reconciliation: the corpus_meta blob (written by Stage 0
    # via affinage/pubmed.py) stores `date` / `source` / `citation_count`,
    # but the projection columns are named `year` / `journal` / `citations`.
    # Accept both aliases so this projector survives across pipeline-output
    # naming evolutions. INSERT OR REPLACE rather than IGNORE so re-runs
    # actually refresh stale rows.
    for entry in corpus:
        pmid = entry.get("pmid") or entry.get("PMID")
        if not pmid:
            continue
        # Year: prefer explicit `year`, else first-four-digit prefix of `date`
        # (handles "2009", "2009-04-15", "2009 Apr 15", etc.).
        year_raw = entry.get("year")
        if year_raw is None:
            date_str = str(entry.get("date") or "").strip()
            year_raw = date_str[:4] if date_str[:4].isdigit() else None
        try:
            conn.execute(
                "INSERT OR REPLACE INTO gene_corpus_paper VALUES (?, ?, ?, ?, ?, ?, ?)",
                (
                    gene,
                    str(pmid),
                    entry.get("title") or "",
                    entry.get("journal") or entry.get("source") or "",
                    _as_int(year_raw),
                    _as_int(entry.get("citations") or entry.get("citation_count")),
                    _as_bool_int(entry.get("is_preprint")),
                ),
            )
        except sqlite3.OperationalError:
            pass


def upsert_record(record: GeneRecord, db_path: Path = DB_PATH) -> None:
    data = record.model_dump()
    with sqlite3.connect(db_path) as conn:
        conn.execute(
            """
            INSERT OR REPLACE INTO genes
              (gene, run_date, n_discoveries, total_usd,
               timeline_json, narrative_json, prefetch_data_json,
               corpus_meta_json, cost_json, stage1_raw, stage2_raw)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                record.gene,
                record.run_date,
                len(record.timeline.discoveries),
                record.cost.get("total_usd", 0.0),
                json.dumps(data["timeline"]),
                json.dumps(data["narrative"]) if data["narrative"] is not None else None,
                json.dumps(data["prefetch_data"]),
                json.dumps(data["corpus_meta"]),
                json.dumps(data["cost"]),
                record.stage1_raw,
                record.stage2_raw,
            ),
        )
        # Keep denormalized tables in sync with the JSON blobs we just wrote.
        _reindex_gene_narrative_tables(conn, record)


def get_record(gene: str, db_path: Path = DB_PATH) -> GeneRecord | None:
    gene = gene.upper()
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        row = conn.execute("SELECT * FROM genes WHERE gene = ?", (gene,)).fetchone()
    if row is None:
        return None
    return _row_to_record(row)


def get_all_records(db_path: Path = DB_PATH) -> list[GeneRecord]:
    with sqlite3.connect(db_path) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute("SELECT * FROM genes ORDER BY gene").fetchall()
    return [_row_to_record(r) for r in rows]


def _row_to_record(row: sqlite3.Row) -> GeneRecord:
    return GeneRecord.model_validate(
        {
            "gene": row["gene"],
            "run_date": row["run_date"],
            "timeline": json.loads(row["timeline_json"]),
            "narrative": json.loads(row["narrative_json"]) if row["narrative_json"] else None,
            "prefetch_data": json.loads(row["prefetch_data_json"]),
            "corpus_meta": json.loads(row["corpus_meta_json"]),
            "cost": json.loads(row["cost_json"]),
            "stage1_raw": row["stage1_raw"] or "",
            "stage2_raw": row["stage2_raw"] or "",
        }
    )
