#!/usr/bin/env python3
"""Rebuild derived index tables from raw JSON columns in results/affinage.db.

PURE MATERIALIZATION — reads the `genes` table (source of truth) and populates
a set of normalized tables derived from timeline_json, narrative_json,
prefetch_data_json, corpus_meta_json, and cost_json. Never touches the source
`genes` table. Idempotent: drops and recreates all derived tables on each run.

Safe to re-run any time the underlying JSON schema changes — just update this
script to match and regenerate.

Usage:
  python scripts/rebuild_indexes.py
  python scripts/rebuild_indexes.py --db results/affinage.db
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

DEFAULT_DB = Path(__file__).parent.parent / "results" / "affinage.db"


DDL = """
-- Mechanism profile (Stage 2 controlled slots)
DROP TABLE IF EXISTS gene_term;
DROP TABLE IF EXISTS gene_partner;
DROP TABLE IF EXISTS gene_complex;

CREATE TABLE gene_term (
    gene TEXT, axis TEXT, term_id TEXT, term_label TEXT, support_count INT,
    PRIMARY KEY (gene, axis, term_id)
);
CREATE INDEX ix_gene_term_term ON gene_term(term_id);
CREATE INDEX ix_gene_term_axis ON gene_term(axis);

CREATE TABLE gene_partner (
    gene TEXT, partner TEXT,
    PRIMARY KEY (gene, partner)
);
CREATE INDEX ix_gene_partner_partner ON gene_partner(partner);

CREATE TABLE gene_complex (
    gene TEXT, complex_name TEXT,
    PRIMARY KEY (gene, complex_name)
);
CREATE INDEX ix_gene_complex_name ON gene_complex(complex_name);

-- Stage 1 Timeline
DROP TABLE IF EXISTS gene_discovery;
DROP TABLE IF EXISTS discovery_pmid;

CREATE TABLE gene_discovery (
    gene TEXT, idx INT,
    year INT, finding TEXT, method TEXT, journal TEXT,
    confidence TEXT, confidence_rationale TEXT, is_preprint INT,
    PRIMARY KEY (gene, idx)
);
CREATE INDEX ix_gene_discovery_year ON gene_discovery(year);
CREATE INDEX ix_gene_discovery_confidence ON gene_discovery(confidence);

CREATE TABLE discovery_pmid (
    gene TEXT, idx INT, pmid TEXT,
    PRIMARY KEY (gene, idx, pmid)
);
CREATE INDEX ix_discovery_pmid_pmid ON discovery_pmid(pmid);

-- Stage 2 Narrative (teleology)
DROP TABLE IF EXISTS gene_teleology;
DROP TABLE IF EXISTS teleology_pmid;
DROP TABLE IF EXISTS teleology_gap;

CREATE TABLE gene_teleology (
    gene TEXT, step_idx INT,
    year INT, claim TEXT, evidence TEXT, confidence TEXT,
    PRIMARY KEY (gene, step_idx)
);
CREATE INDEX ix_gene_teleology_year ON gene_teleology(year);

CREATE TABLE teleology_pmid (
    gene TEXT, step_idx INT, pmid TEXT,
    PRIMARY KEY (gene, step_idx, pmid)
);
CREATE INDEX ix_teleology_pmid_pmid ON teleology_pmid(pmid);

CREATE TABLE teleology_gap (
    gene TEXT, step_idx INT, gap_idx INT, gap TEXT,
    PRIMARY KEY (gene, step_idx, gap_idx)
);

-- Stage 2 open_model (one row per gene, flat for easy joining)
DROP TABLE IF EXISTS gene_open_model;
CREATE TABLE gene_open_model (gene TEXT PRIMARY KEY, open_model TEXT);

-- Corpus metadata (papers actually passed to Stage 1)
DROP TABLE IF EXISTS gene_corpus_paper;
CREATE TABLE gene_corpus_paper (
    gene TEXT, pmid TEXT,
    title TEXT, journal TEXT, year INT,
    citations INT, is_preprint INT,
    PRIMARY KEY (gene, pmid)
);
CREATE INDEX ix_gene_corpus_paper_pmid ON gene_corpus_paper(pmid);
CREATE INDEX ix_gene_corpus_paper_citations ON gene_corpus_paper(citations);

-- Prefetch — UniProt
DROP TABLE IF EXISTS gene_uniprot;
DROP TABLE IF EXISTS gene_uniprot_alias;
CREATE TABLE gene_uniprot (
    gene TEXT PRIMARY KEY,
    accession TEXT, full_name TEXT, length_aa INT, mass_kda REAL,
    function_text TEXT, subcellular_location TEXT, url TEXT
);
CREATE TABLE gene_uniprot_alias (gene TEXT, alias TEXT, PRIMARY KEY (gene, alias));

-- Prefetch — DepMap
DROP TABLE IF EXISTS gene_depmap;
CREATE TABLE gene_depmap (
    gene TEXT PRIMARY KEY,
    has_data INT, classification TEXT, is_common_essential INT,
    n_dependent_lines INT, n_total_lines INT, dependency_fraction REAL,
    resolved_as TEXT, release TEXT, url TEXT
);
CREATE INDEX ix_gene_depmap_classification ON gene_depmap(classification);

-- Prefetch — OpenCell
DROP TABLE IF EXISTS gene_opencell;
DROP TABLE IF EXISTS gene_opencell_localization;
DROP TABLE IF EXISTS gene_opencell_interactor;
CREATE TABLE gene_opencell (
    gene TEXT PRIMARY KEY,
    profiled INT, resolved_as TEXT, ensg_id TEXT, cell_line_id TEXT,
    total_profiled INT, url TEXT
);
CREATE TABLE gene_opencell_localization (
    gene TEXT, compartment TEXT, grade INT,
    PRIMARY KEY (gene, compartment)
);
CREATE TABLE gene_opencell_interactor (
    gene TEXT, interactor TEXT, stoichiometry REAL,
    PRIMARY KEY (gene, interactor)
);
CREATE INDEX ix_gene_opencell_interactor_interactor ON gene_opencell_interactor(interactor);

-- Prefetch — OMIM
DROP TABLE IF EXISTS gene_omim;
CREATE TABLE gene_omim (
    gene TEXT, mim_id TEXT, title TEXT, url TEXT,
    PRIMARY KEY (gene, mim_id)
);

-- Prefetch — HPA
DROP TABLE IF EXISTS gene_hpa;
DROP TABLE IF EXISTS gene_hpa_location;
DROP TABLE IF EXISTS gene_hpa_driving_tissue;
CREATE TABLE gene_hpa (
    gene TEXT PRIMARY KEY,
    profiled INT, reliability TEXT,
    tissue_specificity TEXT, tissue_distribution TEXT,
    resolved_as TEXT, url TEXT
);
CREATE TABLE gene_hpa_location (
    gene TEXT, location TEXT, reliability TEXT,
    PRIMARY KEY (gene, location)
);
CREATE TABLE gene_hpa_driving_tissue (
    gene TEXT, tissue TEXT, ntpm REAL,
    PRIMARY KEY (gene, tissue)
);

-- Prefetch — HGNC
DROP TABLE IF EXISTS gene_hgnc_alias;
CREATE TABLE gene_hgnc_alias (
    gene TEXT, alias TEXT, kind TEXT,  -- 'alias_symbol' | 'prev_symbol'
    PRIMARY KEY (gene, alias, kind)
);

-- Prefetch — AlphaFold
DROP TABLE IF EXISTS gene_alphafold;
DROP TABLE IF EXISTS gene_alphafold_domain;
CREATE TABLE gene_alphafold (
    gene TEXT PRIMARY KEY,
    accession TEXT, plddt_mean REAL,
    viewer_url TEXT, model_url TEXT, pae_url TEXT
);
CREATE TABLE gene_alphafold_domain (
    gene TEXT, domain_idx INT,
    cath_id TEXT, chopping TEXT, consensus_level TEXT,
    plddt REAL, start_res INT, end_res INT,
    PRIMARY KEY (gene, domain_idx)
);

-- Prefetch — Mouse models / Sequence (flat one-to-one)
DROP TABLE IF EXISTS gene_mouse_model;
DROP TABLE IF EXISTS gene_sequence;
CREATE TABLE gene_mouse_model (gene TEXT PRIMARY KEY, mgi_url TEXT, jax_strain_url TEXT);
CREATE TABLE gene_sequence (
    gene TEXT PRIMARY KEY,
    accession TEXT, fasta_url TEXT, uniprot_url TEXT, alphafold_viewer_url TEXT
);

-- Cost (per-gene)
DROP TABLE IF EXISTS gene_cost;
CREATE TABLE gene_cost (
    gene TEXT PRIMARY KEY,
    stage1_model TEXT, stage1_input_tokens INT, stage1_output_tokens INT, stage1_usd REAL,
    stage2_model TEXT, stage2_input_tokens INT, stage2_output_tokens INT, stage2_usd REAL,
    total_usd REAL,
    stage1_batch_id TEXT, stage2_batch_id TEXT
);
"""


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


def _parse_json_col(raw: str | None, gene: str, col: str):
    if not raw:
        return None
    try:
        return json.loads(raw)
    except Exception as e:
        print(f"  WARN: {gene}: {col} parse failed ({e})", file=sys.stderr)
        return None


# ---------------------------------------------------------------------------
# Per-JSON normalizers
# ---------------------------------------------------------------------------

def _norm_mechanism_profile(gene: str, narrative: dict, out: dict):
    profile = narrative.get("mechanism_profile") or {}
    for axis in ("molecular_activity", "localization", "pathway"):
        for term in profile.get(axis) or []:
            tid = term.get("term_id")
            if not tid:
                continue
            out["gene_term"].append((
                gene, axis, tid, term.get("term_label") or "",
                len(term.get("supporting_discovery_ids") or []),
            ))
    for p in profile.get("partners") or []:
        p = (p or "").strip().upper()
        if p:
            out["gene_partner"].append((gene, p))
    for c in profile.get("complexes") or []:
        c = (c or "").strip()
        if c:
            out["gene_complex"].append((gene, c))


def _norm_timeline(gene: str, timeline: dict, out: dict):
    for idx, d in enumerate(timeline.get("discoveries") or []):
        out["gene_discovery"].append((
            gene, idx,
            _as_int(d.get("year")),
            d.get("finding") or "",
            d.get("method") or "",
            d.get("journal") or "",
            d.get("confidence") or "",
            d.get("confidence_rationale") or "",
            _as_bool_int(d.get("is_preprint")),
        ))
        for pmid in d.get("pmids") or []:
            if pmid:
                out["discovery_pmid"].append((gene, idx, str(pmid)))


def _norm_narrative(gene: str, narrative: dict, out: dict):
    om = narrative.get("open_model")
    if om:
        out["gene_open_model"].append((gene, om))
    for step_idx, s in enumerate(narrative.get("teleology") or []):
        out["gene_teleology"].append((
            gene, step_idx,
            _as_int(s.get("year")),
            s.get("claim") or "",
            s.get("evidence") or "",
            s.get("confidence") or "",
        ))
        for pmid in s.get("pmids") or []:
            if pmid:
                out["teleology_pmid"].append((gene, step_idx, str(pmid)))
        for gap_idx, g in enumerate(s.get("gaps") or []):
            if g:
                out["teleology_gap"].append((gene, step_idx, gap_idx, g))


def _norm_corpus(gene: str, corpus: list, out: dict):
    for entry in corpus or []:
        pmid = entry.get("pmid") or entry.get("PMID")
        if not pmid:
            continue
        out["gene_corpus_paper"].append((
            gene, str(pmid),
            entry.get("title") or "",
            entry.get("journal") or "",
            _as_int(entry.get("year")),
            _as_int(entry.get("citations")),
            _as_bool_int(entry.get("is_preprint")),
        ))


def _norm_prefetch(gene: str, pre: dict, out: dict):
    # UniProt
    up = pre.get("uniprot") or {}
    if up:
        out["gene_uniprot"].append((
            gene,
            up.get("accession") or "",
            up.get("full_name") or "",
            _as_int(up.get("length_aa")),
            up.get("mass_kda"),
            up.get("function") or "",
            up.get("subcellular_location") or "",
            up.get("url") or "",
        ))
        for a in up.get("aliases") or []:
            if a:
                out["gene_uniprot_alias"].append((gene, a))

    # DepMap
    dm = pre.get("depmap") or {}
    if dm:
        out["gene_depmap"].append((
            gene,
            _as_bool_int(dm.get("has_data")),
            dm.get("classification") or "",
            _as_bool_int(dm.get("is_common_essential")),
            _as_int(dm.get("n_dependent_lines")),
            _as_int(dm.get("n_total_lines")),
            dm.get("dependency_fraction"),
            dm.get("resolved_as") or "",
            dm.get("release") or "",
            dm.get("url") or "",
        ))

    # OpenCell
    oc = pre.get("opencell") or {}
    if oc:
        out["gene_opencell"].append((
            gene,
            _as_bool_int(oc.get("profiled")),
            oc.get("resolved_as") or "",
            oc.get("ensg_id") or "",
            oc.get("cell_line_id") or "",
            _as_int(oc.get("total_profiled")),
            oc.get("url") or "",
        ))
        for loc in oc.get("localizations") or []:
            comp = loc.get("compartment")
            if comp:
                out["gene_opencell_localization"].append((
                    gene, comp, _as_int(loc.get("grade")),
                ))
        for i in oc.get("interactors") or []:
            ig = i.get("gene")
            if ig:
                out["gene_opencell_interactor"].append((
                    gene, ig.upper(), i.get("stoichiometry"),
                ))

    # OMIM
    for entry in pre.get("omim") or []:
        mim = entry.get("mim_id")
        if mim:
            out["gene_omim"].append((
                gene, str(mim), entry.get("title") or "", entry.get("url") or "",
            ))

    # HPA
    hpa = pre.get("hpa") or {}
    if hpa:
        out["gene_hpa"].append((
            gene,
            _as_bool_int(hpa.get("profiled")),
            hpa.get("reliability") or "",
            hpa.get("tissue_specificity") or "",
            hpa.get("tissue_distribution") or "",
            hpa.get("resolved_as") or "",
            hpa.get("url") or "",
        ))
        for loc in hpa.get("locations") or []:
            location = loc.get("location")
            if location:
                out["gene_hpa_location"].append((
                    gene, location, loc.get("reliability") or "",
                ))
        for t in hpa.get("driving_tissues") or []:
            tissue = t.get("tissue")
            if tissue:
                out["gene_hpa_driving_tissue"].append((gene, tissue, t.get("ntpm")))

    # HGNC aliases
    hgnc = pre.get("hgnc") or {}
    for kind in ("alias_symbol", "prev_symbol"):
        for a in hgnc.get(kind) or []:
            if a:
                out["gene_hgnc_alias"].append((gene, a, kind))

    # AlphaFold
    af = pre.get("alphafold") or {}
    if af:
        out["gene_alphafold"].append((
            gene,
            af.get("accession") or "",
            af.get("plddt_mean"),
            af.get("viewer_url") or "",
            af.get("model_url") or "",
            af.get("pae_url") or "",
        ))
        for di, dom in enumerate(af.get("domains") or []):
            out["gene_alphafold_domain"].append((
                gene, di,
                dom.get("cath_id") or "",
                dom.get("chopping") or "",
                dom.get("consensus_level") or "",
                dom.get("plddt"),
                _as_int(dom.get("start")),
                _as_int(dom.get("end")),
            ))

    # Mouse models
    mm = pre.get("mouse_models") or {}
    if mm:
        out["gene_mouse_model"].append((
            gene, mm.get("mgi_url") or "", mm.get("jax_strain_url") or "",
        ))

    # Sequence
    seq = pre.get("sequence") or {}
    if seq:
        out["gene_sequence"].append((
            gene,
            seq.get("accession") or "",
            seq.get("fasta_url") or "",
            seq.get("uniprot_url") or "",
            seq.get("alphafold_viewer_url") or "",
        ))


def _norm_cost(gene: str, cost: dict, out: dict):
    s1 = cost.get("stage1") or {}
    s2 = cost.get("stage2") or {}
    out["gene_cost"].append((
        gene,
        s1.get("model") or "",
        _as_int(s1.get("input_tokens")),
        _as_int(s1.get("output_tokens")),
        s1.get("usd"),
        s2.get("model") or "",
        _as_int(s2.get("input_tokens")),
        _as_int(s2.get("output_tokens")),
        s2.get("usd"),
        cost.get("total_usd"),
        cost.get("stage1_batch_id") or "",
        cost.get("stage2_batch_id") or "",
    ))


# ---------------------------------------------------------------------------
# Insert maps
# ---------------------------------------------------------------------------

INSERTS = {
    "gene_term": "INSERT OR IGNORE INTO gene_term(gene, axis, term_id, term_label, support_count) VALUES (?, ?, ?, ?, ?)",
    "gene_partner": "INSERT OR IGNORE INTO gene_partner(gene, partner) VALUES (?, ?)",
    "gene_complex": "INSERT OR IGNORE INTO gene_complex(gene, complex_name) VALUES (?, ?)",
    "gene_discovery": "INSERT OR IGNORE INTO gene_discovery VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
    "discovery_pmid": "INSERT OR IGNORE INTO discovery_pmid VALUES (?, ?, ?)",
    "gene_open_model": "INSERT OR IGNORE INTO gene_open_model VALUES (?, ?)",
    "gene_teleology": "INSERT OR IGNORE INTO gene_teleology VALUES (?, ?, ?, ?, ?, ?)",
    "teleology_pmid": "INSERT OR IGNORE INTO teleology_pmid VALUES (?, ?, ?)",
    "teleology_gap": "INSERT OR IGNORE INTO teleology_gap VALUES (?, ?, ?, ?)",
    "gene_corpus_paper": "INSERT OR IGNORE INTO gene_corpus_paper VALUES (?, ?, ?, ?, ?, ?, ?)",
    "gene_uniprot": "INSERT OR IGNORE INTO gene_uniprot VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
    "gene_uniprot_alias": "INSERT OR IGNORE INTO gene_uniprot_alias VALUES (?, ?)",
    "gene_depmap": "INSERT OR IGNORE INTO gene_depmap VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
    "gene_opencell": "INSERT OR IGNORE INTO gene_opencell VALUES (?, ?, ?, ?, ?, ?, ?)",
    "gene_opencell_localization": "INSERT OR IGNORE INTO gene_opencell_localization VALUES (?, ?, ?)",
    "gene_opencell_interactor": "INSERT OR IGNORE INTO gene_opencell_interactor VALUES (?, ?, ?)",
    "gene_omim": "INSERT OR IGNORE INTO gene_omim VALUES (?, ?, ?, ?)",
    "gene_hpa": "INSERT OR IGNORE INTO gene_hpa VALUES (?, ?, ?, ?, ?, ?, ?)",
    "gene_hpa_location": "INSERT OR IGNORE INTO gene_hpa_location VALUES (?, ?, ?)",
    "gene_hpa_driving_tissue": "INSERT OR IGNORE INTO gene_hpa_driving_tissue VALUES (?, ?, ?)",
    "gene_hgnc_alias": "INSERT OR IGNORE INTO gene_hgnc_alias VALUES (?, ?, ?)",
    "gene_alphafold": "INSERT OR IGNORE INTO gene_alphafold VALUES (?, ?, ?, ?, ?, ?)",
    "gene_alphafold_domain": "INSERT OR IGNORE INTO gene_alphafold_domain VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
    "gene_mouse_model": "INSERT OR IGNORE INTO gene_mouse_model VALUES (?, ?, ?)",
    "gene_sequence": "INSERT OR IGNORE INTO gene_sequence VALUES (?, ?, ?, ?, ?)",
    "gene_cost": "INSERT OR IGNORE INTO gene_cost VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
}


def rebuild(db_path: Path) -> None:
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    cur.executescript(DDL)

    rows = cur.execute(
        "SELECT gene, timeline_json, narrative_json, prefetch_data_json, corpus_meta_json, cost_json "
        "FROM genes"
    ).fetchall()

    out: dict[str, list[tuple]] = {k: [] for k in INSERTS}

    for gene, tj, nj, pj, cj, costj in rows:
        tl = _parse_json_col(tj, gene, "timeline_json")
        nr = _parse_json_col(nj, gene, "narrative_json")
        pf = _parse_json_col(pj, gene, "prefetch_data_json")
        corp = _parse_json_col(cj, gene, "corpus_meta_json")
        cost = _parse_json_col(costj, gene, "cost_json")

        if tl:
            _norm_timeline(gene, tl, out)
        if nr:
            _norm_mechanism_profile(gene, nr, out)
            _norm_narrative(gene, nr, out)
        if corp:
            _norm_corpus(gene, corp, out)
        if pf:
            _norm_prefetch(gene, pf, out)
        if cost:
            _norm_cost(gene, cost, out)

    for name, sql in INSERTS.items():
        if out[name]:
            cur.executemany(sql, out[name])

    con.commit()

    # ---- Summary ----
    print(f"Source: {len(rows)} genes in `genes` table\n")
    print("Derived tables:")
    col_w = max(len(n) for n in INSERTS)
    for name in INSERTS:
        n = cur.execute(f"SELECT COUNT(*) FROM {name}").fetchone()[0]
        print(f"  {name.ljust(col_w)}  {n:>7} rows")

    con.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    args = parser.parse_args()
    if not args.db.exists():
        sys.exit(f"DB not found: {args.db}")
    rebuild(args.db)


if __name__ == "__main__":
    main()
