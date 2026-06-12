"""Single source of UniProt function text from an annotation DB.

Why a shared helper: the denormalized ``gene_uniprot.function_text`` table exists
on only some DBs, while every freshly-built DB (genome, ablation variants, cohort)
carries the same text in ``genes.prefetch_data_json`` (``uniprot.function``). All
consumers (pairwise eval, figure export, audit) read it the same way so the
eval/figure pipeline behaves identically on any DB. Table preferred, blob fallback.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path


def load_uniprot_function_text(db_path: Path | str, min_len: int = 1) -> dict[str, str]:
    """Return {gene: function_text} for genes whose UniProt function text is >= min_len.

    Tries ``gene_uniprot.function_text`` first; falls back to
    ``genes.prefetch_data_json -> uniprot.function`` when that table is absent OR
    empty (e.g. mid-rebuild by materialize_web_projections) — never returns an
    empty dict just because the denormalized table happens to be unpopulated.
    """
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        try:
            rows = con.execute(
                "SELECT gene, function_text FROM gene_uniprot "
                "WHERE function_text IS NOT NULL AND length(function_text) >= ?",
                (min_len,),
            ).fetchall()
            if rows:
                return {g: t for g, t in rows}
        except sqlite3.OperationalError:
            pass
        out: dict[str, str] = {}
        try:
            rows = con.execute(
                "SELECT gene, prefetch_data_json FROM genes WHERE prefetch_data_json IS NOT NULL"
            ).fetchall()
        except sqlite3.OperationalError:
            return out
        for gene, pj in rows:
            try:
                fn = ((json.loads(pj) or {}).get("uniprot") or {}).get("function") or ""
            except (json.JSONDecodeError, TypeError):
                continue
            if len(fn) >= min_len:
                out[gene] = fn
        return out
    finally:
        con.close()
