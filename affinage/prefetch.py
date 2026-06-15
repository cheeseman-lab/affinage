"""Pre-fetch DepMap, OpenCell, and OMIM context for gene annotation.

Downloads data files once, caches to .cache/ on disk, and loads into
an in-memory run cache. Subsequent runs reuse disk cache automatically.
"""

from __future__ import annotations

import csv
import io
import logging
import os
import zipfile
from pathlib import Path

import requests

from ._ncbi import throttle as _ncbi_sleep  # shared global throttle

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Data source URLs
# ---------------------------------------------------------------------------

# Disk cache directory — download once, reuse on subsequent runs
CACHE_DIR = Path(__file__).parent.parent / ".cache"

# Pre-computed gene summary from scripts/build_depmap_summary.py
DEPMAP_SUMMARY_PATH = CACHE_DIR / "depmap_gene_summary.csv"

# OpenCell (Cho et al. 2022 Cell) — GitHub-hosted CSVs (~100KB + ~600KB)
OC_LOCALIZATION_URL = (
    "https://raw.githubusercontent.com/czbiohub-sf/2021-opencell-figures"
    "/master/data/2021-09-29-public-annotations-flat.csv"
)
OC_INTERACTOME_URL = (
    "https://raw.githubusercontent.com/czbiohub-sf/2021-opencell-figures"
    "/master/data/ppi_analysis/clustering/oc_interactions_stoich_weighted.csv"
)
OC_TOTAL_PROTEINS = 1310  # proteins profiled in OpenCell
# OpenCell /api/lines returns all tagged cell lines. We use it to map
# gene symbol → cell_line_id so the viewer can link to /target/CID{id:06d},
# which is the SPA's real target-detail route. The other public endpoints
# (/gene/:ensg, /search/:term) route to less-populated pages.
OC_LINES_API_URL = "https://opencell.sf.czbiohub.org/api/lines"

# Human Protein Atlas — full proteinatlas TSV (subcellular + RNA tissue specificity + synonyms)
HPA_FULL_URL = "https://www.proteinatlas.org/download/proteinatlas.tsv.zip"

# NCBI E-utilities — OMIM gene lookup (free, no key required; 3 req/s limit)
NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

# HGNC REST API — gene aliases and previous symbols (free, no auth)
HGNC_FETCH_URL = "https://rest.genenames.org/fetch/symbol/{symbol}"

# UniProt REST API — reviewed human entries (free, no auth).
# Note: `gene_exact:` matches against ANY gene-name field (primary symbol AND
# synonyms / alternative names). With size=1 this returns the first hit, which
# can be a different gene whose synonym list contains our query (e.g.
# "PMP22" search → PXMP2 because PXMP2's synonyms include "PMP22"). We widen
# the result set and post-filter for the entry whose **primary** geneName
# equals the queried symbol; only fall back to the first result if no entry
# has the symbol as primary.
UNIPROT_SEARCH_URL = (
    "https://rest.uniprot.org/uniprotkb/search"
    "?query=gene_exact:{gene}+AND+organism_id:9606+AND+reviewed:true"
    "&fields=accession,gene_names,protein_name,length,mass,cc_function,cc_subcellular_location"
    "&format=json&size=10"
)


def _pick_primary_match(results: list[dict], gene: str) -> dict | None:
    """Return the result whose primary geneName.value matches `gene`.

    UniProt's gene_exact filter matches synonyms too, so the first hit can be
    a different gene with our query as one of its synonyms. Iterate the result
    set and prefer entries where `genes[*].geneName.value == gene` (primary
    symbol). Fall back to the first result if no entry has it as primary.
    """
    if not results:
        return None
    target = gene.upper()
    for entry in results:
        for g in entry.get("genes", []) or []:
            primary = (g.get("geneName") or {}).get("value", "")
            if primary and primary.upper() == target:
                return entry
    return results[0]


# ---------------------------------------------------------------------------
# In-memory run cache
# ---------------------------------------------------------------------------


class _RunCache:
    depmap_essentials: set[str] | None = None
    depmap_scores: dict[str, dict] | None = None  # gene -> {n_dependent, n_total, ...}
    oc_loc: dict[str, list[tuple[str, int]]] | None = None  # gene -> [(compartment, grade)]
    oc_ensg: dict[str, str] | None = None  # gene -> ENSG id (for /gene/ route)
    oc_cid: dict[str, str] | None = None  # gene -> "CIDnnnnnn" (for /target/ route)
    oc_ppi: dict[str, list[tuple[str, float]]] | None = None  # gene -> [(partner, stoich)]
    hpa_loc: dict[str, dict] | None = None  # gene -> {reliability, locations}
    omim: dict[str, list[tuple[str, str]]] = {}  # gene -> [(mim_id, title)]
    hgnc: dict[str, dict] = {}  # gene -> {alias_symbol, prev_symbol}


_cache = _RunCache()


def _download_cached(url: str, cache_name: str, timeout: int = 60) -> str:
    """Download a URL, caching the response body as text in CACHE_DIR.

    Returns the text content (from disk if cached, from web otherwise).
    """
    CACHE_DIR.mkdir(exist_ok=True)
    path = CACHE_DIR / cache_name
    if path.exists():
        logger.info(f"  Using cached {cache_name}")
        return path.read_text(encoding="utf-8")

    logger.info(f"  Downloading {cache_name} from {url[:80]}...")
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    path.write_text(resp.text, encoding="utf-8")
    return resp.text


def _download_cached_bytes(url: str, cache_name: str, timeout: int = 60) -> bytes:
    """Download a URL, caching the response body as bytes in CACHE_DIR."""
    CACHE_DIR.mkdir(exist_ok=True)
    path = CACHE_DIR / cache_name
    if path.exists():
        logger.info(f"  Using cached {cache_name}")
        return path.read_bytes()

    logger.info(f"  Downloading {cache_name} from {url[:80]}...")
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    path.write_bytes(resp.content)
    return resp.content


# ---------------------------------------------------------------------------
# Per-gene disk cache (UniProt, OMIM, HGNC)
# ---------------------------------------------------------------------------

GENE_CACHE_DIR = CACHE_DIR / "genes"


def _load_gene_cache(gene: str) -> dict | None:
    """Load cached per-gene data from disk. Returns None if not cached."""
    path = GENE_CACHE_DIR / f"{gene}.json"
    if path.exists():
        try:
            import json

            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def _save_gene_cache(gene: str, data: dict) -> None:
    """Save per-gene data to disk cache."""
    import json

    GENE_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = GENE_CACHE_DIR / f"{gene}.json"
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def _ensure_loaded() -> None:
    """Download DepMap + OpenCell + HPA data into the in-memory cache if not yet loaded."""
    if _cache.depmap_essentials is None:
        _load_depmap()
    if _cache.oc_loc is None:
        _load_opencell()
    if _cache.hpa_loc is None:
        _load_hpa()


def _resolve_symbol(gene: str, source_has: set[str] | dict) -> tuple[str, str] | tuple[None, None]:
    """Walk HGNC aliases to find a symbol present in a given source.

    Returns (resolved_symbol, status) where status is one of:
      - "canonical" — input symbol hit directly
      - "prev" / "alias" — a HGNC historical / alternate symbol hit
      - (None, None) if nothing matched

    `source_has` is either a set or dict whose membership we test against.
    Case-insensitive — compares uppercase throughout.
    """
    gene_u = gene.upper()
    has = set(k.upper() for k in source_has)
    if gene_u in has:
        return gene_u, "canonical"
    hgnc = _fetch_hgnc_aliases(gene_u)
    for sym in hgnc.get("prev_symbol", []):
        if sym.upper() in has:
            return sym.upper(), "prev"
    for sym in hgnc.get("alias_symbol", []):
        if sym.upper() in has:
            return sym.upper(), "alias"
    return None, None


def _load_depmap() -> None:
    """Load DepMap data from pre-computed summary (scripts/build_depmap_summary.py)."""
    logger.info("Loading DepMap data...")

    if not DEPMAP_SUMMARY_PATH.exists():
        logger.warning(
            "No DepMap summary found at %s — run 'python scripts/build_depmap_summary.py' first",
            DEPMAP_SUMMARY_PATH,
        )
        _cache.depmap_essentials = set()
        _cache.depmap_scores = None
        return

    scores: dict[str, dict] = {}
    essentials: set[str] = set()
    with open(DEPMAP_SUMMARY_PATH, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            gene = row["gene"]
            entry = {
                "n_dependent": int(row["n_dependent"]),
                "n_total": int(row["n_cell_lines"]),
                "dependency_fraction": float(row["dependency_fraction"]),
                "classification": row["classification"],
                "mean_chronos": float(row["mean_chronos"]),
                "median_chronos": float(row["median_chronos"]),
            }
            scores[gene] = entry
            if row["common_essential"] == "True":
                essentials.add(gene)
    _cache.depmap_scores = scores
    _cache.depmap_essentials = essentials
    n_ess = len(essentials)
    n_sel = sum(1 for s in scores.values() if "Strongly Selective" in s["classification"])
    logger.info(
        f"  Loaded DepMap summary: {len(scores)} genes ({n_ess} essential, {n_sel} selective)"
    )


def _load_opencell() -> None:
    # --- Localization ---
    logger.info("Loading OpenCell data...")
    text = _download_cached(OC_LOCALIZATION_URL, "opencell_localization.csv")
    loc: dict[str, list[tuple[str, int]]] = {}
    ensg: dict[str, str] = {}
    for line in text.strip().splitlines()[1:]:  # skip header
        parts = line.split(",")
        if len(parts) < 4:
            continue
        ensg_id = parts[0].strip()
        gene = parts[1].strip().upper()
        compartment = parts[2].strip()
        try:
            grade = int(parts[3].strip())
        except ValueError:
            grade = 0
        loc.setdefault(gene, []).append((compartment, grade))
        if ensg_id and gene not in ensg:
            ensg[gene] = ensg_id
    _cache.oc_loc = loc
    _cache.oc_ensg = ensg

    # --- Interactome ---
    text2 = _download_cached(OC_INTERACTOME_URL, "opencell_interactome.csv", timeout=60)
    ppi: dict[str, list[tuple[str, float]]] = {}
    for line in text2.strip().splitlines()[1:]:  # skip header
        parts = line.split(",")
        if len(parts) < 4:
            continue
        p1 = parts[1].strip().upper()
        p2 = parts[2].strip().upper()
        try:
            stoich = float(parts[3].strip())
        except ValueError:
            stoich = 0.0
        # Index interactions both directions so lookup works for bait or prey
        ppi.setdefault(p1, []).append((p2, stoich))
        ppi.setdefault(p2, []).append((p1, stoich))

    # Deduplicate and sort by stoichiometry (highest first)
    for gene in ppi:
        seen: dict[str, float] = {}
        for partner, s in ppi[gene]:
            seen[partner] = max(seen.get(partner, 0.0), s)
        ppi[gene] = sorted(seen.items(), key=lambda x: x[1], reverse=True)
    _cache.oc_ppi = ppi

    profiled = len(_cache.oc_loc)

    # --- Cell-line IDs (for /target/CID... URLs) ---
    try:
        import json as _json

        lines_text = _download_cached(OC_LINES_API_URL, "opencell_lines.json", timeout=60)
        lines = _json.loads(lines_text)
        cid_map: dict[str, str] = {}
        for entry in lines:
            meta = (entry or {}).get("metadata") or {}
            target = (meta.get("target_name") or "").strip().upper()
            cid_int = meta.get("cell_line_id")
            if target and cid_int is not None:
                cid_map.setdefault(target, f"CID{int(cid_int):06d}")
        _cache.oc_cid = cid_map
        logger.info(
            f"  Loaded OpenCell: {profiled} proteins with localization, "
            f"{len(ppi)} with PPI data, {len(cid_map)} with CIDs"
        )
    except Exception as e:
        logger.warning(f"OpenCell /api/lines fetch failed: {e} — /target/ URLs unavailable")
        _cache.oc_cid = {}
        logger.info(
            f"  Loaded OpenCell: {profiled} proteins with localization, {len(ppi)} with PPI data"
        )


def _load_hpa() -> None:
    """Load HPA full proteinatlas.tsv.

    Provides per-gene:
      - subcellular locations (main + additional, with reliability)
      - RNA tissue specificity category + distribution + driving tissues
      - gene synonym list (for alias-aware lookups)
    """
    logger.info("Loading HPA data (subcellular + RNA tissue specificity)...")
    try:
        raw = _download_cached_bytes(HPA_FULL_URL, "hpa_proteinatlas.tsv.zip", timeout=120)
        with zipfile.ZipFile(io.BytesIO(raw)) as zf:
            tsv_name = next(n for n in zf.namelist() if n.endswith(".tsv"))
            tsv = zf.read(tsv_name).decode("utf-8")
    except Exception as e:
        logger.warning(f"HPA download failed: {e} — HPA data will be unavailable")
        _cache.hpa_loc = {}
        return

    hpa: dict[str, dict] = {}
    reader = csv.DictReader(io.StringIO(tsv), delimiter="\t")
    for row in reader:
        gene = (row.get("Gene") or "").strip().upper()
        if not gene:
            continue

        # Subcellular
        main = [
            x.strip() for x in (row.get("Subcellular main location") or "").split(",") if x.strip()
        ]
        addl = [
            x.strip()
            for x in (row.get("Subcellular additional location") or "").split(",")
            if x.strip()
        ]
        reliability = (row.get("Reliability (IF)") or "").strip()
        locations = [{"location": x, "reliability": reliability or "Approved"} for x in main] + [
            {"location": x, "reliability": "Additional"} for x in addl
        ]

        # RNA tissue specificity
        specificity = (row.get("RNA tissue specificity") or "").strip()
        distribution = (row.get("RNA tissue distribution") or "").strip()
        specific_tpm_raw = (row.get("RNA tissue specific nTPM") or "").strip()
        driving_tissues: list[dict] = []
        if specific_tpm_raw:
            for entry in specific_tpm_raw.split(";"):
                entry = entry.strip()
                if ":" in entry:
                    tissue, val = entry.rsplit(":", 1)
                    try:
                        driving_tissues.append(
                            {"tissue": tissue.strip(), "ntpm": float(val.strip())}
                        )
                    except ValueError:
                        pass

        synonyms = [s.strip() for s in (row.get("Gene synonym") or "").split(",") if s.strip()]

        hpa[gene] = {
            "reliability": reliability,
            "locations": locations,
            "tissue_specificity": specificity,
            "tissue_distribution": distribution,
            "driving_tissues": driving_tissues,
            "synonyms": synonyms,
        }

    _cache.hpa_loc = hpa
    n_tissue = sum(1 for v in hpa.values() if v.get("tissue_specificity"))
    logger.info(
        f"  Loaded HPA: {len(hpa)} genes ({n_tissue} with tissue specificity, "
        f"{sum(1 for v in hpa.values() if v['locations'])} with subcellular)"
    )


def _fetch_omim_for_gene(gene: str) -> list[tuple[str, str]]:
    """Return list of (mim_id, title) for a gene from NCBI OMIM db. May be empty.
    Cached to disk per gene."""
    if gene in _cache.omim:
        return _cache.omim[gene]

    # Check disk cache
    cached = _load_gene_cache(gene)
    if cached and "omim" in cached:
        result = [tuple(x) for x in cached["omim"]]
        _cache.omim[gene] = result
        return result

    ncbi_key = os.environ.get("NCBI_API_KEY", "")
    params: dict = {
        "db": "omim",
        "term": f"{gene}[All Fields]",
        "retmode": "json",
        "retmax": "5",
    }
    if ncbi_key:
        params["api_key"] = ncbi_key

    try:
        _ncbi_sleep()
        resp = requests.get(NCBI_ESEARCH_URL, params=params, timeout=10)
        resp.raise_for_status()
        ids = resp.json().get("esearchresult", {}).get("idlist", [])
    except Exception as e:
        logger.warning(f"OMIM esearch failed for {gene}: {e}")
        _cache.omim[gene] = []
        return []

    if not ids:
        _cache.omim[gene] = []
        return []

    # Fetch summaries for the returned IDs
    try:
        _ncbi_sleep()
        sparams: dict = {"db": "omim", "id": ",".join(ids), "retmode": "json"}
        if ncbi_key:
            sparams["api_key"] = ncbi_key
        sresp = requests.get(NCBI_ESUMMARY_URL, params=sparams, timeout=10)
        sresp.raise_for_status()
        result = sresp.json().get("result", {})
    except Exception as e:
        logger.warning(f"OMIM esummary failed for {gene}: {e}")
        _cache.omim[gene] = []
        return []

    entries: list[tuple[str, str]] = []
    for mim_id in ids:
        entry = result.get(mim_id, {})
        title = entry.get("title", "") or entry.get("Title", "")
        if title:
            entries.append((mim_id, title))

    _cache.omim[gene] = entries

    # Save to disk cache
    existing = _load_gene_cache(gene) or {}
    existing["omim"] = entries  # list of (mim_id, title) tuples → serializes as lists
    _save_gene_cache(gene, existing)

    return entries


def _fetch_hgnc_aliases(gene: str) -> dict:
    """
    Return alias_symbol and prev_symbol for a gene from the HGNC REST API.

    alias_symbol: current alternate names (e.g. synonyms in use today)
    prev_symbol:  historical names before an official rename (e.g. TOME1 for CDCA3)

    Returns {"alias_symbol": [...], "prev_symbol": [...]} — empty lists if not found.
    Cached to disk per gene.
    """
    gene = gene.upper()
    if gene in _cache.hgnc:
        return _cache.hgnc[gene]

    # Check disk cache
    cached = _load_gene_cache(gene)
    if cached and "hgnc" in cached:
        _cache.hgnc[gene] = cached["hgnc"]
        return cached["hgnc"]

    result: dict = {"alias_symbol": [], "prev_symbol": []}
    try:
        resp = requests.get(
            HGNC_FETCH_URL.format(symbol=gene),
            headers={"Accept": "application/json"},
            timeout=10,
        )
        resp.raise_for_status()
        docs = resp.json().get("response", {}).get("docs", [])
        if docs:
            doc = docs[0]
            result["alias_symbol"] = doc.get("alias_symbol", [])
            result["prev_symbol"] = doc.get("prev_symbol", [])
    except Exception as e:
        logger.warning(f"HGNC alias fetch failed for {gene}: {e}")

    _cache.hgnc[gene] = result

    # Save to disk cache
    existing = _load_gene_cache(gene) or {}
    existing["hgnc"] = result
    _save_gene_cache(gene, existing)

    return result


def _fetch_uniprot(gene: str) -> dict:
    """
    Fetch reviewed UniProt entry for a human gene.

    Returns dict with: accession, full_name, aliases, length_aa, mass_kda,
    function, subcellular_location. Empty dict if not found.
    Cached to disk per gene.
    """
    # Check disk cache
    cached = _load_gene_cache(gene)
    if cached and "uniprot" in cached:
        return cached["uniprot"]

    try:
        resp = requests.get(
            UNIPROT_SEARCH_URL.format(gene=gene),
            timeout=10,
        )
        resp.raise_for_status()
        results = resp.json().get("results", [])
    except Exception as e:
        logger.warning(f"UniProt fetch failed for {gene}: {e}")
        return {}

    if not results:
        return {}

    entry = _pick_primary_match(results, gene)
    if entry is None:
        return {}

    # Parse protein name
    prot_desc = entry.get("proteinDescription", {})
    rec_name = prot_desc.get("recommendedName", {})
    full_name = rec_name.get("fullName", {}).get("value", "")

    # Parse aliases from alternative names
    alt_names = []
    for alt in prot_desc.get("alternativeNames", []):
        fn = alt.get("fullName", {}).get("value", "")
        if fn:
            alt_names.append(fn)
        for sn in alt.get("shortNames", []):
            v = sn.get("value", "")
            if v:
                alt_names.append(v)

    # Parse function and localization from comments
    function_parts = []
    subcellular = ""
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            texts = comment.get("texts", [])
            for t in texts:
                v = t.get("value", "")
                if v:
                    function_parts.append(v)
        elif comment.get("commentType") == "SUBCELLULAR LOCATION":
            locs = comment.get("subcellularLocations", [])
            subcellular = "; ".join(
                loc.get("location", {}).get("value", "")
                for loc in locs
                if loc.get("location", {}).get("value")
            )
    function_text = " ".join(function_parts)

    seq = entry.get("sequence", {})
    result = {
        "accession": entry.get("primaryAccession", ""),
        "full_name": full_name,
        "aliases": alt_names,
        "length_aa": seq.get("length"),
        "mass_kda": round(seq.get("molWeight", 0) / 1000, 1) if seq.get("molWeight") else None,
        "function": function_text,
        "subcellular_location": subcellular,
        "url": f"https://www.uniprot.org/uniprotkb/{entry.get('primaryAccession', '')}/entry",
    }

    # Save to disk cache (merge with existing gene cache)
    existing = _load_gene_cache(gene) or {}
    existing["uniprot"] = result
    _save_gene_cache(gene, existing)

    return result


def _hpa_structured(gene: str) -> dict:
    """Return HPA subcellular localization + RNA tissue specificity as a structured dict.

    Uses HGNC alias resolution if the canonical symbol misses.
    """
    assert _cache.hpa_loc is not None
    resolved, status = _resolve_symbol(gene, _cache.hpa_loc)
    entry = _cache.hpa_loc.get(resolved or "", {})
    return {
        "profiled": bool(entry),
        "resolved_as": resolved if (resolved and status != "canonical") else "",
        "reliability": entry.get("reliability", ""),
        "locations": entry.get("locations", []),
        "tissue_specificity": entry.get("tissue_specificity", ""),
        "tissue_distribution": entry.get("tissue_distribution", ""),
        "driving_tissues": entry.get("driving_tissues", []),
        "url": f"https://www.proteinatlas.org/search/{resolved or gene}",
    }


def fetch_viewer_bundle(gene: str) -> dict:
    """
    Return the viewer bundle for a gene as a dict.

    This is a pure data payload consumed by the HTML viewer and stored in
    GeneRecord.prefetch_data. The LLM pipeline (Stage 1 / Stage 2) does NOT
    see this data. New viewer fields can be added freely without widening
    any prompt or invalidating cached LLM outputs.
    """
    gene = gene.upper()
    _ensure_loaded()
    assert _cache.depmap_essentials is not None
    assert _cache.depmap_scores is not None
    assert _cache.oc_loc is not None
    assert _cache.oc_ppi is not None

    # Alias-aware symbol resolution per source
    dm_sym, dm_status = _resolve_symbol(gene, _cache.depmap_scores)
    if dm_sym is None:
        # Also check the pan-essential set in case the gene has a CE call
        # without full Chronos scores in the summary.
        dm_sym, dm_status = _resolve_symbol(gene, _cache.depmap_essentials)
    oc_sym, oc_status = _resolve_symbol(gene, _cache.oc_loc)
    ppi_sym, _ppi_status = _resolve_symbol(gene, _cache.oc_ppi)

    is_essential = dm_sym is not None and dm_sym in _cache.depmap_essentials
    loc_entries = (
        sorted(_cache.oc_loc.get(oc_sym, []), key=lambda x: x[1], reverse=True) if oc_sym else []
    )
    ppi_entries = _cache.oc_ppi.get(ppi_sym, [])[:10] if ppi_sym else []
    omim_entries = _fetch_omim_for_gene(gene)

    # Build DepMap dict — distinguish "no data" from "not essential"
    has_chronos = dm_sym is not None and dm_sym in _cache.depmap_scores
    depmap_dict: dict = {
        "release": "DepMap",
        "has_data": has_chronos or (dm_sym is not None),
        "is_common_essential": is_essential,
        "resolved_as": dm_sym if (dm_sym and dm_status != "canonical") else "",
        "url": f"https://depmap.org/portal/gene/{dm_sym or gene}",
    }
    if has_chronos:
        scores = _cache.depmap_scores[dm_sym]
        depmap_dict.update(
            {
                "classification": scores["classification"],
                "n_dependent_lines": scores["n_dependent"],
                "n_total_lines": scores["n_total"],
                "dependency_fraction": scores["dependency_fraction"],
            }
        )

    uniprot = _fetch_uniprot(gene)
    accession = uniprot.get("accession", "")

    # OpenCell SPA routes, in preference order:
    #   1. /target/CID{id:06d} — the real target-detail page (profiled proteins)
    #   2. /gene/{ENSG}         — gene-level page (less populated)
    #   3. /search/{term}        — free-text landing (ungraceful fallback)
    oc_cid = (_cache.oc_cid or {}).get(oc_sym or "", "") if oc_sym else ""
    oc_ensg = (_cache.oc_ensg or {}).get(oc_sym or "", "") if oc_sym else ""
    if oc_cid:
        oc_url = f"https://opencell.sf.czbiohub.org/target/{oc_cid}"
    elif oc_ensg:
        oc_url = f"https://opencell.sf.czbiohub.org/gene/{oc_ensg}"
    else:
        oc_url = f"https://opencell.sf.czbiohub.org/search/{oc_sym or gene}"

    return {
        "uniprot": uniprot,
        "depmap": depmap_dict,
        "opencell": {
            "profiled": bool(loc_entries),
            "resolved_as": oc_sym if (oc_sym and oc_status != "canonical") else "",
            "ensg_id": oc_ensg,
            "cell_line_id": oc_cid,
            "localizations": [{"compartment": c, "grade": g} for c, g in loc_entries],
            "interactors": [{"gene": p, "stoichiometry": s} for p, s in ppi_entries],
            "url": oc_url,
            "total_profiled": OC_TOTAL_PROTEINS,
        },
        "omim": [
            {"mim_id": mim_id, "title": title, "url": f"https://www.omim.org/entry/{mim_id}"}
            for mim_id, title in omim_entries
        ],
        "hpa": _hpa_structured(gene),
        "hgnc": _fetch_hgnc_aliases(gene),
        "alphafold": _fetch_alphafold(accession) if accession else {},
        "mouse_models": _mouse_model_links(gene),
        "sequence": _sequence_links(accession) if accession else {},
    }


# Back-compat alias — remove after downstream callers are updated.
fetch_gene_context_structured = fetch_viewer_bundle


# ---------------------------------------------------------------------------
# Viewer-only augmentations (never seen by LLM stages)
# ---------------------------------------------------------------------------

AF_PREDICTION_URL = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
TED_SUMMARY_URL = "https://ted.cathdb.info/api/v1/uniprot/summary/{acc}"


def _fetch_alphafold(accession: str) -> dict:
    """
    Fetch AlphaFold model metadata + TED/CATH domain annotations for a UniProt
    accession.

    Returns {accession, domains: [{cath_id, chopping, consensus_level, plddt,
    start, end}], model_url, pae_url, viewer_url}. Empty domains list is
    normal for small / disordered proteins.

    - Model metadata: `alphafold.ebi.ac.uk/api/prediction/{acc}` (AlphaFold DB).
    - Domain annotations: TED (The Encyclopedia of Domains), CATH-labelled
      structural domains derived from AlphaFold predictions. TED is what
      powers the "Domains" tab on the AlphaFold DB website.

    Cached per accession under .cache/alphafold/{ACCESSION}.json.
    """
    accession = (accession or "").upper()
    if not accession:
        return {}

    cache_path = CACHE_DIR / "alphafold" / f"{accession}.json"
    if cache_path.exists():
        try:
            import json as _json

            return _json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            pass

    result: dict = {
        "accession": accession,
        "domains": [],
        "viewer_url": f"https://alphafold.ebi.ac.uk/entry/{accession}",
        "model_url": "",
        "pae_url": "",
        "plddt_mean": None,
    }

    # 1) AlphaFold DB model metadata
    try:
        resp = requests.get(
            AF_PREDICTION_URL.format(acc=accession),
            headers={"Accept": "application/json"},
            timeout=15,
        )
        resp.raise_for_status()
        payload = resp.json()
        if isinstance(payload, list) and payload:
            payload = payload[0]
        if isinstance(payload, dict):
            result["model_url"] = payload.get("cifUrl") or payload.get("pdbUrl") or ""
            result["pae_url"] = payload.get("paeImageUrl") or ""
            result["plddt_mean"] = payload.get("globalMetricValue")
    except Exception as e:
        logger.warning(f"AlphaFold prediction fetch failed for {accession}: {e}")

    # 2) TED / CATH domain annotations
    try:
        resp = requests.get(
            TED_SUMMARY_URL.format(acc=accession),
            headers={"Accept": "application/json"},
            timeout=15,
        )
        resp.raise_for_status()
        ted_data = resp.json().get("data", []) or []
        for dom in ted_data:
            chopping = dom.get("chopping") or ""
            # Parse first segment of chopping ("143-367" or "709-730_770-879_...")
            # for a start/end hint
            start, end = None, None
            if chopping:
                first_seg = chopping.split("_")[0]
                last_seg = chopping.split("_")[-1]
                try:
                    start = int(first_seg.split("-")[0])
                    end = int(last_seg.split("-")[-1])
                except (ValueError, IndexError):
                    pass
            result["domains"].append(
                {
                    "cath_id": dom.get("cath_label", ""),
                    "chopping": chopping,
                    "consensus_level": dom.get("consensus_level", ""),
                    "plddt": dom.get("plddt"),
                    "start": start,
                    "end": end,
                }
            )
    except Exception as e:
        logger.warning(f"TED domain fetch failed for {accession}: {e}")

    # Cache
    try:
        import json as _json

        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(_json.dumps(result, indent=2), encoding="utf-8")
    except Exception:
        pass

    return result


def _mouse_model_links(gene: str) -> dict:
    """
    Return MGI + JAX portal links for a gene symbol.

    No API call — just deterministic URL construction. Users follow the links
    to MGI / JAX directly for knockout phenotypes, strain availability, etc.
    """
    gene = gene.upper()
    return {
        "mgi_url": f"https://www.informatics.jax.org/marker/summary?nomen={gene}",
        "jax_strain_url": f"https://www.jax.org/strain/search?query={gene}",
    }


def _sequence_links(accession: str) -> dict:
    """
    Return UniProt FASTA + AlphaFold viewer links for an accession.

    No extra HTTP call — just URL templates.
    """
    accession = (accession or "").upper()
    if not accession:
        return {}
    return {
        "accession": accession,
        "fasta_url": f"https://rest.uniprot.org/uniprotkb/{accession}.fasta",
        "uniprot_url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
        "alphafold_viewer_url": f"https://alphafold.ebi.ac.uk/entry/{accession}",
    }
