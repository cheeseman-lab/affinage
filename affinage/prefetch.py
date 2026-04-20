"""Pre-fetch DepMap, OpenCell, and OMIM context for gene annotation.

Downloads data files once, caches to .cache/ on disk, and loads into
an in-memory run cache. Subsequent runs reuse disk cache automatically.
"""

from __future__ import annotations

import csv
import io
import logging
import os
import time
import zipfile
from pathlib import Path

import requests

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

# Human Protein Atlas — full proteinatlas TSV (subcellular + RNA tissue specificity + synonyms)
HPA_FULL_URL = "https://www.proteinatlas.org/download/proteinatlas.tsv.zip"

# NCBI E-utilities — OMIM gene lookup (free, no key required; 3 req/s limit)
NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
NCBI_LAST_CALL: list[float] = [0.0]
NCBI_MIN_INTERVAL = 0.35  # seconds between NCBI calls

# HGNC REST API — gene aliases and previous symbols (free, no auth)
HGNC_FETCH_URL = "https://rest.genenames.org/fetch/symbol/{symbol}"

# UniProt REST API — reviewed human entries (free, no auth)
UNIPROT_SEARCH_URL = (
    "https://rest.uniprot.org/uniprotkb/search"
    "?query=gene_exact:{gene}+AND+organism_id:9606+AND+reviewed:true"
    "&fields=accession,gene_names,protein_name,length,mass,cc_function,cc_subcellular_location"
    "&format=json&size=1"
)


# ---------------------------------------------------------------------------
# In-memory run cache
# ---------------------------------------------------------------------------

class _RunCache:
    depmap_essentials: set[str] | None = None
    depmap_scores: dict[str, dict] | None = None              # gene -> {n_dependent, n_total, ...}
    oc_loc: dict[str, list[tuple[str, int]]] | None = None    # gene -> [(compartment, grade)]
    oc_ppi: dict[str, list[tuple[str, float]]] | None = None  # gene -> [(partner, stoich)]
    hpa_loc: dict[str, dict] | None = None                    # gene -> {reliability, locations}
    omim: dict[str, list[tuple[str, str]]] = {}               # gene -> [(mim_id, title)]
    hgnc: dict[str, dict] = {}                                # gene -> {alias_symbol, prev_symbol}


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
        f"  Loaded DepMap summary: {len(scores)} genes "
        f"({n_ess} essential, {n_sel} selective)"
    )


def _load_opencell() -> None:
    # --- Localization ---
    logger.info("Loading OpenCell data...")
    text = _download_cached(OC_LOCALIZATION_URL, "opencell_localization.csv")
    loc: dict[str, list[tuple[str, int]]] = {}
    for line in text.strip().splitlines()[1:]:  # skip header
        parts = line.split(",")
        if len(parts) < 4:
            continue
        gene = parts[1].strip().upper()
        compartment = parts[2].strip()
        try:
            grade = int(parts[3].strip())
        except ValueError:
            grade = 0
        loc.setdefault(gene, []).append((compartment, grade))
    _cache.oc_loc = loc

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
    logger.info(f"  Loaded OpenCell: {profiled} proteins with localization, {len(ppi)} with PPI data")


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
        main = [x.strip() for x in (row.get("Subcellular main location") or "").split(",") if x.strip()]
        addl = [x.strip() for x in (row.get("Subcellular additional location") or "").split(",") if x.strip()]
        reliability = (row.get("Reliability (IF)") or "").strip()
        locations = (
            [{"location": x, "reliability": reliability or "Approved"} for x in main]
            + [{"location": x, "reliability": "Additional"} for x in addl]
        )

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


def _ncbi_sleep() -> None:
    """Respect NCBI rate limit: max 3 requests/second without API key."""
    elapsed = time.time() - NCBI_LAST_CALL[0]
    if elapsed < NCBI_MIN_INTERVAL:
        time.sleep(NCBI_MIN_INTERVAL - elapsed)
    NCBI_LAST_CALL[0] = time.time()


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

    entry = results[0]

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
    function_text = ""
    subcellular = ""
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            texts = comment.get("texts", [])
            function_text = " ".join(t.get("value", "") for t in texts if t.get("value"))
        elif comment.get("commentType") == "SUBCELLULAR LOCATION":
            locs = comment.get("subcellularLocations", [])
            subcellular = "; ".join(
                loc.get("location", {}).get("value", "")
                for loc in locs
                if loc.get("location", {}).get("value")
            )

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


def fetch_gene_context_structured(gene: str) -> dict:
    """
    Return raw structured prefetch data for a gene as a dict.
    Used by the HTML viewer to render data directly without going through LLM text.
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
        sorted(_cache.oc_loc.get(oc_sym, []), key=lambda x: x[1], reverse=True)
        if oc_sym else []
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
        depmap_dict.update({
            "classification": scores["classification"],
            "n_dependent_lines": scores["n_dependent"],
            "n_total_lines": scores["n_total"],
            "dependency_fraction": scores["dependency_fraction"],
        })

    return {
        "uniprot": _fetch_uniprot(gene),
        "depmap": depmap_dict,
        "opencell": {
            "profiled": bool(loc_entries),
            "resolved_as": oc_sym if (oc_sym and oc_status != "canonical") else "",
            "localizations": [{"compartment": c, "grade": g} for c, g in loc_entries],
            "interactors": [{"gene": p, "stoichiometry": s} for p, s in ppi_entries],
            "url": f"https://opencell.sf.czbiohub.org/gene/{oc_sym or gene}",
            "total_profiled": OC_TOTAL_PROTEINS,
        },
        "omim": [
            {"mim_id": mim_id, "title": title, "url": f"https://www.omim.org/entry/{mim_id}"}
            for mim_id, title in omim_entries
        ],
        "hpa": _hpa_structured(gene),
        "hgnc": _fetch_hgnc_aliases(gene),
    }


def fetch_gene_context(gene: str) -> str:
    """
    Return a pre-fetched context string for a gene to inject into the annotation prompt.

    Downloads data on first call (in-memory for this run). Subsequent calls are instant.
    """
    gene = gene.upper()
    _ensure_loaded()

    lines: list[str] = []

    # --- UniProt ---
    uniprot = _fetch_uniprot(gene)
    if uniprot.get("accession"):
        lines.append(
            f"[UniProt] {gene}: {uniprot['full_name']} ({uniprot['accession']}). "
            f"{uniprot['length_aa']} aa, {uniprot['mass_kda']} kDa."
        )
        if uniprot.get("function"):
            lines.append(f"[UniProt] Function: {uniprot['function']}")
        if uniprot.get("subcellular_location"):
            lines.append(f"[UniProt] Location: {uniprot['subcellular_location']}")
        lines.append(f"  UniProt entry: {uniprot['url']}")
    else:
        lines.append(f"[UniProt] {gene}: no reviewed Swiss-Prot entry found.")

    # --- DepMap (alias-aware) ---
    assert _cache.depmap_essentials is not None
    assert _cache.depmap_scores is not None
    dm_sym, dm_status = _resolve_symbol(gene, _cache.depmap_scores)
    if dm_sym is None:
        dm_sym, dm_status = _resolve_symbol(gene, _cache.depmap_essentials)
    dm_display = f"{dm_sym} ({dm_status} of {gene})" if dm_sym and dm_status != "canonical" else gene

    if dm_sym and dm_sym in _cache.depmap_scores:
        scores = _cache.depmap_scores[dm_sym]
        n_dep = scores["n_dependent"]
        n_tot = scores["n_total"]
        frac_pct = round(scores["dependency_fraction"] * 100, 1)
        classification = scores["classification"]
        depmap_str = (
            f"[DepMap] {dm_display}: {classification.upper()} "
            f"({n_dep}/{n_tot} cell lines dependent, {frac_pct}%)."
        )
    elif dm_sym and dm_sym in _cache.depmap_essentials:
        depmap_str = (
            f"[DepMap] {dm_display}: COMMON ESSENTIAL gene "
            f"(present in the pan-essential list across cancer cell lines)."
        )
    else:
        depmap_str = (
            f"[DepMap] {gene}: no dependency data available "
            f"(not present in the DepMap Chronos summary; may be absent from CRISPR guide library)."
        )
    lines.append(depmap_str)
    lines.append(f"  DepMap portal: https://depmap.org/portal/gene/{dm_sym or gene}")

    # --- OpenCell (alias-aware) ---
    assert _cache.oc_loc is not None
    assert _cache.oc_ppi is not None
    oc_sym, oc_status = _resolve_symbol(gene, _cache.oc_loc)
    ppi_sym, _ = _resolve_symbol(gene, _cache.oc_ppi)
    loc_entries = _cache.oc_loc.get(oc_sym, []) if oc_sym else []
    ppi_entries = _cache.oc_ppi.get(ppi_sym, []) if ppi_sym else []
    oc_display = f"{oc_sym} ({oc_status} of {gene})" if oc_sym and oc_status != "canonical" else gene

    if loc_entries:
        sorted_loc = sorted(loc_entries, key=lambda x: x[1], reverse=True)
        compartments = ", ".join(f"{c} (grade {g})" for c, g in sorted_loc)
        lines.append(f"[OpenCell] {oc_display} localization: {compartments}.")
    else:
        lines.append(
            f"[OpenCell] {gene}: not profiled in OpenCell "
            f"({OC_TOTAL_PROTEINS} proteins were tagged; this gene was not among them)."
        )

    if ppi_entries:
        top = ppi_entries[:10]
        partners = ", ".join(f"{p} (stoich={s:.1f})" for p, s in top)
        lines.append(f"[OpenCell] {oc_display} top interactors: {partners}.")
    elif loc_entries:
        lines.append(f"[OpenCell] {oc_display}: no interaction partners detected in OpenCell IP-MS data.")

    lines.append(f"  OpenCell entry: https://opencell.sf.czbiohub.org/gene/{oc_sym or gene}")

    # --- HPA (subcellular + RNA tissue specificity, alias-aware) ---
    assert _cache.hpa_loc is not None
    hpa_sym, hpa_status = _resolve_symbol(gene, _cache.hpa_loc)
    hpa_entry = _cache.hpa_loc.get(hpa_sym, {}) if hpa_sym else {}
    hpa_display = f"{hpa_sym} ({hpa_status} of {gene})" if hpa_sym and hpa_status != "canonical" else gene

    if hpa_entry:
        locs = hpa_entry.get("locations", [])
        if locs:
            loc_str = "; ".join(
                f'{loc["location"]} ({loc["reliability"]})' for loc in locs[:8]
            )
            lines.append(f"[HPA] {hpa_display} subcellular localization: {loc_str}.")
        spec = hpa_entry.get("tissue_specificity", "")
        dist = hpa_entry.get("tissue_distribution", "")
        driving = hpa_entry.get("driving_tissues", [])
        if spec:
            parts = [f"tissue specificity: {spec}"]
            if dist:
                parts.append(f"distribution: {dist}")
            if driving:
                t_str = ", ".join(f'{t["tissue"]} ({t["ntpm"]:.1f} nTPM)' for t in driving[:5])
                parts.append(f"driving tissues: {t_str}")
            lines.append(
                f"[HPA] {hpa_display} RNA expression (consensus over HPA + GTEx + FANTOM5) — "
                + "; ".join(parts) + "."
            )
    else:
        lines.append(f"[HPA] {gene}: not in HPA dataset.")
    lines.append(f"  HPA entry: https://www.proteinatlas.org/search/{hpa_sym or gene}")

    # --- OMIM ---
    omim_entries = _fetch_omim_for_gene(gene)
    if omim_entries:
        for mim_id, title in omim_entries:
            lines.append(f"[OMIM] {gene}: {title} (MIM {mim_id}). Entry: https://www.omim.org/entry/{mim_id}")
    else:
        lines.append(
            f"[OMIM] {gene}: no OMIM entry found via NCBI search. "
            f"Note: absence from OMIM does NOT rule out disease relevance — "
            f"reason from biology and assign a disease_confidence level."
        )

    # --- HGNC aliases ---
    hgnc = _fetch_hgnc_aliases(gene)
    all_aliases = hgnc["prev_symbol"] + hgnc["alias_symbol"]
    if all_aliases:
        prev = hgnc["prev_symbol"]
        curr_alias = hgnc["alias_symbol"]
        parts = []
        if prev:
            parts.append(f"previous symbols: {', '.join(prev)}")
        if curr_alias:
            parts.append(f"current aliases: {', '.join(curr_alias)}")
        lines.append(
            f"[HGNC] {gene} nomenclature — {'; '.join(parts)}. "
            f"IMPORTANT: older mechanistic papers may be indexed under these names. "
            f"Search using previous/alias symbols if canonical symbol returns no mechanistic results."
        )

    return "\n".join(lines)
