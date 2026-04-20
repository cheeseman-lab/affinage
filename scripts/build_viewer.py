#!/usr/bin/env python3
"""Build static HTML viewer from GeneRecord JSONs in results/."""

import json
import re
import sys
from html import escape
from pathlib import Path

RESULTS_DIR = Path(__file__).parent.parent / "results"
OUT_FILE = RESULTS_DIR / "viewer.html"


def load_records() -> list[dict]:
    """Load the latest GeneRecord per gene from timestamped JSON files."""
    by_gene: dict[str, Path] = {}
    for path in sorted(RESULTS_DIR.glob("*.json")):
        if path.name == "viewer.html":
            continue
        stem = path.stem
        m = re.match(r"^([A-Z0-9][A-Z0-9-]*)_(\d{4}-\d{2}-\d{2})", stem)
        gene_key = m.group(1) if m else stem
        if gene_key not in by_gene or path.name > by_gene[gene_key].name:
            by_gene[gene_key] = path

    records = []
    for gene_key, path in sorted(by_gene.items()):
        try:
            with open(path) as f:
                records.append(json.load(f))
            print(f"  Loaded {path.name}")
        except Exception as e:
            print(f"  Skipping {path.name}: {e}", file=sys.stderr)
    return records


def _make_ref_link(ref_id: str, url_lookup: dict[str, str] | None = None) -> str:
    """Generate an HTML link for a reference ID (PMID, PMC, or bioRxiv)."""
    ref_id = ref_id.strip()
    url = (url_lookup or {}).get(ref_id, "")

    if ref_id.startswith("PMC"):
        href = url or f"https://www.ncbi.nlm.nih.gov/pmc/articles/{ref_id}/"
        return f'<a href="{href}" target="_blank" class="ref-link">{ref_id}</a>'
    elif ref_id.startswith("bio_") or ref_id.startswith("med_"):
        if url:
            return f'<a href="{url}" target="_blank" class="ref-link pre-ref">bioRxiv</a>'
        return f'<span class="ref-link pre-ref" title="{escape(ref_id)}">bioRxiv</span>'
    elif ref_id.isdigit():
        href = url or f"https://pubmed.ncbi.nlm.nih.gov/{ref_id}"
        return f'<a href="{href}" target="_blank" class="ref-link">PMID:{ref_id}</a>'
    else:
        return f'<span class="ref-muted">{escape(ref_id[:20])}</span>'


def _linkify_pmids(text: str) -> str:
    """Convert PMID/PMC references in free text to clickable links.

    Handles: [PMID:123], [PMID:123; PMID:456], [PMID:123, PMID:456],
             [PMC1234567], bare PMID:123, and mixed bracket contents.
    """
    escaped = escape(text)

    # Replace PMID:xxx patterns (inside or outside brackets)
    escaped = re.sub(
        r'PMID:(\d+)',
        lambda m: f'<a href="https://pubmed.ncbi.nlm.nih.gov/{m.group(1)}" target="_blank" class="pmid-link">PMID:{m.group(1)}</a>',
        escaped,
    )
    # Replace PMCxxx patterns
    escaped = re.sub(
        r'PMC(\d+)',
        lambda m: f'<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC{m.group(1)}/" target="_blank" class="pmid-link">PMC{m.group(1)}</a>',
        escaped,
    )
    # Strip brackets around linked refs: [<a>...</a>, <a>...</a>] or [<a>...</a>; <a>...</a>]
    escaped = re.sub(
        r'\[(<a [^>]+>[^<]+</a>(?:[,;]\s*<a [^>]+>[^<]+</a>)*)\]',
        lambda m: '(' + m.group(1) + ')',
        escaped,
    )
    return escaped


def _build_citation_lookup(corpus_meta: list[dict]) -> dict[str, int]:
    """Build {ref_id: citation_count} from corpus metadata. Keys are PMID or paper ID."""
    lookup = {}
    for p in corpus_meta:
        if p.get("pmid"):
            lookup[p["pmid"]] = p.get("citation_count", 0)
        if p.get("id"):
            lookup[p["id"]] = p.get("citation_count", 0)
    return lookup


def _build_url_lookup(corpus_meta: list[dict]) -> dict[str, str]:
    """Build {ref_id: url} from corpus metadata. Keys are PMID or paper ID."""
    lookup = {}
    for p in corpus_meta:
        url = p.get("url", "")
        if url:
            if p.get("pmid"):
                lookup[p["pmid"]] = url
            if p.get("id"):
                lookup[p["id"]] = url
    return lookup


# ---------------------------------------------------------------------------
# Component builders
# ---------------------------------------------------------------------------

def _db_grid(gene: str, prefetch: dict) -> str:
    dm = prefetch.get("depmap", {})
    dm_url = dm.get("url", f"https://depmap.org/portal/gene/{gene}")
    classification = dm.get("classification", "")
    has_data = dm.get("has_data", True)  # default True for back-compat with old records
    if not has_data and classification == "" and not dm.get("is_common_essential"):
        dm_html = '<span class="dep-badge dep-nodata">No data</span>'
    elif classification:
        n_dep = dm.get("n_dependent_lines", 0)
        n_tot = dm.get("n_total_lines", 0)
        frac = round(n_dep / n_tot * 100, 1) if n_tot else 0
        dm_cls = "essential" if classification == "Common Essential" else (
            "selective" if classification == "Strongly Selective" else "nonessential"
        )
        dm_html = f'<span class="dep-badge dep-{dm_cls}">{classification}</span><span class="dep-stat">{n_dep}/{n_tot} lines ({frac}%)</span>'
    else:
        is_ess = dm.get("is_common_essential", False)
        dm_cls = "essential" if is_ess else "nonessential"
        dm_html = f'<span class="dep-badge dep-{dm_cls}">{"Common Essential" if is_ess else "Not Essential"}</span>'

    oc = prefetch.get("opencell", {})
    oc_url = oc.get("url", f"https://opencell.sf.czbiohub.org/gene/{gene}")
    if oc.get("profiled"):
        locs = "".join(
            f'<span class="loc-tag" title="grade {e["grade"]}">{e["compartment"]}</span>'
            for e in oc.get("localizations", [])[:5]
        )
        # Interactors
        interactors = oc.get("interactors", [])[:6]
        if interactors:
            ppi_tags = "".join(
                f'<span class="ppi-tag" title="stoich {e["stoichiometry"]:.1f}">{e["gene"]}</span>'
                for e in interactors
            )
            oc_body = f'{locs}<div class="ppi-row"><span class="ppi-label">IP-MS</span>{ppi_tags}</div>'
        else:
            oc_body = locs
    else:
        oc_body = '<span class="db-muted">Not profiled</span>'

    hpa = prefetch.get("hpa", {})
    hpa_url = hpa.get("url", f"https://www.proteinatlas.org/search/{gene}")
    if hpa.get("profiled") and hpa.get("locations"):
        hpa_locs = "".join(
            f'<span class="loc-tag rel-{e["reliability"].lower()}" title="{e["reliability"]}">{e["location"]}</span>'
            for e in hpa["locations"][:5]
        )
    else:
        hpa_locs = '<span class="db-muted">No data</span>'

    omim_entries = prefetch.get("omim", [])
    if omim_entries:
        omim_html = " ".join(
            f'<a href="{e["url"]}" target="_blank" class="omim-link">MIM:{e["mim_id"]}</a>'
            for e in omim_entries[:3]
        )
    else:
        omim_html = '<span class="db-muted">None</span>'

    # Expression cell: HPA RNA tissue specificity (GTEx/HPA/FANTOM5 consensus)
    spec = hpa.get("tissue_specificity", "")
    dist = hpa.get("tissue_distribution", "")
    driving = hpa.get("driving_tissues", [])
    if spec:
        spec_cls = {
            "Tissue enriched": "enriched",
            "Group enriched": "groupenriched",
            "Tissue enhanced": "enhanced",
            "Low tissue specificity": "low",
            "Not detected": "none",
        }.get(spec, "low")
        chip = f'<span class="spec-tag spec-{spec_cls}" title="{escape(dist)}">{escape(spec)}</span>'
        if driving:
            top = ", ".join(f'{escape(t["tissue"])} ({t["ntpm"]:.0f})' for t in driving[:3])
            expr_body = f'{chip}<div class="spec-sub">{top}</div>'
        elif dist:
            expr_body = f'{chip}<div class="spec-sub">{escape(dist)}</div>'
        else:
            expr_body = chip
    else:
        expr_body = '<span class="db-muted">No data</span>'

    return f"""<div class="db-grid">
      <div class="db-cell"><div class="db-head">DepMap <span class="db-sub">{dm.get("release","")}</span><a href="{dm_url}" target="_blank" class="db-ext">&#x2197;</a></div><div class="db-body">{dm_html}</div></div>
      <div class="db-cell db-cell-wide"><div class="db-head">OpenCell<a href="{oc_url}" target="_blank" class="db-ext">&#x2197;</a></div><div class="db-body">{oc_body}</div></div>
      <div class="db-cell"><div class="db-head">HPA<a href="{hpa_url}" target="_blank" class="db-ext">&#x2197;</a></div><div class="db-body">{hpa_locs}</div></div>
      <div class="db-cell"><div class="db-head">Expression <span class="db-sub">HPA consensus (HPA+GTEx+FANTOM5)</span><a href="{hpa_url}" target="_blank" class="db-ext">&#x2197;</a></div><div class="db-body">{expr_body}</div></div>
      <div class="db-cell"><div class="db-head">OMIM</div><div class="db-body">{omim_html}</div></div>
    </div>"""


def _evidence_table(discoveries: list[dict], cite_lookup: dict[str, int], url_lookup: dict[str, str] | None = None) -> str:
    """Unified evidence table: discoveries sorted by year with citation counts."""
    if not discoveries:
        return '<p class="empty-note">No mechanistic discoveries extracted from the literature.</p>'
    # Sort by year (nulls last)
    sorted_disc = sorted(discoveries, key=lambda d: d.get("year") or 9999)
    rows = ""
    for d in sorted_disc:
        year = d.get("year") or "—"
        finding = escape(d.get("finding", ""))
        method = escape(d.get("method", ""))
        conf = d.get("confidence", "Low")
        rationale = escape(d.get("confidence_rationale", ""))
        is_pre = d.get("is_preprint", False)
        pmids = d.get("pmids", [])

        # Citation count: max across cited PMIDs
        cites = max((cite_lookup.get(p, 0) for p in pmids), default=0) if pmids else 0
        cite_cell = f'<span class="cite-num">{cites}</span>' if cites > 0 else '<span class="cite-num zero">0</span>'

        pmid_links = " ".join(_make_ref_link(p, url_lookup) for p in pmids)
        if not pmid_links and is_pre:
            pmid_links = '<span class="ref-link pre-ref">bioRxiv</span>'
        pre_tag = ' <span class="pre-tag">preprint</span>' if is_pre else ""

        rows += f"""<tr>
          <td class="ev-year">{year}</td>
          <td class="ev-finding">{finding}</td>
          <td class="ev-method">{method}</td>
          <td><span class="conf-pip c-{conf.lower()}" title="{rationale}">{conf}</span></td>
          <td class="ev-cite">{cite_cell}</td>
          <td class="ev-refs">{pmid_links}{pre_tag}</td>
        </tr>"""

    return f"""<table class="ev-table">
      <thead><tr>
        <th class="th-year">Year</th><th>Finding</th><th>Method</th>
        <th>Conf.</th><th class="th-cite">Cited</th><th>Refs</th>
      </tr></thead>
      <tbody>{rows}</tbody>
    </table>"""


def _teleology_block(teleology: list[dict], url_lookup: dict[str, str] | None = None) -> str:
    if not teleology:
        return ""

    # Separate paper-backed steps from database-derived gap summaries (no year, no PMIDs)
    evidence_steps = [s for s in teleology if s.get("pmids") or s.get("year")]
    gap_steps = [s for s in teleology if not s.get("pmids") and not s.get("year")]

    steps = ""
    for step in evidence_steps:
        year = step.get("year")
        claim = escape(step.get("claim", ""))
        evidence = escape(step.get("evidence", ""))
        conf = step.get("confidence", "Low")
        pmids = step.get("pmids", [])
        gaps = step.get("gaps", [])
        yr = f'<span class="t-year">{year}</span>' if year else '<span class="t-year open">?</span>'
        refs = " ".join(_make_ref_link(p, url_lookup) for p in pmids)
        gap_items = "".join(f'<li>{escape(g)}</li>' for g in gaps)
        gaps_block = f'<ul class="t-gaps">{gap_items}</ul>' if gap_items else ""
        steps += f"""<div class="t-step c-{conf.lower()}">
          <div class="t-marker">{yr}<span class="t-conf c-{conf.lower()}">{conf[0]}</span></div>
          <div class="t-content">
            <div class="t-claim">{claim}</div>
            <div class="t-evidence">{evidence}{f' [{refs}]' if refs else ''}</div>
            {gaps_block}
          </div>
        </div>"""

    # Database-derived gap summaries rendered separately
    gaps_html = ""
    for step in gap_steps:
        all_gaps = ([step.get("claim", "")] if step.get("claim") else []) + step.get("gaps", [])
        gap_items = "".join(f'<li>{escape(g)}</li>' for g in all_gaps if g)
        if gap_items:
            gaps_html += f'<ul class="open-questions">{gap_items}</ul>'

    gaps_section = (
        f'<details class="hood-section">'
        f'<summary class="hood-head">Open Questions <span class="hood-note">Derived from database context, not from papers</span></summary>'
        f'{gaps_html}</details>'
    ) if gaps_html else ""

    return f"""<details class="hood-section">
      <summary class="hood-head">AI Synthesis <span class="hood-note">Causal reasoning trace from Opus</span></summary>
      <div class="teleology">{steps}</div>
    </details>{gaps_section}"""


def _corpus_block(corpus_meta: list[dict]) -> str:
    if not corpus_meta:
        return ""
    top = sorted(corpus_meta, key=lambda p: -p.get("citation_count", 0))
    n_total = len(corpus_meta)
    n_preprint = sum(1 for p in corpus_meta if p.get("is_preprint"))
    n_peer = n_total - n_preprint

    rows = ""
    for p in top:
        pmid = p.get("pmid", "")
        pid = p.get("id", "")
        title = escape(p.get("title", "")[:90])
        date = str(p.get("date", ""))[:4]
        cites = p.get("citation_count", 0)
        is_pre = p.get("is_preprint", False)
        pre_tag = ' <span class="pre-tag">preprint</span>' if is_pre else ""
        paper_url = p.get("url", "")
        paper_urls = {pmid: paper_url, pid: paper_url} if paper_url else {}
        ref = _make_ref_link(pmid, paper_urls) if pmid else _make_ref_link(pid, paper_urls) if pid else ""
        rows += f'<tr><td class="ev-year">{date}</td><td>{title}{pre_tag}</td><td class="ev-cite"><span class="cite-num">{cites}</span></td><td class="ev-refs">{ref}</td></tr>'

    return f"""<details class="hood-section">
      <summary class="hood-head">Retrieved Papers <span class="hood-note">{n_peer} peer-reviewed + {n_preprint} preprints — top {len(top)} by citations shown</span></summary>
      <table class="ev-table">
        <thead><tr><th class="th-year">Year</th><th>Title</th><th class="th-cite">Cited</th><th>Ref</th></tr></thead>
        <tbody>{rows}</tbody>
      </table>
    </details>"""


def _raw_output_block(stage1_raw: str, stage2_raw: str) -> str:
    if not stage1_raw and not stage2_raw:
        return ""
    s1 = escape(stage1_raw[:3000]) if stage1_raw else "(none)"
    s2 = escape(stage2_raw[:3000]) if stage2_raw else "(none)"
    return f"""<details class="hood-section">
      <summary class="hood-head">Raw LLM Output <span class="hood-note">Sonnet + Opus JSON responses</span></summary>
      <div class="raw-output">
        <div class="raw-label">Stage 1 — Sonnet (extraction)</div>
        <pre class="raw-pre">{s1}</pre>
        <div class="raw-label">Stage 2 — Opus (synthesis)</div>
        <pre class="raw-pre">{s2}</pre>
      </div>
    </details>"""


# ---------------------------------------------------------------------------
# Main builder
# ---------------------------------------------------------------------------

def build_html(records: list[dict]) -> str:
    sidebar_items = ""
    for r in records:
        gene = r.get("gene", "?")
        n_disc = len(r.get("timeline", {}).get("discoveries", []))
        sidebar_items += f'<a href="#{gene}" class="sb-gene"><span class="sb-sym">{gene}</span><span class="sb-n">{n_disc}</span></a>'

    cards = ""
    for r in records:
        gene = r.get("gene", "?")
        tl = r.get("timeline", {})
        narr = r.get("narrative") or {}
        prefetch = r.get("prefetch_data", {})
        corpus_meta = r.get("corpus_meta", [])
        cost = r.get("cost", {}) or {}
        total_usd = cost.get("total_usd", 0.0)

        up = prefetch.get("uniprot", {})
        hgnc = prefetch.get("hgnc", {})
        full_name = escape(up.get("full_name", ""))
        all_aliases = hgnc.get("alias_symbol", []) + hgnc.get("prev_symbol", [])
        aliases_str = ", ".join(all_aliases) if all_aliases else ""
        location = up.get("subcellular_location") or ""
        length_aa = up.get("length_aa") or "—"
        mass_kda = up.get("mass_kda") or "—"
        uniprot_id = up.get("accession") or ""
        discoveries = tl.get("discoveries", [])
        teleology = narr.get("teleology", [])

        up_link = f'<a href="https://www.uniprot.org/uniprot/{uniprot_id}" target="_blank" class="head-link">{uniprot_id}</a>' if uniprot_id else ""
        cost_badge = f'<span class="cost-pip" title="Stage 1 + Stage 2 batch cost">${total_usd:.3f}</span>' if total_usd else ""

        # UniProt function text (from prefetch cache — already fetched in pipeline)
        up_fn = up.get("function", "")
        up_block = (
            f'<div class="up-fn"><span class="fn-tag">UniProt</span> {escape(up_fn)}</div>'
            if up_fn else
            '<div class="up-fn up-fn-missing"><span class="fn-tag">UniProt</span> <em>No functional annotation in UniProt.</em></div>'
        )

        # Build lookups from corpus
        cite_lookup = _build_citation_lookup(corpus_meta)
        url_lookup = _build_url_lookup(corpus_meta)

        # Metadata line
        meta_bits = [f'{length_aa} aa &middot; {mass_kda} kDa']
        if location:
            meta_bits.append(escape(location))
        if aliases_str:
            meta_bits.append(f'<span class="aka">aka</span> {escape(aliases_str)}')

        cards += f"""
    <article class="card" id="{gene}">
      <header class="card-top">
        <div>
          <h2 class="g-sym">{gene}</h2>
          <p class="g-name">{full_name}</p>
        </div>
        <div class="top-right">{cost_badge}{up_link}</div>
      </header>
      <div class="card-meta">{' &ensp;|&ensp; '.join(meta_bits)}</div>

      {_db_grid(gene, prefetch)}

      <div class="consensus">
        <div class="consensus-text">{_linkify_pmids(narr.get("open_model", ""))}</div>
      </div>

      {up_block}

      <div class="ev-section">
        <div class="ev-head">Evidence <span class="ev-count">{len(discoveries)} findings</span></div>
        {_evidence_table(discoveries, cite_lookup, url_lookup)}
      </div>

      <div class="hood">
        <div class="hood-label">Under the hood</div>
        {_teleology_block(teleology, url_lookup)}
        {_corpus_block(corpus_meta)}
        {_raw_output_block(r.get("stage1_raw", ""), r.get("stage2_raw", ""))}
      </div>
    </article>
"""

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>Affinage</title>
  <link rel="preconnect" href="https://fonts.googleapis.com">
  <link href="https://fonts.googleapis.com/css2?family=Newsreader:ital,opsz,wght@0,6..72,400;0,6..72,600;1,6..72,400&family=DM+Sans:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap" rel="stylesheet">
  <style>
    :root {{
      --bg: #F8F7F4; --card: #fff; --ink: #1B1B1B; --ink2: #4A4A4A;
      --ink3: #8A8A8A; --border: #E4E2DD; --accent: #2D6A6F;
      --accent-bg: #E8F4F4;
      --hi: #2E7D32; --hi-bg: #E8F5E9;
      --med: #E65100; --med-bg: #FFF3E0;
      --lo: #C62828; --lo-bg: #FFEBEE;
      --ess: #B71C1C; --ess-bg: #FFCDD2;
      --sel: #E65100; --sel-bg: #FFE0B2;
      --noness: #2E7D32; --noness-bg: #C8E6C9;
      --serif: 'Newsreader', Georgia, serif;
      --sans: 'DM Sans', -apple-system, sans-serif;
      --mono: 'JetBrains Mono', monospace;
      --r: 6px;
    }}
    *, *::before, *::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
    html {{ scroll-behavior: smooth; }}
    body {{ font-family: var(--sans); background: var(--bg); color: var(--ink); line-height: 1.6; font-size: 14px; }}

    .layout {{ display: flex; min-height: 100vh; }}

    /* Sidebar */
    .sb {{
      width: 164px; min-width: 164px; background: var(--ink); color: #fff;
      padding: 1.25rem 0; position: sticky; top: 0; height: 100vh;
      overflow-y: auto; z-index: 50;
    }}
    .sb-brand {{
      font-family: var(--serif); font-size: 1.05rem; font-weight: 600;
      padding: 0 1rem 0.75rem; border-bottom: 1px solid rgba(255,255,255,0.08);
      letter-spacing: -0.02em;
    }}
    .sb-label {{
      font-size: 0.58rem; font-weight: 600; text-transform: uppercase;
      letter-spacing: 0.1em; color: rgba(255,255,255,0.3);
      padding: 0.65rem 1rem 0.25rem;
    }}
    .sb-gene {{
      display: flex; justify-content: space-between; align-items: center;
      padding: 0.3rem 1rem; text-decoration: none; color: rgba(255,255,255,0.6);
      font-size: 0.78rem; transition: all 0.12s;
    }}
    .sb-gene:hover, .sb-gene.active {{ background: rgba(255,255,255,0.07); color: #fff; }}
    .sb-sym {{ font-family: var(--mono); font-weight: 500; font-size: 0.74rem; }}
    .sb-n {{
      font-size: 0.62rem; background: rgba(255,255,255,0.08);
      padding: 0.05rem 0.35rem; border-radius: 99px; min-width: 1.2rem;
      text-align: center;
    }}

    /* Main */
    .main {{ flex: 1; max-width: 920px; padding: 1.75rem 2.25rem 4rem; }}

    /* Card */
    .card {{
      background: var(--card); border: 1px solid var(--border);
      border-radius: var(--r); margin-bottom: 1.75rem; overflow: hidden;
    }}
    .card-top {{
      padding: 1.1rem 1.4rem 0.35rem;
      display: flex; justify-content: space-between; align-items: flex-start;
    }}
    .g-sym {{
      font-family: var(--mono); font-size: 1.4rem; font-weight: 700;
      letter-spacing: -0.02em;
    }}
    .g-name {{
      font-family: var(--serif); font-size: 0.9rem; font-style: italic;
      color: var(--ink2); margin-top: 0.05rem;
    }}
    .top-right {{ padding-top: 0.25rem; display: flex; align-items: center; gap: 0.5rem; }}
    .head-link {{
      color: var(--accent); text-decoration: none; font-family: var(--mono);
      font-size: 0.72rem; font-weight: 500;
    }}
    .head-link:hover {{ text-decoration: underline; }}
    .cost-pip {{
      font-family: var(--mono); font-size: 0.64rem; font-weight: 500;
      color: var(--ink3); background: #F3F2EE;
      padding: 0.1rem 0.4rem; border-radius: 3px;
    }}
    .card-meta {{
      padding: 0 1.4rem 0.85rem; font-size: 0.75rem; color: var(--ink3);
      border-bottom: 1px solid var(--border);
    }}
    .aka {{
      font-size: 0.6rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.06em; opacity: 0.6;
    }}

    /* DB grid */
    .db-grid {{
      display: grid; grid-template-columns: repeat(5, 1fr);
      border-bottom: 1px solid var(--border);
    }}
    .db-cell {{
      padding: 0.55rem 0.75rem; border-right: 1px solid var(--border);
      font-size: 0.73rem;
    }}
    .db-cell:last-child {{ border-right: none; }}
    .db-head {{
      font-size: 0.58rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.07em; color: var(--ink3); margin-bottom: 0.25rem;
    }}
    .db-sub {{ font-weight: 400; }}
    .db-ext {{ text-decoration: none; color: var(--ink3); margin-left: 0.2rem; font-size: 0.55rem; opacity: 0.5; }}
    .db-ext:hover {{ opacity: 1; }}
    .db-muted {{ color: var(--ink3); opacity: 0.4; font-size: 0.72rem; }}

    .dep-badge {{
      display: inline-block; padding: 0.12rem 0.45rem; border-radius: 3px;
      font-size: 0.66rem; font-weight: 600;
    }}
    .dep-essential {{ background: var(--ess-bg); color: var(--ess); }}
    .dep-selective {{ background: var(--sel-bg); color: var(--sel); }}
    .dep-nonessential {{ background: var(--noness-bg); color: var(--noness); }}
    .dep-nodata {{ background: #EEEDE8; color: var(--ink3); font-style: italic; }}
    .dep-stat {{ display: block; font-size: 0.64rem; color: var(--ink3); margin-top: 0.1rem; }}

    .loc-tag {{
      display: inline-block; padding: 0.08rem 0.35rem; border-radius: 3px;
      font-size: 0.64rem; font-weight: 500; margin: 0.05rem;
      background: var(--accent-bg); color: var(--accent);
    }}
    .loc-tag.rel-enhanced {{ background: var(--hi-bg); color: var(--hi); }}
    .loc-tag.rel-supported {{ background: #E3F2FD; color: #1565C0; }}
    .loc-tag.rel-approved {{ background: #FFF8E1; color: #F57F17; }}
    .loc-tag.rel-uncertain {{ background: var(--lo-bg); color: var(--lo); }}

    .spec-tag {{
      display: inline-block; padding: 0.12rem 0.45rem; border-radius: 3px;
      font-size: 0.66rem; font-weight: 600;
    }}
    .spec-enriched      {{ background: #FDECEA; color: #B71C1C; }}
    .spec-groupenriched {{ background: #FFE8D6; color: #B4520E; }}
    .spec-enhanced      {{ background: #FFF3E0; color: #E65100; }}
    .spec-low           {{ background: #E8F5E9; color: #2E7D32; }}
    .spec-none          {{ background: #EEEDE8; color: var(--ink3); font-style: italic; }}
    .spec-sub {{
      font-size: 0.64rem; color: var(--ink3); margin-top: 0.15rem;
      line-height: 1.35;
    }}

    .omim-link {{
      color: var(--accent); text-decoration: none; font-family: var(--mono); font-size: 0.66rem;
    }}
    .omim-link:hover {{ text-decoration: underline; }}

    .db-cell-wide {{ grid-column: span 1; }}
    .ppi-row {{
      margin-top: 0.3rem; padding-top: 0.25rem;
      border-top: 1px dashed var(--border); display: flex;
      flex-wrap: wrap; align-items: center; gap: 0.15rem;
    }}
    .ppi-label {{
      font-size: 0.55rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.06em; color: var(--ink3); opacity: 0.6; margin-right: 0.2rem;
    }}
    .ppi-tag {{
      display: inline-block; padding: 0.05rem 0.3rem; border-radius: 3px;
      font-size: 0.62rem; font-weight: 500; font-family: var(--mono);
      background: #F3E8FF; color: #6B21A8;
    }}

    /* Consensus */
    .consensus {{
      margin: 0.9rem 1.4rem 0; padding: 0.9rem 1.1rem;
      background: #1B2832; border-radius: var(--r);
    }}
    .consensus-text {{
      font-family: var(--serif); font-size: 0.92rem; line-height: 1.65; color: #E8E6E1;
    }}
    .pmid-link {{
      color: #81C784; text-decoration: none; font-family: var(--mono);
      font-size: 0.74rem; font-weight: 500;
    }}
    .pmid-link:hover {{ text-decoration: underline; }}

    /* UniProt function */
    .up-fn {{
      margin: 0.6rem 1.4rem 0; padding: 0.65rem 0.9rem;
      background: #F5F9F5; border-left: 3px solid #A5D6A7;
      border-radius: 0 var(--r) var(--r) 0;
      font-size: 0.8rem; color: var(--ink2); line-height: 1.5;
    }}
    .up-fn-missing {{
      background: #FAFAFA; border-left-color: #CCC; color: var(--ink3);
    }}
    .fn-tag {{
      font-size: 0.56rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.07em; color: var(--hi);
      background: #C8E6C9; padding: 0.08rem 0.3rem; border-radius: 2px;
      margin-right: 0.35rem; vertical-align: 1px;
    }}

    /* Evidence section */
    .ev-section {{ border-top: 1px solid var(--border); margin-top: 0.9rem; }}
    .ev-head {{
      font-size: 0.68rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.07em; color: var(--ink3); padding: 0.7rem 1.4rem 0.4rem;
    }}
    .ev-count {{
      font-weight: 400; text-transform: none; letter-spacing: 0;
      opacity: 0.6; margin-left: 0.3rem;
    }}
    .ev-table {{
      width: 100%; border-collapse: collapse; font-size: 0.78rem;
    }}
    .ev-table thead th {{
      text-align: left; padding: 0.35rem 0.55rem;
      font-size: 0.6rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.05em; color: var(--ink3);
      border-bottom: 2px solid var(--border); background: #FAFAF7;
    }}
    .ev-table tbody td {{
      padding: 0.4rem 0.55rem; border-bottom: 1px solid #F3F2EE; vertical-align: top;
    }}
    .ev-table tbody tr:last-child td {{ border-bottom: none; }}
    .ev-table tbody tr:hover {{ background: #FAFAF7; }}
    .ev-year {{
      font-family: var(--mono); font-weight: 500; color: var(--ink3);
      white-space: nowrap; width: 2.8rem; font-size: 0.74rem;
    }}
    .ev-finding {{ color: var(--ink); line-height: 1.4; }}
    .ev-method {{
      font-family: var(--mono); font-size: 0.68rem; color: var(--accent);
      max-width: 160px; line-height: 1.3;
    }}
    .ev-cite {{ text-align: right; width: 2.5rem; }}
    .ev-refs {{ white-space: nowrap; }}
    .th-year {{ width: 2.8rem; }}
    .th-cite {{ width: 2.5rem; text-align: right; }}

    .conf-pip {{
      font-size: 0.64rem; font-weight: 600; padding: 0.1rem 0.35rem;
      border-radius: 3px; white-space: nowrap;
    }}
    .conf-pip.c-high {{ background: var(--hi-bg); color: var(--hi); }}
    .conf-pip.c-medium {{ background: var(--med-bg); color: var(--med); }}
    .conf-pip.c-low {{ background: var(--lo-bg); color: var(--lo); }}

    .cite-num {{
      font-family: var(--mono); font-weight: 600; font-size: 0.72rem; color: var(--ink2);
    }}
    .cite-num.zero {{ opacity: 0.25; }}

    .ref-link {{
      font-family: var(--mono); font-size: 0.66rem; color: var(--accent);
      text-decoration: none;
    }}
    .ref-link:hover {{ text-decoration: underline; }}
    .ref-link.pre-ref {{ color: var(--med); font-style: italic; }}
    .ref-muted {{ font-family: var(--mono); font-size: 0.64rem; color: var(--ink3); opacity: 0.5; }}

    .pre-tag {{
      font-size: 0.55rem; font-weight: 600; text-transform: uppercase;
      background: var(--med-bg); color: var(--med); padding: 0.03rem 0.25rem;
      border-radius: 2px; letter-spacing: 0.03em; vertical-align: 1px; margin-left: 0.2rem;
    }}

    .empty-note {{
      padding: 0.8rem 1.4rem; color: var(--ink3); font-style: italic; font-size: 0.82rem;
    }}

    /* Under the hood */
    .hood {{
      border-top: 1px solid var(--border); margin-top: 0.25rem;
    }}
    .hood-label {{
      font-size: 0.58rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.1em; color: var(--ink3); opacity: 0.5;
      padding: 0.6rem 1.4rem 0.1rem;
    }}
    .hood-section {{ border-top: 1px solid #F3F2EE; }}
    .hood-head {{
      font-size: 0.7rem; font-weight: 600; color: var(--ink2);
      padding: 0.55rem 1.4rem; cursor: pointer;
      list-style: none; display: flex; align-items: center; gap: 0.5rem;
    }}
    .hood-head::-webkit-details-marker {{ display: none; }}
    .hood-head::before {{
      content: '\\25B8'; display: inline-block; transition: transform 0.15s;
      font-size: 0.6rem; color: var(--ink3);
    }}
    details[open] > .hood-head::before {{ transform: rotate(90deg); }}
    .hood-note {{
      font-weight: 400; font-size: 0.65rem; color: var(--ink3); opacity: 0.6;
    }}

    /* Teleology */
    .teleology {{ padding: 0 1.4rem 0.75rem; }}
    .t-step {{
      display: flex; gap: 0.65rem; padding: 0.45rem 0;
      border-bottom: 1px solid #F5F4F0;
    }}
    .t-step:last-child {{ border-bottom: none; }}
    .t-marker {{
      min-width: 48px; display: flex; flex-direction: column;
      align-items: center; gap: 0.1rem; padding-top: 0.1rem;
    }}
    .t-year {{ font-family: var(--mono); font-size: 0.72rem; font-weight: 500; color: var(--ink3); }}
    .t-year.open {{ font-size: 0.85rem; }}
    .t-conf {{
      font-size: 0.5rem; font-weight: 700; width: 15px; height: 15px;
      border-radius: 50%; display: flex; align-items: center;
      justify-content: center; color: white;
    }}
    .t-conf.c-high {{ background: var(--hi); }}
    .t-conf.c-medium {{ background: var(--med); }}
    .t-conf.c-low {{ background: var(--lo); }}
    .t-content {{ flex: 1; min-width: 0; }}
    .t-claim {{ font-size: 0.84rem; color: var(--ink); line-height: 1.4; font-weight: 500; }}
    .t-evidence {{ font-size: 0.74rem; color: var(--ink3); font-style: italic; margin-top: 0.1rem; }}
    .open-questions {{ margin: 0.4rem 1.4rem; padding: 0 0 0 1.2rem; color: var(--ink2); font-size: 0.8rem; }}
    .open-questions li {{ margin-bottom: 0.25rem; }}
    .t-gaps {{ margin: 0.25rem 0 0; padding: 0; list-style: none; }}
    .t-gaps li {{
      font-size: 0.72rem; color: #8D6E12; padding-left: 1rem;
      position: relative; line-height: 1.35; margin-bottom: 0.05rem;
    }}
    .t-gaps li::before {{ content: '\\2192'; position: absolute; left: 0; color: #C9A82C; font-size: 0.65rem; }}

    /* Raw output */
    .raw-output {{ padding: 0 1.4rem 0.75rem; }}
    .raw-label {{
      font-size: 0.62rem; font-weight: 700; text-transform: uppercase;
      letter-spacing: 0.06em; color: var(--ink3); margin: 0.5rem 0 0.2rem;
    }}
    .raw-pre {{
      font-family: var(--mono); font-size: 0.65rem; line-height: 1.4;
      color: var(--ink2); background: #F5F4F0; border-radius: 4px;
      padding: 0.6rem 0.8rem; overflow-x: auto; max-height: 300px;
      overflow-y: auto; white-space: pre-wrap; word-break: break-word;
    }}

    footer {{
      text-align: center; padding: 1.5rem; font-size: 0.68rem;
      color: var(--ink3); opacity: 0.5;
    }}

    @media (max-width: 768px) {{
      .sb {{ display: none; }}
      .main {{ padding: 1rem; }}
      .db-grid {{ grid-template-columns: repeat(2, 1fr); }}
    }}
  </style>
</head>
<body>
<div class="layout">
  <nav class="sb">
    <div class="sb-brand">Affinage</div>
    <div class="sb-label">{len(records)} genes</div>
    {sidebar_items}
  </nav>
  <div class="main">
    {cards or '<p class="empty-note">No records found.</p>'}
    <footer>Generated by Affinage &middot; LLM-extracted mechanistic annotations</footer>
  </div>
</div>
<script>
const cards = document.querySelectorAll('.card');
const links = document.querySelectorAll('.sb-gene');
const obs = new IntersectionObserver(entries => {{
  entries.forEach(e => {{
    if (e.isIntersecting) {{
      links.forEach(l => l.classList.remove('active'));
      const a = document.querySelector(`.sb-gene[href="#${{e.target.id}}"]`);
      if (a) a.classList.add('active');
    }}
  }});
}}, {{ threshold: 0.2 }});
cards.forEach(c => obs.observe(c));
</script>
</body>
</html>"""


def main():
    from datetime import datetime
    print("Loading gene records...")
    records = load_records()
    if not records:
        print("No JSON files found in results/.")
        sys.exit(1)
    print(f"Found {len(records)} record(s): {[r.get('gene', '?') for r in records]}")
    html = build_html(records)
    RESULTS_DIR.mkdir(exist_ok=True)
    ts = datetime.now().strftime("%Y-%m-%dT%H%M%S")
    timestamped = RESULTS_DIR / f"viewer_{ts}.html"
    timestamped.write_text(html, encoding="utf-8")
    OUT_FILE.write_text(html, encoding="utf-8")
    print(f"Viewer saved: {timestamped} (also -> viewer.html)")


if __name__ == "__main__":
    main()
