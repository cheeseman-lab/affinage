"""Fetch UniProt FUNCTION-annotation evidence provenance (ECO codes) for every
Affinage gene, so the coverage figure can bin UniProt by *evidence* (experimental
vs inferred) instead of by string length. Free (UniProt REST). Writes
results/uniprot_evidence.csv: gene, accession, function_evidence_tier.

Tiers (from the strongest ECO code on any FUNCTION comment text):
  experimental   - ECO:0000269 (experimental evidence)
  by_similarity  - ECO:0000250 / 0000255 / 0000256 / 0000259 (homology / model)
  curator        - ECO:0000305 (curator inference)
  unattributed   - has a FUNCTION comment but no evidence code
  none           - no FUNCTION comment at all

    python scripts/fetch_uniprot_evidence.py
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PREP = ROOT / "results" / ".prep"
OUT = ROOT / "results" / "uniprot_evidence.csv"

_EXP = {"ECO:0000269"}
_SIM = {"ECO:0000250", "ECO:0000255", "ECO:0000256", "ECO:0000259"}
_CUR = {"ECO:0000305"}


def tier_from_ecos(ecos: set[str], has_function: bool) -> str:
    if ecos & _EXP:
        return "experimental"
    if ecos & _SIM:
        return "by_similarity"
    if ecos & _CUR:
        return "curator"
    return "unattributed" if has_function else "none"


def fetch_all() -> dict[str, str]:
    """accession -> tier, for all human reviewed entries (cursor-paginated)."""
    base = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": "(organism_id:9606) AND (reviewed:true)",
        "format": "json",
        "fields": "accession,cc_function",
        "size": "500",
    }
    url = base + "?" + urllib.parse.urlencode(params)
    acc_tier: dict[str, str] = {}
    page = 0
    while url:
        req = urllib.request.Request(url, headers={"Accept-Encoding": "identity"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            raw = resp.read()
            if raw[:2] == b"\x1f\x8b":  # gzip magic bytes (defensive)
                raw = gzip.GzipFile(fileobj=io.BytesIO(raw)).read()
            data = json.loads(raw)
            link = resp.headers.get("Link", "")
        for e in data.get("results", []):
            acc = e.get("primaryAccession")
            ecos: set[str] = set()
            has_fn = False
            for c in e.get("comments", []):
                if c.get("commentType") == "FUNCTION":
                    has_fn = True
                    for t in c.get("texts", []):
                        for ev in t.get("evidences", []):
                            code = ev.get("evidenceCode")
                            if code:
                                ecos.add(code)
            if acc:
                acc_tier[acc] = tier_from_ecos(ecos, has_fn)
        page += 1
        # next-page cursor lives in the Link header (rel="next"); the URL itself
        # contains commas (fields=accession,cc_function) so match the <...> span.
        import re as _re

        m = _re.search(r'<([^>]+)>\s*;\s*rel="next"', link)
        url = m.group(1) if m else ""
        print(f"  page {page}: {len(acc_tier)} accessions so far", flush=True)
    return acc_tier


def main() -> None:
    print("fetching UniProt human reviewed FUNCTION evidence...", flush=True)
    acc_tier = fetch_all()
    print(f"got {len(acc_tier)} accessions", flush=True)

    rows = []
    from collections import Counter

    tally = Counter()
    for p in sorted(PREP.glob("*.json")):
        gene = p.stem
        try:
            uni = json.loads(p.read_text()).get("prefetch_data", {}).get("uniprot", {}) or {}
        except Exception:
            uni = {}
        acc = uni.get("accession")
        tier = acc_tier.get(acc, "none") if acc else "none"
        rows.append([gene, acc or "", tier])
        tally[tier] += 1

    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "accession", "function_evidence_tier"])
        w.writerows(rows)
    print(f"\nwrote {OUT} ({len(rows)} genes)")
    for k in ("experimental", "by_similarity", "curator", "unattributed", "none"):
        print(f"   {k:14} {tally[k]:6}")


if __name__ == "__main__":
    main()
