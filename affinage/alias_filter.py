"""F2a — build a contamination-safe [Title] query term list.

Drops any alias that is itself a *canonical HGNC symbol for a different
gene*, because searching that alias as a title token pulls the other gene's
literature (the symmetric-alias / R2 failure mode). The query symbol itself
is always retained and placed first.

HGNC is a naming authority for symbol identity — using it to decide which
tokens are safe to search does NOT violate the 'no human literature
curation' principle; it never decides which papers count.
"""

from __future__ import annotations


def safe_query_terms(
    gene: str,
    aliases: list[str],
    canonical_universe: set[str],
    max_aliases: int = 5,
) -> list[str]:
    """Return [gene] + safe aliases (up to max_aliases), dropping any alias
    that is itself a canonical symbol for a different gene."""
    gene_u = gene.upper()
    universe_u = {c.upper() for c in canonical_universe}  # built once, not per alias
    out = [gene]
    for a in aliases:
        if len(out) - 1 >= max_aliases:
            break
        if not a or a.upper() == gene_u:
            continue
        # Collision risk: alias is a canonical symbol for some *other* gene.
        if a.upper() in universe_u and a.upper() != gene_u:
            continue
        out.append(a)
    return out
