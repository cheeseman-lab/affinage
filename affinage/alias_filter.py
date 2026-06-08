"""Build a contamination-safe [Title] query term list.

An HGNC alias is unsafe to search as a title token when it is *also claimed by a
different gene* — searching it pulls the other gene's literature. There are two
flavours, both handled here:

  (a) the alias is another gene's *approved symbol* (e.g. PYDC1's alias POP1 is
      the gene POP1); and
  (b) the alias is shared with another gene's *alias/previous symbol* — the more
      common and previously-missed case (e.g. MCT4 is an alias of *both* SLC16A3
      and SLC16A4, so searching MCT4 for SLC16A4 floods it with SLC16A3 papers).

The fix is symmetric: an alias claimed by >1 gene is dropped from *every*
claimant's query. This is safe because the gene's own canonical symbol is never
filtered (it is always retained and placed first), so a gene that legitimately
*owns* an alias-equal-to-an-approved-symbol keeps searching under its symbol; only
the spurious claimant loses the token. For alias-vs-alias collisions both genes
fall back to their canonical symbols — a bounded recall cost that eliminates
cross-gene contamination (precision over recall).

The collision data (`alias_owners`: token -> set of claiming canonical symbols) is
built from the HGNC naming authority. Using HGNC to decide which *tokens* are safe
to search does NOT violate the 'no human literature curation' principle — it never
decides which papers count.
"""

from __future__ import annotations


def build_alias_owners(docs: list[dict]) -> dict[str, set[str]]:
    """Map each HGNC token (approved symbol, alias, or previous symbol) to the set
    of approved canonical symbols that claim it. A token claimed by >1 symbol is
    ambiguous. Approved symbols are recorded as owning themselves so an alias that
    equals another gene's approved symbol is also detected.
    """
    owners: dict[str, set[str]] = {}
    for d in docs:
        if d.get("status") != "Approved":
            continue
        sym = (d.get("symbol") or "").strip().upper()
        if not sym:
            continue
        owners.setdefault(sym, set()).add(sym)  # approved symbol owns itself
        for key in ("alias_symbol", "prev_symbol"):
            v = d.get(key) or []
            if isinstance(v, str):
                v = [v]
            for a in v:
                a = (a or "").strip().upper()
                if a:
                    owners.setdefault(a, set()).add(sym)
    return owners


def unambiguous_aliases(
    gene: str, aliases: list[str], alias_owners: dict[str, set[str]] | None
) -> list[str]:
    """Subset of `aliases` claimed by no gene other than `gene`.

    Used to keep ambiguous aliases (e.g. MCT4, shared with SLC16A3) out of the
    generation prompt — so the model is never told a wrong-gene token "refers to
    the same gene" — while preserving unambiguous synonyms (e.g. MEIOK21 for
    BRME1) for recall. With no owners map, returns the aliases unchanged.
    """
    if not alias_owners:
        return list(aliases)
    g = gene.upper()
    return [
        a
        for a in aliases
        if a and a.upper() != g and not (alias_owners.get(a.upper(), set()) - {g})
    ]


def safe_query_terms(
    gene: str,
    aliases: list[str],
    canonical_universe: set[str] | dict[str, set[str]] | None,
    max_aliases: int = 5,
) -> list[str]:
    """Return [gene] + safe aliases (up to max_aliases), dropping any alias that
    is ambiguous (claimed by a different gene).

    `canonical_universe` may be either:
      - a ``dict`` alias-owners map (token -> claiming symbols): an alias is
        dropped when *another* gene claims it (catches both flavours above); or
      - a ``set`` of canonical symbols (legacy): an alias is dropped only when it
        equals another gene's approved symbol (flavour (a) only); or
      - ``None``: no filtering.
    """
    gene_u = gene.upper()
    owners = canonical_universe if isinstance(canonical_universe, dict) else None
    legacy = (
        {c.upper() for c in canonical_universe}
        if isinstance(canonical_universe, (set, frozenset))
        else None
    )
    out = [gene]
    for a in aliases:
        if len(out) - 1 >= max_aliases:
            break
        if not a or a.upper() == gene_u:
            continue
        au = a.upper()
        if owners is not None:
            ambiguous = bool(owners.get(au, set()) - {gene_u})
        elif legacy is not None:
            ambiguous = au in legacy  # another gene's approved symbol (au != gene_u)
        else:
            ambiguous = False
        if ambiguous:
            continue
        out.append(a)
    return out
