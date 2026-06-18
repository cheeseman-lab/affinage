"""Validate + resolve DOIs against Crossref for missed-literature submissions."""
from __future__ import annotations

import re
from dataclasses import dataclass

import httpx

_CROSSREF = "https://api.crossref.org/works/"
_UA = "affinage/1.0 (+https://affinage.wi.mit.edu; mailto:matteo.dibernardo@gmail.com)"
_SHAPE = re.compile(r"^10\.\d{4,9}/\S+$")
_TIMEOUT = 8.0


@dataclass(frozen=True)
class ResolvedDOI:
    doi: str
    title: str
    citation: str
    year: int | None


class DOIError(Exception):
    def __init__(self, message: str, status: int):
        super().__init__(message)
        self.message = message
        self.status = status


def normalize(raw: str) -> str:
    s = (raw or "").strip()
    s = re.sub(r"^https?://(dx\.)?doi\.org/", "", s, flags=re.I)
    s = re.sub(r"^doi:", "", s, flags=re.I)
    return s.strip().lower()


def _crossref_get(doi: str) -> dict:
    try:
        resp = httpx.get(_CROSSREF + doi, headers={"User-Agent": _UA},
                         timeout=_TIMEOUT, follow_redirects=True)
    except httpx.HTTPError:
        raise DOIError("Could not verify the DOI right now; please try again.", 502)
    if resp.status_code == 404:
        raise DOIError("That DOI was not found in Crossref.", 404)
    if resp.status_code != 200:
        raise DOIError("Could not verify the DOI right now; please try again.", 502)
    return resp.json().get("message", {})


def _citation(msg: dict, year: int | None) -> str:
    authors = msg.get("author") or []
    fam = (authors[0].get("family") if authors else None) or "Unknown"
    journal = (msg.get("container-title") or [None])[0] or "n/a"
    suffix = " et al." if len(authors) > 1 else ""
    yr = f" {year}" if year else ""
    return f"{fam}{suffix}, {journal}{yr}"


def validate_and_resolve(raw: str) -> ResolvedDOI:
    doi = normalize(raw)
    if not _SHAPE.match(doi):
        raise DOIError("That does not look like a valid DOI (expected 10.xxxx/...).", 400)
    msg = _crossref_get(doi)
    title = (msg.get("title") or [None])[0]
    if not title:
        raise DOIError("Crossref returned no title for that DOI.", 404)
    parts = (msg.get("published") or {}).get("date-parts") or [[None]]
    year = parts[0][0] if parts and parts[0] else None
    return ResolvedDOI(doi=doi, title=title.strip(), citation=_citation(msg, year), year=year)
