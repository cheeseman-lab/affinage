"""Routes for community 'missed literature' submissions."""

from __future__ import annotations

import os

from fastapi import APIRouter, Header, HTTPException, Request
from pydantic import BaseModel

from affinage_web import db, doi, submissions

router = APIRouter()


def _client_ip(request: Request) -> str:
    # Behind Railway's proxy, request.client.host is the proxy; the real client
    # is the first hop in X-Forwarded-For. Fall back to the direct peer.
    xff = request.headers.get("x-forwarded-for", "")
    if xff:
        return xff.split(",")[0].strip()
    return (request.client.host if request.client else "") or ""


class SubmitBody(BaseModel):
    submitter: str = ""
    doi: str = ""
    reason: str = ""
    website: str = ""  # honeypot


@router.post("/gene/{symbol}/missed-literature")
def submit(symbol: str, body: SubmitBody, request: Request):
    if not submissions.enabled():
        raise HTTPException(403, "Submissions are currently disabled.")
    if body.website.strip():  # bot filled the honeypot
        return {"dropped": True}

    submitter = body.submitter.strip()
    reason = body.reason.strip()
    if not submitter or len(submitter) > 80 or not reason or len(reason) > 500:
        raise HTTPException(400, "Name and reason are required (name ≤80, reason ≤500).")

    iph = submissions.ip_hash(_client_ip(request))
    if submissions.recent_count(iph) >= submissions.rate_per_hour():
        raise HTTPException(429, "Too many submissions from your network; try later.")
    if submissions.recent_count_global() >= submissions.global_per_hour():
        raise HTTPException(429, "The submission queue is busy right now; try later.")

    try:
        resolved = doi.validate_and_resolve(body.doi)
    except doi.DOIError as e:
        raise HTTPException(e.status, e.message)

    canonical = db.resolve_symbol(symbol)[0]
    try:
        return submissions.add(canonical, submitter, reason, resolved, iph)
    except submissions.DuplicateError as e:
        raise HTTPException(409, str(e))


@router.delete("/missed-literature/{sid}")
def remove(sid: int, x_admin_token: str = Header(default="")):
    expected = os.environ.get("AFFINAGE_ADMIN_TOKEN", "")
    if not expected or x_admin_token != expected:
        raise HTTPException(401, "Unauthorized.")
    return {"ok": submissions.hide(sid)}
