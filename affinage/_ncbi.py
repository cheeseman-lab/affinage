"""Shared NCBI E-utilities throttle.

A single global lock so parallel workers (e.g. prefetch ThreadPoolExecutor)
collectively respect NCBI's rate limit. 10 req/s with an API key, 3 req/s
without. The throttle serializes the short "time the request starts" moment,
not the network call itself — workers still overlap on I/O.
"""

from __future__ import annotations

import os
import threading
import time

_lock = threading.Lock()
_last_call = [0.0]

# 10 req/s with API key, 3 req/s without. Small headroom built in.
MIN_INTERVAL = 0.11 if os.environ.get("NCBI_API_KEY") else 0.35


def throttle() -> None:
    """Block until the next NCBI call is allowed under the shared rate limit."""
    with _lock:
        elapsed = time.time() - _last_call[0]
        if elapsed < MIN_INTERVAL:
            time.sleep(MIN_INTERVAL - elapsed)
        _last_call[0] = time.time()
