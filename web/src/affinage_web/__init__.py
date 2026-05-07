"""Affinage web service: FastAPI + FastMCP over the Affinage SQLite DB."""

from affinage_web.server import app  # re-export uvicorn entrypoint

__all__ = ["app"]
__version__ = "0.1.0"
