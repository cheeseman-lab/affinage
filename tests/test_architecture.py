"""Lightweight repository hygiene guardrails."""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_no_stray_root_python_or_notebook_files() -> None:
    stray = sorted(
        p.name for p in REPO_ROOT.iterdir() if p.is_file() and p.suffix in {".py", ".ipynb"}
    )
    assert stray == [], f"Stray script/notebook files in repo root: {stray}"


def test_no_hardcoded_lab_or_tmp_paths_in_library() -> None:
    offenders: list[str] = []
    forbidden = ("/lab/", '"/tmp/', "'/tmp/")
    for path in sorted((REPO_ROOT / "affinage").rglob("*.py")):
        rel = path.relative_to(REPO_ROOT)
        for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            for needle in forbidden:
                if needle in line:
                    offenders.append(f"{rel}:{lineno}: contains {needle!r}")
    assert offenders == [], "Hardcoded host/tmp paths in affinage/:\n" + "\n".join(offenders)
