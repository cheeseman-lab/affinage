import os
import subprocess
import sys
from pathlib import Path

from affinage_web import submissions as S
from affinage_web.doi import ResolvedDOI


def test_cli_list_and_hide(tmp_path):
    dbp = tmp_path / "subs.db"
    row = S.add("LENG8", "A", "r", ResolvedDOI("10.1/x", "T", "c", 2024), "h", path=dbp)
    env = {**os.environ, "AFFINAGE_SUBMISSIONS_DB_PATH": str(dbp)}
    web_dir = Path(__file__).parent.parent
    out = subprocess.run(
        [sys.executable, "scripts/moderate_submissions.py", "list"],
        cwd=str(web_dir),
        env=env,
        capture_output=True,
        text=True,
    )
    assert "LENG8" in out.stdout
    subprocess.run(
        [sys.executable, "scripts/moderate_submissions.py", "hide", str(row["id"])],
        cwd=str(web_dir),
        env=env,
        check=True,
    )
    assert S.list_for_gene("LENG8", path=dbp) == []
