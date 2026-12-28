"""Upload the local Affinage SQLite DB to the S3-compatible bucket the
Railway service seeds from.

The web pod's `entrypoint.sh` downloads key `affinage.db` from `$S3_BUCKET`
onto its persistent volume on first boot (and re-downloads when
`S3_FORCE_REFRESH=1`). This is the matching *upload* side: after regenerating
`results/affinage.db` locally (e.g. rerunning `scripts/detect_audit_flags.py`),
push it here, then force the pod to re-download.

Credentials come from the same env vars the pod uses, so the easiest
invocation injects them straight from Railway:

    railway run python web/scripts/push_db_to_s3.py

or export `S3_ENDPOINT` / `S3_BUCKET` / `S3_ACCESS_KEY` / `S3_SECRET_KEY`
(and optionally `S3_REGION`) yourself.

After a successful upload, refresh the live pod:

    railway variables --set "S3_FORCE_REFRESH=1"
    railway redeploy
    # once healthy:
    railway variables --set "S3_FORCE_REFRESH=0"
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_DB = REPO / "results" / "affinage.db"
DEFAULT_KEY = "affinage.db"

_REQUIRED = ("S3_ENDPOINT", "S3_BUCKET", "S3_ACCESS_KEY", "S3_SECRET_KEY")


def main() -> None:
    ap = argparse.ArgumentParser(description="Upload results/affinage.db to the Railway S3 bucket.")
    ap.add_argument("--db", type=Path, default=DEFAULT_DB, help="Local SQLite file to upload")
    ap.add_argument(
        "--key", default=DEFAULT_KEY, help="Destination object key (default: affinage.db)"
    )
    ap.add_argument("--dry-run", action="store_true", help="Show what would happen, do not upload")
    args = ap.parse_args()

    if not args.db.exists() or args.db.stat().st_size == 0:
        sys.exit(f"DB not found or empty: {args.db}")

    size = args.db.stat().st_size
    bucket = os.environ.get("S3_BUCKET", "<unset>")
    print(f"Uploading {args.db} ({size / 1e9:.2f} GB) -> s3://{bucket}/{args.key}")
    if args.dry_run:
        print("(dry run — not uploading)")
        return

    missing = [v for v in _REQUIRED if not os.environ.get(v)]
    if missing:
        sys.exit(
            "Missing S3 env vars: "
            + ", ".join(missing)
            + "\nRun via `railway run python web/scripts/push_db_to_s3.py` to inject them."
        )

    import boto3  # imported late so --help / --dry-run work without the dependency

    bucket = os.environ["S3_BUCKET"]

    s3 = boto3.client(
        "s3",
        endpoint_url=os.environ["S3_ENDPOINT"],
        aws_access_key_id=os.environ["S3_ACCESS_KEY"],
        aws_secret_access_key=os.environ["S3_SECRET_KEY"],
        region_name=os.environ.get("S3_REGION", "auto"),
    )
    t0 = time.time()
    s3.upload_file(str(args.db), bucket, args.key)
    dt = time.time() - t0

    remote = s3.head_object(Bucket=bucket, Key=args.key)["ContentLength"]
    if remote != size:
        sys.exit(f"Upload size mismatch (local {size}, remote {remote}); re-run before refreshing.")
    print(f"Uploaded in {dt:.0f}s; remote size {remote / 1e9:.2f} GB matches local.")
    print("Next: railway variables --set S3_FORCE_REFRESH=1 && railway redeploy")


if __name__ == "__main__":
    main()
