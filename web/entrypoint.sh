#!/bin/sh
# First-boot DB seed: if /data/affinage.db isn't on the volume yet, download
# it from the Railway S3-compatible bucket. Persists across restarts because
# /data is a Railway persistent volume.
#
# Force-refresh override: set the env var S3_FORCE_REFRESH=1 to delete the
# on-volume copy and re-download from S3 even if the file is present. Used
# after a schema migration when the volume's cached DB is stale relative to
# the wheel's Pydantic + SQL expectations. Unset the var after the pod has
# successfully booted with the new DB so subsequent restarts skip the
# 50-second download.
set -e

DB_PATH="${AFFINAGE_DB_PATH:-/data/affinage.db}"
mkdir -p "$(dirname "$DB_PATH")"

if [ "$S3_FORCE_REFRESH" = "1" ] && [ -f "$DB_PATH" ]; then
    echo "[entrypoint] S3_FORCE_REFRESH=1 — removing $DB_PATH ($(stat -c %s "$DB_PATH") bytes) before re-download"
    rm -f "$DB_PATH"
fi

if [ -f "$DB_PATH" ] && [ -s "$DB_PATH" ]; then
    echo "[entrypoint] DB present at $DB_PATH ($(stat -c %s "$DB_PATH") bytes), skipping download"
else
    : "${S3_ENDPOINT:?missing S3_ENDPOINT}"
    : "${S3_BUCKET:?missing S3_BUCKET}"
    : "${S3_ACCESS_KEY:?missing S3_ACCESS_KEY}"
    : "${S3_SECRET_KEY:?missing S3_SECRET_KEY}"
    echo "[entrypoint] DB not found; downloading from bucket $S3_BUCKET..."
    python -c "
import boto3, os, time, sys
s3 = boto3.client(
    's3',
    endpoint_url=os.environ['S3_ENDPOINT'],
    aws_access_key_id=os.environ['S3_ACCESS_KEY'],
    aws_secret_access_key=os.environ['S3_SECRET_KEY'],
    region_name=os.environ.get('S3_REGION', 'auto'),
)
t0 = time.time()
s3.download_file(os.environ['S3_BUCKET'], 'affinage.db', os.environ.get('AFFINAGE_DB_PATH', '/data/affinage.db'))
print(f'[entrypoint] downloaded in {time.time()-t0:.0f}s', file=sys.stderr)
"
fi

exec uvicorn affinage_web.server:app --host 0.0.0.0 --port "${PORT:-8000}"
