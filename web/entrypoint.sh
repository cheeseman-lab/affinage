#!/bin/sh
# First-boot DB seed: if /data/affinage.db isn't on the volume yet, download
# it from the Railway S3-compatible bucket. Persists across restarts because
# /data is a Railway persistent volume.
set -e

DB_PATH="${AFFINAGE_DB_PATH:-/data/affinage.db}"
mkdir -p "$(dirname "$DB_PATH")"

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
