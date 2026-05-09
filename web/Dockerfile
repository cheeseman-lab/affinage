FROM python:3.11-slim

WORKDIR /app

# Install package + deps. boto3 is needed for the entrypoint's first-boot
# download of the SQLite DB from a Railway S3-compatible bucket.
COPY pyproject.toml LICENSE ./
COPY src/ ./src/
RUN pip install --no-cache-dir . boto3

# Railway sets PORT env var; AFFINAGE_DB_PATH must point at a Railway volume mount
ENV AFFINAGE_DB_PATH=/data/affinage.db
EXPOSE 8000

COPY entrypoint.sh /entrypoint.sh
RUN chmod +x /entrypoint.sh

CMD ["/entrypoint.sh"]
