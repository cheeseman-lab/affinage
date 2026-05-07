FROM python:3.11-slim

WORKDIR /app

# Install package + deps
COPY pyproject.toml ./
COPY src/ ./src/
RUN pip install --no-cache-dir .

# Railway sets PORT env var; AFFINAGE_DB_PATH must point at a Railway volume mount
ENV AFFINAGE_DB_PATH=/data/affinage.db
EXPOSE 8000

CMD ["sh", "-c", "uvicorn affinage_web.server:app --host 0.0.0.0 --port ${PORT:-8000}"]
