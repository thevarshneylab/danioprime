# Standalone container image for Google Cloud Run or self-hosting.
# Zero third-party Python dependencies; serves the static workbench from docs/
# and executes primer designs natively via `danioprime serve`.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PORT=8080 \
    DANIOPRIME_STATIC_DIR=/app/docs

WORKDIR /app

COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY docs ./docs

RUN pip install --no-cache-dir --no-deps .

EXPOSE 8080

HEALTHCHECK --interval=30s --timeout=5s --start-period=5s --retries=3 \
    CMD python3 -c "import os, urllib.request; urllib.request.urlopen(f'http://127.0.0.1:{os.environ.get(\"PORT\", \"8080\")}/api/health', timeout=3)"

CMD ["sh", "-c", "danioprime serve --host 0.0.0.0 --port ${PORT:-8080} --static-dir /app/docs"]
