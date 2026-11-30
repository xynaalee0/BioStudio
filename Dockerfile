# Stage 1: Build React + Vite Web Studio static assets
FROM node:22-alpine AS frontend-builder

WORKDIR /app/frontend
COPY frontend/package.json frontend/package-lock.json ./
RUN npm ci

COPY frontend/ ./
RUN npm run build

# Stage 2: Lightweight Python runtime for BioTool API & Web Studio
FROM python:3.12-slim AS runtime

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    PATH="/app/.venv/bin:$PATH" \
    PORT=10000

WORKDIR /app

COPY --from=ghcr.io/astral-sh/uv:0.11 /uv /bin/uv

COPY pyproject.toml uv.lock README.md ./
RUN uv sync --frozen --no-dev --extra web --no-install-project

COPY src/ ./src/
COPY examples/ ./examples/
COPY --from=frontend-builder /app/src/biotool/static ./src/biotool/static

RUN uv sync --frozen --no-dev --extra web --no-editable

RUN addgroup --system appuser && adduser --system --ingroup appuser appuser \
    && chown -R appuser:appuser /app
USER appuser

EXPOSE 10000

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
    CMD python -c "import os, urllib.request; urllib.request.urlopen(f'http://127.0.0.1:{os.environ.get(\"PORT\", \"10000\")}/api/health', timeout=3)" || exit 1

CMD ["sh", "-c", "biotool serve --host 0.0.0.0 --port ${PORT:-10000}"]
