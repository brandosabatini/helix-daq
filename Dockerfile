FROM python:3.12-slim

LABEL org.opencontainers.image.title="HelixDAQ"
LABEL org.opencontainers.image.description="Educational genomic sequence pipeline inspired by DAQ trigger systems"
LABEL org.opencontainers.image.licenses="GPL-3.0-only"

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src/ ./src/
COPY tests/ ./tests/
COPY data/ ./data/
COPY main.py ./
RUN python -m pip install --no-cache-dir ".[dev]" \
    && python -m pytest -v

CMD ["python", "main.py"]
