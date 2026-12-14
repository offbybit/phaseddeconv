# PhasedDeconv v1.0.0 — Lightweight Reproducible Container (Python 3.11 + NumPy only)
FROM python:3.11-slim

LABEL org.opencontainers.image.title="PhasedDeconv" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.description="Zero-IVT post-Dorado ONT SQK-RNA004 multi-modification calibration, read-level crosstalk deconvolution, and single-molecule cis co-modification engine." \
      org.opencontainers.image.licenses="MIT"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

# Install runtime dependencies and package cleanly
COPY pyproject.toml requirements.txt README.md LICENSE ./
COPY phaseddeconv/ ./phaseddeconv/
COPY tests/ ./tests/
COPY examples/ ./examples/

RUN pip install --no-cache-dir -r requirements.txt && \
    pip install --no-cache-dir --no-deps . && \
    python3 tests/test_core.py && \
    python3 examples/run_demo.py

# Use a non-root user for safe execution on HPC/cloud/local mounts
RUN useradd -m -u 1000 pduser
USER pduser
WORKDIR /data

ENTRYPOINT ["phaseddeconv"]
CMD ["--help"]
