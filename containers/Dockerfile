# wafel 0.2.0. Every version below is the one the test suite was run against.
FROM python:3.13-slim

# procps: Nextflow needs `ps` inside the container to collect task metrics
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
    numpy==2.5.3 \
    scipy==1.18.1 \
    pandas==3.0.5 \
    pysam==0.24.1 \
    numba==0.68.1 \
    matplotlib==3.11.2

WORKDIR /opt/wafel
COPY pyproject.toml README.md ./
COPY src ./src
RUN pip install --no-cache-dir --no-deps .

# numba caches compiled functions next to the package unless told otherwise; containers are read-only
ENV NUMBA_CACHE_DIR=/tmp/numba_cache
CMD ["wafel", "--help"]
