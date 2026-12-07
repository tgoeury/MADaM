# MADaM container: Python package + external tools (MAFFT, BLAST+).
#
# Build : docker build -t madam .
# Run   : docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/data" madam -a classify -c my.ini
#
# The working directory is /data: mount the folder holding the configuration,
# the reads and the metadata there. Relative paths of the configuration file are
# resolved from it, and the database, logs and results are written in it.

FROM python:3.12-slim-bookworm

LABEL org.opencontainers.image.title="MADaM" \
      org.opencontainers.image.description="Multiplexed Amplicon Data Miner: unsupervised identification of true sequences in pooled amplicon sequencing data" \
      org.opencontainers.image.licenses="GPL-3.0"

RUN apt-get update \
    && apt-get install -y --no-install-recommends mafft ncbi-blast+ \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/madam
COPY pyproject.toml README.md ./
COPY src ./src
RUN pip install --no-cache-dir . && rm -rf /opt/madam

# Writable locations for any user id (docker run -u): matplotlib cache, HOME
ENV MPLCONFIGDIR=/tmp/matplotlib \
    HOME=/tmp \
    PYTHONUNBUFFERED=1

WORKDIR /data
ENTRYPOINT ["madam"]
CMD ["--help"]
