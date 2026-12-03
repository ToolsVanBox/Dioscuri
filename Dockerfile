# syntax=docker/dockerfile:1
# Dioscuri 1.0.0
# No ENTRYPOINT on purpose: with Docker (e.g. Google Batch) Nextflow appends its task command to an ENTRYPOINT, which
# breaks the task. Call the script explicitly: python /dioscuri/dioscuri.py ...
FROM python:3.12-slim

# procps: 'ps' is needed by Nextflow for task metrics
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /dioscuri
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY dioscuri.py dioscuri_batch.py README.md CHANGELOG.md LICENSE ./
RUN chmod +x /dioscuri/dioscuri.py /dioscuri/dioscuri_batch.py && python /dioscuri/dioscuri.py --version \
 && python /dioscuri/dioscuri_batch.py --help > /dev/null
ENV PATH="/dioscuri:${PATH}" \
    MPLCONFIGDIR=/tmp/dioscuri_mpl
