# Image for bin/plot_mitogenome.py. pyCirclize has no biocontainer (not on bioconda).
# Build: docker build -t appgenomics/pycirclize:1.10.1 containers/pycirclize
FROM python:3.12-slim
RUN pip install --no-cache-dir pycirclize==1.10.1 && apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
ENV MPLCONFIGDIR=/tmp
