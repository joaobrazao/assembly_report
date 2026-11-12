# Image for the Python scripts in bin/ (mitogenome map, QC summaries, report inputs).
# Build: docker build -t appgenomics/pytools:1.0 containers/pytools
FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/* \
 && pip install --no-cache-dir pycirclize==1.10.1 pyyaml==6.0.2
ENV MPLCONFIGDIR=/tmp
