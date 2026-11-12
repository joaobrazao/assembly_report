#!/usr/bin/env bash
# Renders report.qmd to HTML and Word with the Quarto container.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$here:$here" -w "$here" \
    ghcr.io/quarto-dev/quarto@sha256:f3bf09558036c4f9995a8d90fe76a11eca58a58e279cd4da5ce07b7cf1028d11 \
    quarto render report.qmd
