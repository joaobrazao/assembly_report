#!/usr/bin/env bash
# Renders the report template from the example results model (report/example/results.json).
# The pipeline renders the real report the same way, from results collected in the run.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(dirname "$here")"
build="$here/build"
rm -rf "$build" && mkdir -p "$build" && cp -r "$here/assets" "$build/"
docker run --rm -u "$(id -u):$(id -g)" -v "$root:$root" -w "$here" appgenomics/pytools:1.0 bash -c "
    python3 example/make_example_results.py &&
    python3 $root/bin/render_report_inputs.py example/results.json $build/_generated --example \
        --template report.qmd --qmd_out $build/report.qmd"
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$root:$root" -w "$build" \
    ghcr.io/quarto-dev/quarto@sha256:f3bf09558036c4f9995a8d90fe76a11eca58a58e279cd4da5ce07b7cf1028d11 \
    quarto render report.qmd
mv "$build/report.html" "$build/report.docx" "$here/"
