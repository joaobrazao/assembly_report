#!/usr/bin/env bash
# Builds the synthetic test set in $1 (default /tmp/ag_synthetic): reads BAM, Kraken2
# viral database, and zebrafish proteins/genome region for the annotation stages.
set -euo pipefail
out=${1:-/tmp/ag_synthetic}
here="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$out"/{data,ext,krakendb}
cd "$out"
fetch() { curl -sf --max-time 120 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$1&rettype=fasta&retmode=text" -o "ext/$1.fa"; sleep 1; }
[ -s ext/NC_002333.2.fa ] || fetch NC_002333.2      # zebrafish mitogenome
[ -s ext/NC_001416.1.fa ] || fetch NC_001416.1      # phage lambda (contaminant)
[ -s data/reads.fastq ] || python3 -I "$here/make_synthetic.py" data/reads.fastq ext/NC_002333.2.fa ext/NC_001416.1.fa
[ -s data/reads.bam ] || docker run --rm -u "$(id -u):$(id -g)" -v "$out:$out" -w "$out/data" \
    quay.io/biocontainers/samtools:1.25--h9dcdb79_0 samtools import -0 reads.fastq \
    -r ID:test -r 'DS:runid=x basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.0.0' -r PL:ONT -o reads.bam
[ -s krakendb/hash.k2d ] || curl -sf --max-time 1800 https://genome-idx.s3.amazonaws.com/kraken/k2_viral_20261022.tar.gz | tar xz -C krakendb
echo "Synthetic set ready in $out"
