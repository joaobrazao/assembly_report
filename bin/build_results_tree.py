#!/usr/bin/env python3
"""Builds a results tree for the package and report stages from files passed by channel.

Usage: build_results_tree.py OUT [--base DIR] [REL ...]
The i-th file is staged by Nextflow as f<i>/<name> (or f/<name> when there is only one);
it is linked to OUT/<REL i>. Files of the current run therefore never depend on the
asynchronous publishing to the output folder. --base (an earlier, already published
output folder) fills in what the current run did not produce, e.g. assembly results when
starting from a manifest. Only the outputs read by the package and report stages are
taken from it, and they are copied, not linked: the output folder is not mounted in the
containers of later steps, whereas the staged files live in the work directory, which is.
"""
import argparse
import fnmatch
import os
import re
import shutil
from pathlib import Path

# outputs read by bin/collect_results.py and bin/package_delivery.py
BASE_PATTERNS = [
    "01_reads_qc/seqkit_stats.tsv",
    "02_kmer_profile/profile_check.json", "02_kmer_profile/genomescope_k*/*_linear_plot.png",
    "06_mito/mito_choice.json", "06_mito/*/mitogenome_map.png", "06_mito/*/mitohifi/final_mitogenome.gb",
    "07_decontam/*.contig_review.tsv", "07_decontam/*.contig_review.png", "07_decontam/*.fcs_adaptor_report.txt",
    "08_evaluate/comparison.json", "08_evaluate/*/merqury/*spectra-cn.fl.png",
    "10_repeats/*.tbl", "10_repeats/*.divsum", "10_repeats/*.masked", "10_repeats/*.out.gff", "10_repeats/db-families.fa",
    "11_genes/gene_models.json", "11_genes/genes_provenance.json", "11_genes/busco_genome_vs_proteome.tsv",
    "11_genes/busco_proteome/short_summary*.json", "11_genes/galba/galba.gtf", "11_genes/galba/galba.aa",
    "11_genes/galba/galba.codingseq", "11_genes/omark/*",
]

p = argparse.ArgumentParser()
p.add_argument("out")
p.add_argument("--base")
p.add_argument("rels", nargs="*")
a = p.parse_intermixed_args()
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)

# staged folders, in staging order: f1, f2, ... (or a single f)
staged = sorted((d for d in Path(".").iterdir() if d.is_dir() and re.fullmatch(r"f\d*", d.name)),
                key=lambda d: int(d.name[1:] or 1))
if len(staged) != len(a.rels):
    raise SystemExit(f"{len(staged)} staged files for {len(a.rels)} paths")
for folder, rel in zip(staged, a.rels):
    entries = list(folder.iterdir())
    if len(entries) != 1:
        raise SystemExit(f"{folder}: expected one staged file, found {len(entries)}")
    dst = out / rel
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists():
        os.symlink(entries[0].resolve(), dst)

if a.base and Path(a.base).is_dir():
    base = Path(a.base).resolve()
    for src in base.rglob("*"):
        rel = src.relative_to(base).as_posix()
        if not src.is_file() or not any(fnmatch.fnmatch(rel, pat) for pat in BASE_PATTERNS):
            continue
        dst = out / rel
        if dst.exists() or any(par.is_symlink() for par in dst.parents):
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
