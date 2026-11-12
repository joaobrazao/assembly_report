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
BASE_PATTERNS = ["01_reads_qc/seqkit_stats.tsv", "02_kmer_profile/*", "06_mito/*", "07_decontam/*.tsv",
                 "07_decontam/*.png", "07_decontam/*.txt", "08_evaluate/comparison.json",
                 "08_evaluate/*/merqury/*.png", "10_repeats/*", "11_genes/*"]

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
