#!/usr/bin/env python3
"""Checks GenomeScope2 results at two k-mer sizes before the genome size is used.

Usage: check_genomescope.py out.json [--genome_size 800m] summary_k21.txt summary_k31.txt ...
Flags: model fit below 90 %, haploid size differing by more than 10 % between k values,
and a declared --genome_size differing by more than 10 % from the estimate.
"""
import argparse
import json
import re
from pathlib import Path

MIN_FIT, MAX_DIFF = 90.0, 0.10


def number(text):
    return float(text.replace(",", "").replace("%", "").replace("bp", ""))


def parse(path):
    """Max column of the GenomeScope summary (min and max are the model's range)."""
    out = {"k": int(re.search(r"k(\d+)", Path(path).parent.name + Path(path).name).group(1))}
    for line in Path(path).read_text().splitlines():
        for key, label in (("haploid_length_bp", "Genome Haploid Length"), ("heterozygosity_pct", "Heterozygous (ab)"),
                           ("repeat_length_bp", "Genome Repeat Length"), ("model_fit_pct", "Model Fit")):
            if line.startswith(label):
                values = re.findall(r"(NA|[\d,.]+%?(?: bp)?)\s*", line[len(label):])
                values = [v for v in values if v.strip() and v != "NA"]
                if values:
                    out[key] = number(values[-1])
                    out[key + "_range"] = [number(v) for v in values]
    return out


def size(text):
    m = re.fullmatch(r"([\d.]+)([kmg]?)", str(text).lower())
    return float(m[1]) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[m[2]]


parser = argparse.ArgumentParser()
parser.add_argument("out")
parser.add_argument("summaries", nargs="+")
parser.add_argument("--genome_size")
args = parser.parse_args()

runs = sorted((parse(p) for p in args.summaries), key=lambda r: r["k"])
flags = []
for r in runs:
    if r.get("model_fit_pct") is None or r.get("haploid_length_bp") is None:
        flags.append(f"k={r['k']}: model did not converge or summary incomplete")
    elif r["model_fit_pct"] < MIN_FIT:
        flags.append(f"k={r['k']}: model fit {r['model_fit_pct']:.1f} % is below {MIN_FIT:.0f} %")
sizes = [r["haploid_length_bp"] for r in runs if r.get("haploid_length_bp")]
if len(sizes) > 1 and (max(sizes) - min(sizes)) / min(sizes) > MAX_DIFF:
    flags.append(f"haploid size differs by more than {MAX_DIFF:.0%} between k values")
estimate = runs[0].get("haploid_length_bp")
if args.genome_size and estimate:
    declared = size(args.genome_size)
    if abs(declared - estimate) / estimate > MAX_DIFF:
        flags.append(f"--genome_size {args.genome_size} differs by more than {MAX_DIFF:.0%} from the estimate "
                     f"({estimate / 1e6:.0f} Mb at k={runs[0]['k']})")

result = {"runs": runs, "estimate_bp": estimate, "stable": not flags, "flags": flags,
          "thresholds": {"min_model_fit_pct": MIN_FIT, "max_relative_difference": MAX_DIFF}}
Path(args.out).write_text(json.dumps(result, indent=2) + "\n")
for f in flags:
    print("WARNING:", f)
