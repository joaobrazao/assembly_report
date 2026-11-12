#!/usr/bin/env python3
"""Per-contig contamination review: taxonomy (Kraken2), GC content, read depth, length.

Usage: review_contigs.py assembly.fa kraken.out kraken.report reads.paf.gz prefix
       [--gc_tolerance 5] [--depth_ratio 0.25]

A contig is removed only when it is classified outside Eukaryota AND its GC content or
read depth departs from the assembly's typical values; a foreign classification without
that support is kept and flagged for review. Writes <prefix>.contig_review.tsv,
<prefix>.clean.fa, <prefix>.removed.fa and <prefix>.contig_review.png.
"""
import argparse
import gzip
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("fasta")
parser.add_argument("kraken")
parser.add_argument("report")
parser.add_argument("paf")
parser.add_argument("prefix")
parser.add_argument("--gc_tolerance", type=float, default=5.0, help="percentage points from the typical GC")
parser.add_argument("--depth_ratio", type=float, default=0.25, help="depth below ratio x typical, or above 1/ratio x")
args = parser.parse_args()


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


# Domain of every taxon in the Kraken2 report, from its indentation
domain_of, names, stack = {}, {}, []
for line in open(args.report):
    f = line.rstrip("\n").split("\t")
    if len(f) < 6:
        continue
    rank, taxid, raw = f[3], f[4], f[5]
    depth = (len(raw) - len(raw.lstrip(" "))) // 2
    names[taxid] = raw.strip()
    stack = stack[:depth] + [names[taxid]]
    domain = next((n for n in stack if n in ("Eukaryota", "Bacteria", "Archaea", "Viruses")), None)
    domain_of[taxid] = domain or ("unclassified" if taxid == "0" else "root")
domain_of["0"] = "unclassified"

taxon = {}
for line in open(args.kraken):
    f = line.split("\t")
    taxon[f[1].split()[0]] = f[2] if f[0] == "C" else "0"

aligned = defaultdict(int)
with gzip.open(args.paf, "rt") as paf:
    for line in paf:
        f = line.split("\t")
        if "tp:A:P" in line:                       # primary alignments only
            aligned[f[5]] += int(f[8]) - int(f[7])

contigs = []
for name, seq in read_fasta(args.fasta):
    s = seq.upper()
    acgt = sum(s.count(b) for b in "ACGT") or 1
    taxid = taxon.get(name, "0")
    contigs.append(dict(name=name, seq=seq, length=len(seq), gc=100 * (s.count("G") + s.count("C")) / acgt,
                        depth=aligned[name] / len(seq), taxid=taxid, taxon=names.get(taxid, "unclassified"),
                        domain=domain_of.get(taxid, "unclassified")))


def weighted_median(values, weights):
    order = np.argsort(values)
    cum = np.cumsum(np.asarray(weights)[order])
    return float(np.asarray(values)[order][np.searchsorted(cum, cum[-1] / 2)])


host = [c for c in contigs if c["domain"] not in ("Bacteria", "Archaea", "Viruses")] or contigs
typical_gc = weighted_median([c["gc"] for c in host], [c["length"] for c in host])
typical_depth = weighted_median([c["depth"] for c in host], [c["length"] for c in host])

for c in contigs:
    gc_out = abs(c["gc"] - typical_gc) > args.gc_tolerance
    ratio = c["depth"] / typical_depth if typical_depth else 1
    depth_out = ratio < args.depth_ratio or ratio > 1 / args.depth_ratio
    foreign = c["domain"] in ("Bacteria", "Archaea", "Viruses")
    support = [w for w, out in (("GC", gc_out), ("depth", depth_out)) if out]
    if foreign and support:
        c["decision"], c["reason"] = "remove", f"{c['domain']} classification supported by {' and '.join(support)}"
    elif foreign:
        c["decision"], c["reason"] = "review", f"{c['domain']} classification, but GC and depth are typical of the assembly"
    else:
        c["decision"] = "keep"
        c["reason"] = f"{c['domain']}; atypical {' and '.join(support)}" if support else c["domain"]

with open(f"{args.prefix}.contig_review.tsv", "w") as out:
    out.write(f"# typical GC {typical_gc:.2f} %, typical depth {typical_depth:.1f}x (length-weighted medians of "
              f"non-foreign contigs); GC tolerance {args.gc_tolerance} pp, depth ratio {args.depth_ratio}\n")
    out.write("contig\tlength\tgc_pct\tdepth\ttaxid\ttaxon\tdomain\tdecision\treason\n")
    for c in contigs:
        out.write(f"{c['name']}\t{c['length']}\t{c['gc']:.2f}\t{c['depth']:.1f}\t{c['taxid']}\t{c['taxon']}\t"
                  f"{c['domain']}\t{c['decision']}\t{c['reason']}\n")
with open(f"{args.prefix}.clean.fa", "w") as keep, open(f"{args.prefix}.removed.fa", "w") as drop:
    for c in contigs:
        (drop if c["decision"] == "remove" else keep).write(f">{c['name']}\n{c['seq']}\n")

# Blob-style plot: GC against depth, point area by length, colour by decision
colours = {"keep": "#0b94aa", "review": "#eda100", "remove": "#eb6834"}
fig, ax = plt.subplots(figsize=(6.4, 4))
for decision in ("keep", "review", "remove"):
    sel = [c for c in contigs if c["decision"] == decision]
    if sel:
        ax.scatter([c["gc"] for c in sel], [max(c["depth"], 0.1) for c in sel],
                   s=[8 + np.sqrt(c["length"]) / 15 for c in sel], color=colours[decision],
                   edgecolor="white", linewidth=0.6, label=f"{decision} ({len(sel)})")
ax.axhline(typical_depth, color="#c3c9d0", lw=0.8)
ax.axvline(typical_gc, color="#c3c9d0", lw=0.8)
ax.set(xlabel="GC (%)", ylabel="Read depth (log scale)", yscale="log", title="Contig review: GC content against read depth")
ax.legend(frameon=False)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.savefig(f"{args.prefix}.contig_review.png", dpi=200, bbox_inches="tight")
