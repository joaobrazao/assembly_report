#!/usr/bin/env python3
"""Circular map of a mitochondrial genome from an annotated GenBank file.

Usage: plot_mitogenome.py final_mitogenome.gb map.png [--title "Genus species"]
Requires pycirclize. Written for the GenBank produced by MitoHiFi, in which gene
names are in /product of the `gene` features; standard NCBI records also work.
"""
import argparse

import numpy as np
from Bio.SeqFeature import FeatureLocation, SeqFeature
from matplotlib.patches import Patch
from pycirclize import Circos
from pycirclize.parser import Genbank

COLOURS = {"CDS": "#0b94aa", "rRNA": "#6ca80b", "tRNA": "#eb6834", "control": "#c3c9d0"}
NAVY, GREY, LIGHT = "#063371", "#5b6672", "#c3c9d0"
AMINO = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
         "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
         "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
RRNA = {"rrns": "12S rRNA", "rrnl": "16S rRNA", "12s ribosomal rna": "12S rRNA", "16s ribosomal rna": "16S rRNA",
        "s-rrna": "12S rRNA", "l-rrna": "16S rRNA", "mt-rnr1": "12S rRNA", "mt-rnr2": "16S rRNA"}
MIN_CONTROL = 300          # non-coding gaps at least this long are drawn; the largest is the control region


def label(feature, kind, names):
    q = feature.qualifiers
    name = (q.get("gene") or q.get("product") or [names.get(span(feature), "")])[0]
    if kind == "tRNA":                       # tRNA-Leu2 -> L2
        core = name.replace("tRNA-", "").replace("trn", "")
        return AMINO.get(core[:3], core[:1].upper()) + core[3:] if core[:3] in AMINO else core
    if kind == "rRNA":
        return RRNA.get(name.lower(), name)
    return name


def span(feature):
    return int(feature.location.start), int(feature.location.end), feature.location.strand


def spans_origin(feature):
    parts = feature.location.parts
    return len(parts) > 1 and any(int(p.end) == size for p in parts) and any(int(p.start) == 0 for p in parts)


def midpoint(feature):
    """Middle of the feature; for one that spans the origin, the middle along the circle."""
    if not spans_origin(feature):
        return (int(feature.location.start) + int(feature.location.end)) / 2
    before = next(p for p in feature.location.parts if int(p.end) == size)
    length = sum(len(p) for p in feature.location.parts)
    return (int(before.start) + length / 2) % size


def draw(track, feature, **kwargs):
    """Draws a gene. pyCirclize draws a feature that spans the origin as a full circle,
    so such a feature is drawn as its two parts, with the arrow head on the 3' part."""
    if not spans_origin(feature):
        track.genomic_features(feature, plotstyle="arrow", **kwargs)
        return
    strand = feature.location.strand
    low, high = kwargs.pop("r_lim")
    shaft = (low + (high - low) / 4, high - (high - low) / 4)        # same width as an arrow shaft
    for part in feature.location.parts:
        tail = int(part.end) == size if strand == 1 else int(part.start) == 0     # 5' part: no head
        piece = SeqFeature(FeatureLocation(int(part.start), int(part.end), strand), type=feature.type)
        if tail:
            track.genomic_features(piece, plotstyle="box", r_lim=shaft, **kwargs)
        else:
            track.genomic_features(piece, plotstyle="arrow", r_lim=(low, high), **kwargs)


def circular_windows(values, window, step):
    """Window sums of a per-base array, wrapping around the origin; returns centres and sums."""
    centres = np.arange(0, len(values), step)
    index = (centres[:, None] + np.arange(-(window // 2), window - window // 2)[None, :]) % len(values)
    return centres, values[index].sum(axis=1)


parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("genbank")
parser.add_argument("output")
parser.add_argument("--title", default="Mitochondrial genome")
args = parser.parse_args()

gbk = Genbank(args.genbank)
record = gbk.records[0]
size = len(record.seq)
names = {span(f): (f.qualifiers.get("gene") or f.qualifiers.get("product") or [""])[0]
         for f in record.features if f.type == "gene"}
genes = [(f, f.type) for f in record.features if f.type in ("CDS", "rRNA", "tRNA")]

circos = Circos({gbk.name: size})
sector = circos.sectors[0]

# Genes: forward strand on the outer ring, reverse strand on the inner ring
track = sector.add_track((80, 94))
track.axis(fc="#f6f8fa", ec="none")
covered = np.zeros(size, dtype=bool)
for feature, kind in genes:
    strand = feature.location.strand
    for part in feature.location.parts:                  # a gene may span the origin
        covered[int(part.start):int(part.end)] = True
    draw(track, feature, r_lim=(87, 94) if strand == 1 else (80, 87), fc=COLOURS[kind], ec="white", lw=0.4)
    track.annotate(midpoint(feature), label(feature, kind, names), label_size=6.5 if kind == "tRNA" else 8,
                   text_kws=dict(color="#1f2a37"), line_kws=dict(color=LIGHT, lw=0.5))

# Non-coding gaps; the longest is the control region (D-loop), which MitoHiFi does not annotate
# The genome is circular: a gap that reaches the end of the sequence continues at its start.
# Gaps are (start, length); start + length may exceed the sequence length.
edges = np.flatnonzero(np.diff(np.concatenate(([True], covered, [True])).astype(int)))
gaps = [(int(s), int(e - s)) for s, e in zip(edges[::2], edges[1::2])]
if len(gaps) > 1 and gaps[0][0] == 0 and sum(gaps[-1]) == size:
    gaps = gaps[1:-1] + [(gaps[-1][0], gaps[-1][1] + gaps[0][1])]
gaps = [g for g in gaps if g[1] >= MIN_CONTROL]
for start, length in gaps:
    for s, e in ((start, min(start + length, size)), (0, start + length - size)):
        if e > s:
            track.rect(s, e, r_lim=(83.5, 90.5), fc=COLOURS["control"], ec="none")
if gaps:
    start, length = max(gaps, key=lambda g: g[1])
    track.annotate((start + length / 2) % size, "Control region", label_size=8,
                   text_kws=dict(color="#1f2a37"), line_kws=dict(color=LIGHT, lw=0.5))

# Position ticks, pointing inwards
ticks = sector.add_track((78.5, 79))
ticks.axis(fc=GREY, ec="none")
ticks.xticks_by_interval(2000, outer=False, label_formatter=lambda v: f"{v / 1000:.0f} kb",
                         label_size=6.5, line_kws=dict(color=GREY), text_kws=dict(color=GREY))

# GC content (deviation from the genome mean, in percentage points) and GC skew,
# (G - C) / (G + C), of the strand given in the file. Windows wrap around the origin.
window, step = 200, 50
bases = np.frombuffer(str(record.seq).upper().encode(), dtype="S1")
pos, g = circular_windows((bases == b"G").astype(int), window, step)
_, c = circular_windows((bases == b"C").astype(int), window, step)
genome_gc = 100 * ((bases == b"G") | (bases == b"C")).mean()
gc = 100 * (g + c) / window - genome_gc
skew = np.divide(g - c, g + c, out=np.zeros(len(g)), where=(g + c) > 0)
pos, gc, skew = (np.append(a, a[0]) for a in (pos, gc, skew))     # close the circle
pos[-1] = size
gc_track = sector.add_track((52, 68))
limit = np.abs(gc).max()
gc_track.fill_between(pos, np.where(gc > 0, gc, 0), 0, vmin=-limit, vmax=limit, color=NAVY)
gc_track.fill_between(pos, np.where(gc < 0, gc, 0), 0, vmin=-limit, vmax=limit, color=LIGHT)

skew_track = sector.add_track((34, 50))
limit = np.abs(skew).max()
skew_track.fill_between(pos, np.where(skew > 0, skew, 0), 0, vmin=-limit, vmax=limit, color=GREY)
skew_track.fill_between(pos, np.where(skew < 0, skew, 0), 0, vmin=-limit, vmax=limit, color="#e0b9a6")

circos.text(args.title, r=10, size=11, weight="bold", style="italic", color=NAVY)
circos.text(f"{size:,} bp", r=1, size=10, color="#1f2a37")
circos.text(f"GC {genome_gc:.1f} %", r=9, deg=180, size=9, color=GREY)

fig = circos.plotfig(figsize=(7.5, 7.5))
handles = [
    Patch(color=COLOURS["CDS"], label="Protein-coding gene"),
    Patch(color=COLOURS["rRNA"], label="rRNA"),
    Patch(color=COLOURS["tRNA"], label="tRNA (one-letter amino acid code)"),
    Patch(color=COLOURS["control"], label="Non-coding region"),
    Patch(color=NAVY, label="GC content above the mean"),
    Patch(color=LIGHT, label="GC content below the mean"),
    Patch(color=GREY, label="GC skew positive (G > C)"),
    Patch(color="#e0b9a6", label="GC skew negative (C > G)"),
]
fig.legend(handles=handles, loc="upper center", ncol=2, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.02))
fig.savefig(args.output, dpi=200, bbox_inches="tight", facecolor="white")
