#!/usr/bin/env python3
"""Separates mitochondrial contigs from the nuclear set, guarding against NUMTs.

Usage: split_mito.py assembly.fa contigs_stats.tsv NAME [--blast contigs.blastn] [--min_cover 0.8]

MitoHiFi lists every contig that matches the reference mitogenome. A listed contig is
treated as mitochondrial (removed from the nuclear set) when its BLAST hits to the
reference cover at least --min_cover of its length, whatever its size: assemblers often
output the mitogenome as a concatemer of two or three copies. A contig only partly
covered may be nuclear sequence carrying a mitochondrial insertion (NUMT); it is kept
and flagged in <NAME>.mito_contigs.tsv. Without the BLAST table, contigs up to 1.5x the
reference length are treated as mitochondrial and the rule used is recorded.
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("fasta")
p.add_argument("stats")
p.add_argument("name")
p.add_argument("--blast")
p.add_argument("--min_cover", type=float, default=0.5)
a = p.parse_args()

ref_len, listed = None, {}
text = Path(a.stats).read_text() if Path(a.stats).stat().st_size else ""
for line in text.splitlines():
    if line.startswith("#"):
        m = re.search(r"(\d+) bp long", line)
        ref_len = int(m[1]) if m else ref_len
    elif line and not line.startswith("contig_id"):
        f = line.split("\t")
        if f[0] != "final_mitogenome":
            listed[f[0]] = {"genes": f[4] if len(f) > 4 else "", "circular": f[5] if len(f) > 5 else ""}

intervals = defaultdict(list)
have_blast = bool(a.blast and Path(a.blast).is_file() and Path(a.blast).stat().st_size)
if have_blast:
    for line in open(a.blast):
        f = line.split("\t")
        if len(f) >= 8:
            s, e = sorted((int(f[6]), int(f[7])))
            intervals[f[0]].append((s, e))


def covered(name):
    total, end = 0, 0
    for s, e in sorted(intervals.get(name, [])):
        if e > end:
            total += e - max(s, end + 1) + 1
            end = e
    return total


seqs, order, current = {}, [], None
for line in open(a.fasta):
    if line.startswith(">"):
        current = line[1:].split()[0]
        order.append(current)
        seqs[current] = []
    else:
        seqs[current].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}

if listed and not have_blast:
    print("WARNING: no BLAST table; using the length rule (contig <= 1.5 x reference)", file=sys.stderr)
rule = (f"BLAST hits to the reference cover >= {a.min_cover:.0%} of the contig" if have_blast
        else "no BLAST table: contig length <= 1.5 x reference")
with open(f"{a.name}.mito_contigs.tsv", "w") as t, open(f"{a.name}.nuclear.fa", "w") as out:
    t.write(f"# reference length {ref_len} bp; rule: {rule}\n")
    t.write("contig\tlength\treference_cover\tgenes\tcircular\tdecision\n")
    for name in order:
        if name in listed:
            length = len(seqs[name])
            cover = covered(name) / length if have_blast else None
            mito = cover >= a.min_cover if have_blast else (ref_len is not None and length <= 1.5 * ref_len)
            t.write(f"{name}\t{length}\t{'' if cover is None else f'{cover:.3f}'}\t{listed[name]['genes']}\t"
                    f"{listed[name]['circular']}\t{'removed (mitochondrial)' if mito else 'kept (possible NUMT carrier; review)'}\n")
            if mito:
                continue
        out.write(f">{name}\n{seqs[name]}\n")
