#!/usr/bin/env python3
"""Gene-model checks for a protein-evidence annotation (GALBA/AUGUSTUS GTF).

Usage: gene_model_stats.py annotation.gtf proteins.fa cds.fa out.json [--isoforms out.tsv]
Reports counts, exon structure, and models that need attention: internal stop codons,
missing start or stop, very short proteins (< 50 aa). Also writes the gene-to-protein
table that OMArk uses to keep one isoform per gene.
"""
import argparse
import json
import statistics
from collections import defaultdict

p = argparse.ArgumentParser()
p.add_argument("gtf")
p.add_argument("proteins")
p.add_argument("cds")
p.add_argument("out")
p.add_argument("--isoforms")
a = p.parse_args()


def fasta(path):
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


genes, exons, tx_gene = set(), defaultdict(int), {}
gene_span = {}
for line in open(a.gtf):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    attrs = dict(x.strip().split(" ", 1) for x in f[8].strip(";").split(";") if " " in x.strip())
    gid = attrs.get("gene_id", "").strip('"')
    tid = attrs.get("transcript_id", "").strip('"')
    if f[2] == "gene":
        genes.add(f[8].strip().strip('"') if not gid else gid)
        gene_span[f[8].strip().strip('"') if not gid else gid] = int(f[4]) - int(f[3]) + 1
    if tid and gid:
        tx_gene[tid] = gid
        genes.add(gid)
    if f[2] == "CDS" and tid:
        exons[tid] += 1

proteins = dict(fasta(a.proteins))
cds = dict(fasta(a.cds))
lengths = [len(s.rstrip("*")) for s in proteins.values()]
internal_stop = [n for n, s in proteins.items() if "*" in s.rstrip("*")]
no_start = [n for n, s in cds.items() if not s.upper().startswith("ATG")]
no_stop = [n for n, s in cds.items() if s.upper()[-3:] not in ("TAA", "TAG", "TGA")]
short = [n for n, l in zip(proteins, lengths) if l < 50]
per_gene = defaultdict(list)
for t in proteins:
    per_gene[tx_gene.get(t, t.rsplit(".", 1)[0])].append(t)

stats = {
    "genes": len(per_gene),
    "transcripts": len(proteins),
    "mean_protein_length_aa": round(statistics.mean(lengths), 1) if lengths else None,
    "median_protein_length_aa": statistics.median(lengths) if lengths else None,
    "mean_cds_exons_per_transcript": round(statistics.mean(exons.values()), 2) if exons else None,
    "single_exon_transcripts": sum(1 for v in exons.values() if v == 1),
    "mean_gene_length_bp": round(statistics.mean(gene_span.values()), 1) if gene_span else None,
    "flags": {
        "internal_stop_codon": len(internal_stop),
        "missing_start_codon": len(no_start),
        "missing_stop_codon": len(no_stop),
        "protein_shorter_than_50_aa": len(short),
    },
    "examples": {"internal_stop_codon": internal_stop[:10], "missing_start_codon": no_start[:10],
                 "missing_stop_codon": no_stop[:10], "protein_shorter_than_50_aa": short[:10]},
}
with open(a.out, "w") as out:
    json.dump(stats, out, indent=2)
    out.write("\n")
if a.isoforms:
    with open(a.isoforms, "w") as iso:
        for transcripts in per_gene.values():
            iso.write(";".join(transcripts) + "\n")
