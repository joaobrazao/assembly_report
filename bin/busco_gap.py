#!/usr/bin/env python3
"""BUSCO genes complete in the genome but missing or fragmented in the predicted proteome.

Usage: busco_gap.py genome_full_table.tsv proteome_full_table.tsv out.tsv
Each listed gene is a candidate annotation problem to inspect; the list does not by
itself establish the cause.
"""
import sys


def table(path):
    status = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            # keep the best status per BUSCO (a duplicated gene has several rows)
            rank = {"Complete": 3, "Duplicated": 3, "Fragmented": 2, "Missing": 1}
            if rank.get(f[1], 0) > rank.get(status.get(f[0], ("", ""))[0], 0):
                status[f[0]] = (f[1], f[2] if len(f) > 2 else "")
    return status


genome, proteome = table(sys.argv[1]), table(sys.argv[2])
with open(sys.argv[3], "w") as out:
    out.write("busco_id\tgenome_status\tgenome_location\tproteome_status\n")
    for bid, (st, loc) in sorted(genome.items()):
        pst = proteome.get(bid, ("Missing", ""))[0]
        if st in ("Complete", "Duplicated") and pst in ("Missing", "Fragmented"):
            out.write(f"{bid}\t{st}\t{loc}\t{pst}\n")
