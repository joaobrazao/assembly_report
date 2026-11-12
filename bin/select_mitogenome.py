#!/usr/bin/env python3
"""Chooses the sample's mitogenome among the candidates' MitoHiFi results.

Usage: select_mitogenome.py --chosen NAME --order hifiasm,flye --reference ACC NAME=fasta,stats ...
Preference: the frozen candidate's own mitogenome if it is complete (circular, at least
the 37 vertebrate genes, no frameshifts); otherwise the best-scoring other candidate
(circular, then gene count, then no frameshifts), ties broken by --order.
Writes mitogenome.fa (empty if none) and mito_choice.json.
"""
import argparse
import json
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--chosen", required=True)
p.add_argument("--order", required=True)
p.add_argument("--reference", default="")
p.add_argument("candidates", nargs="+", help="NAME=mito.fasta,contigs_stats.tsv")
a = p.parse_args()
order = a.order.split(",")

options = []
for spec in a.candidates:
    name, files = spec.split("=", 1)
    fasta, stats = files.split(",")
    info = {"candidate": name, "fasta": fasta, "present": Path(fasta).stat().st_size > 0}
    for line in (Path(stats).read_text().splitlines() if Path(stats).stat().st_size else []):
        f = line.split("\t")
        if f[0] == "final_mitogenome" and len(f) >= 6:
            info.update(length=int(f[3]), genes=int(f[4]), circular=f[5].strip() == "True",
                        frameshifts=f[1].strip() not in ("No frameshift found", ""))
    info["complete"] = bool(info["present"] and info.get("circular") and info.get("genes", 0) >= 37
                            and not info.get("frameshifts"))
    options.append(info)

present = [o for o in options if o["present"]]
own = next((o for o in present if o["candidate"] == a.chosen and o["complete"]), None)
if own:
    pick, why = own, "mitogenome of the frozen candidate, complete"
elif present:
    rank = lambda o: (o.get("circular", False), o.get("genes", 0), not o.get("frameshifts", True),
                      -order.index(o["candidate"]) if o["candidate"] in order else -99)
    pick = max(present, key=rank)
    why = "best available among candidates (circular, gene count, no frameshifts, assembler order)"
else:
    pick, why = None, "no candidate assembled a mitogenome"

Path("mitogenome.fa").write_text(Path(pick["fasta"]).read_text() if pick else "")
choice = {"source_candidate": pick["candidate"] if pick else None, "reason": why,
          "reference_accession": a.reference or None,
          "candidates": [{k: v for k, v in o.items() if k != "fasta"} for o in options]}
Path("mito_choice.json").write_text(json.dumps(choice, indent=2) + "\n")
