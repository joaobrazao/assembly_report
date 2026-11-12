#!/usr/bin/env python3
"""Compares candidate assemblies against the project criteria and records the decision.

compare: compare_candidates.py compare criteria.yaml a.metrics.json b.metrics.json ...
         [--busco_dup_exception TEXT] [--busco_low_exception TEXT]
         -> comparison.json, comparison.tsv
decide:  compare_candidates.py decide comparison.json --chosen NAME --reason TEXT
         -> decision.json
"""
import argparse
import json
import math
from datetime import date
from pathlib import Path

import yaml

OPS = {">=": lambda x, y: x >= y, ">": lambda x, y: x > y, "<=": lambda x, y: x <= y,
       "<": lambda x, y: x < y, "==": lambda x, y: x == y}


def status(criterion, metrics, exceptions):
    value = metrics.get(criterion["metric"])
    if value is None:
        return value, "not assessed"
    if OPS[criterion["op"]](value, criterion["value"]):
        return value, "estimated" if criterion.get("estimated") else "met"
    if criterion.get("exception") and exceptions.get(criterion["exception"]):
        return value, "qualified"
    return value, "not met"


def ebp_notation(m):
    """EBP-style x.y.Qz: log10 contig N50, 'C' or log10 scaffold N50, QV (floor).
    The QV here comes from the assembly reads, so it carries an asterisk."""
    if not m.get("contig_n50_bp"):
        return None
    contig = int(math.log10(m["contig_n50_bp"]))
    chrom = m.get("chromosome_assigned_pct")
    scaffold = "C" if chrom and chrom >= 90 else (int(math.log10(m["scaffold_n50_bp"])) if m.get("scaffold_n50_bp") else contig)
    qv = f"Q{int(m['qv'])}*" if m.get("qv") is not None else "Q?"
    return f"{contig}.{scaffold}.{qv}"


NOTATION_NOTE = ("EBP-style notation: log10 contig N50 . 'C' (>= 90 % in chromosomes) or log10 scaffold N50 . "
                 "QV. * QV estimated from the reads used for assembly, not independently validated.")


def compare(args):
    criteria = yaml.safe_load(Path(args.criteria).read_text())["criteria"]
    exceptions = {"busco_dup": args.busco_dup_exception, "busco_low": args.busco_low_exception}
    candidates = []
    for f in args.metrics:
        m = json.loads(Path(f).read_text())
        rows = []
        for c in criteria:
            value, st = status(c, m, exceptions)
            rows.append({"id": c["id"], "label": c["label"], "value": value, "op": c["op"], "threshold": c["value"],
                         "unit": c.get("unit", ""), "status": st, "source": c["source"], "note": c.get("note"),
                         "exception": exceptions.get(c.get("exception")) if st == "qualified" else None})
        candidates.append({"candidate": m["candidate"], "role": m.get("role", "candidate"),
                           "ebp_notation": ebp_notation(m), "metrics": m, "criteria": rows})
    out = {"criteria_file": args.criteria, "exceptions": exceptions, "ebp_notation_note": NOTATION_NOTE,
           "candidates": [c for c in candidates if c["role"] == "candidate"],
           "polishing_check": [{"name": c["candidate"], "metrics": c["metrics"]}
                               for c in candidates if c["role"] == "polishing_check"]}
    Path("comparison.json").write_text(json.dumps(out, indent=2) + "\n")
    candidates = out["candidates"] + [{"candidate": c["name"], "ebp_notation": "", "metrics": c["metrics"],
                                       "criteria": [{"status": ""} for _ in criteria]} for c in out["polishing_check"]]
    keys = ["total_length_bp", "contigs", "contig_n50_bp", "busco_single_pct", "busco_duplicated_pct", "qv",
            "kmer_completeness_pct", "inspector_structural", "telomere_end_pct", "contigs_removed", "contigs_for_review"]
    with open("comparison.tsv", "w") as t:
        t.write("metric\t" + "\t".join(c["candidate"] for c in candidates) + "\n")
        t.write("ebp_notation\t" + "\t".join(str(c["ebp_notation"]) for c in candidates) + "\n")
        for k in keys:
            t.write(k + "\t" + "\t".join("" if c["metrics"].get(k) is None else f"{c['metrics'][k]:g}" for c in candidates) + "\n")
        for i, crit in enumerate(criteria):
            t.write(f"criterion:{crit['id']}\t" + "\t".join(c["criteria"][i]["status"] for c in candidates) + "\n")


def decide(args):
    comp = json.loads(Path(args.comparison).read_text())
    chosen = next((c for c in comp["candidates"] if c["candidate"] == args.chosen), None)
    if chosen is None:
        raise SystemExit(f"Candidate '{args.chosen}' is not in the comparison")
    decision = {
        "chosen": args.chosen,
        "reason": args.reason,
        "date": date.today().isoformat(),
        "ebp_notation": chosen["ebp_notation"],
        "ebp_notation_note": comp.get("ebp_notation_note"),
        "criteria_not_met": [r for r in chosen["criteria"] if r["status"] == "not met"],
        "criteria_qualified": [r for r in chosen["criteria"] if r["status"] == "qualified"],
        "criteria_estimated": [r["id"] for r in chosen["criteria"] if r["status"] == "estimated"],
        "criteria_not_assessed": [r["id"] for r in chosen["criteria"] if r["status"] == "not assessed"],
        "alternatives": [{"candidate": c["candidate"], "ebp_notation": c["ebp_notation"]}
                         for c in comp["candidates"] if c["candidate"] != args.chosen],
        "comparison": comp,
    }
    Path("decision.json").write_text(json.dumps(decision, indent=2) + "\n")


p = argparse.ArgumentParser()
sub = p.add_subparsers(dest="cmd", required=True)
c = sub.add_parser("compare")
c.add_argument("criteria")
c.add_argument("metrics", nargs="+")
c.add_argument("--busco_dup_exception")
c.add_argument("--busco_low_exception")
d = sub.add_parser("decide")
d.add_argument("comparison")
d.add_argument("--chosen", required=True)
d.add_argument("--reason", required=True)
args = p.parse_args()
compare(args) if args.cmd == "compare" else decide(args)
