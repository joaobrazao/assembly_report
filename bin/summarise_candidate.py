#!/usr/bin/env python3
"""Collects the evaluation outputs of one candidate assembly into <name>.metrics.json.

Usage: summarise_candidate.py NAME [--gfastats F] [--busco F.json] [--merqury_qv F]
       [--merqury_completeness F] [--inspector F] [--tidk F] [--review F] [--profile F]
Every input is optional: a metric whose file is missing is recorded as null. A file that
is present but does not have the expected content stops the script: a parser that no
longer matches its tool must not be reported as "not assessed".
"""
import argparse
import json
import re
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("name")
for opt in ("gfastats", "busco", "merqury_qv", "merqury_completeness", "inspector", "tidk", "review", "profile"):
    p.add_argument(f"--{opt}")
p.add_argument("--chromosomes", type=int, help="haploid chromosome number, for telomere completeness")
p.add_argument("--telomere_min_repeats", type=int, default=25)
a = p.parse_args()
m = {"candidate": a.name}


def present(path):
    return path and Path(path).is_file() and Path(path).stat().st_size > 0


def num(text):
    try:
        return float(str(text).replace(",", "").replace("%", "").strip())
    except ValueError:
        return None


def need(table, key, path):
    """Value of a field that the tool always writes; its absence means the format changed."""
    value = num(table.get(key)) if table.get(key) is not None else None
    if value is None:
        raise SystemExit(f"{path}: expected field '{key}' not found; the parser does not match this file")
    return value


if present(a.gfastats):
    kv = {}
    for line in Path(a.gfastats).read_text().splitlines():
        if "\t" in line:
            k, v = line.split("\t", 1)
            kv[k.strip().lstrip("# ").lower()] = v.strip()
    m.update(total_length_bp=need(kv, "total contig length", a.gfastats), contigs=need(kv, "contigs", a.gfastats),
             contig_n50_bp=need(kv, "contig n50", a.gfastats), contig_l50=num(kv.get("contig l50")),
             largest_contig_bp=num(kv.get("largest contig")), gc_pct=num(kv.get("gc content %")),
             scaffold_n50_bp=num(kv.get("scaffold n50")))

if present(a.busco):
    b = json.loads(Path(a.busco).read_text())
    r = b.get("results", {})
    m.update(busco_complete_pct=need(r, "Complete percentage", a.busco), busco_single_pct=need(r, "Single copy percentage", a.busco),
             busco_duplicated_pct=need(r, "Multi copy percentage", a.busco), busco_fragmented_pct=need(r, "Fragmented percentage", a.busco),
             busco_missing_pct=need(r, "Missing percentage", a.busco), busco_n=num(r.get("n_markers")),
             busco_lineage=(b.get("lineage_dataset") or {}).get("name"),
             busco_lineage_date=(b.get("lineage_dataset") or {}).get("creation_date"))

if present(a.merqury_qv):
    first = Path(a.merqury_qv).read_text().split("\n")[0].split("\t")      # name, asm-only, total, QV, error
    if len(first) < 4 or num(first[3]) is None:
        raise SystemExit(f"{a.merqury_qv}: expected 'name, k-mers, k-mers, QV, error'")
    m["qv"] = num(first[3])
if present(a.merqury_completeness):
    first = Path(a.merqury_completeness).read_text().split("\n")[0].split("\t")   # name, all, found, total, pct
    if len(first) < 5 or num(first[4]) is None:
        raise SystemExit(f"{a.merqury_completeness}: expected 'name, all, found, total, percentage'")
    m["kmer_completeness_pct"] = num(first[4])

if present(a.inspector):
    # "label<separator>value" lines; the separator is a tab or a run of spaces
    kv = {}
    for line in Path(a.inspector).read_text().splitlines():
        parts = re.split(r"\t+|\s{2,}", line.strip())
        if len(parts) == 2:
            kv[parts[0]] = parts[1]
        elif len(parts) == 1 and re.search(r"\s[-\d.]+$", line.strip()):
            label, value = line.strip().rsplit(None, 1)
            kv[label] = value
    m.update(inspector_structural=need(kv, "Structural error", a.inspector),
             inspector_small_per_mb=num(kv.get("Small-scale assembly error /per Mbp")),
             inspector_mapping_rate_pct=num(kv.get("Mapping rate /%")),
             inspector_qv=num(kv.get("QV")))

if present(a.tidk):
    # windows of each contig in order; an end is capped if its first/last window has enough repeats.
    # Completeness is relative to the chromosome ends expected from the karyotype (2 per
    # chromosome), not to contig ends: most contig ends are not chromosome ends.
    windows = {}
    lines = Path(a.tidk).read_text().splitlines()
    if not lines[0].split("\t")[2:4] == ["forward_repeat_number", "reverse_repeat_number"]:
        raise SystemExit(f"{a.tidk}: unexpected header '{lines[0]}'")
    for line in lines[1:]:
        f = line.split("\t")
        if len(f) >= 4:
            windows.setdefault(f[0], []).append(int(f[2]) + int(f[3]))
    ends = both = 0
    for counts in windows.values():
        first, last = counts[0] >= a.telomere_min_repeats, counts[-1] >= a.telomere_min_repeats
        ends += first + last
        both += first and last
    m.update(telomeric_ends=ends, contigs_both_telomeres=both, telomere_min_repeats=a.telomere_min_repeats,
             expected_chromosome_ends=2 * a.chromosomes if a.chromosomes else None,
             telomere_end_pct=min(100.0, 100 * ends / (2 * a.chromosomes)) if a.chromosomes else None)

if present(a.review):
    rows = [l.split("\t") for l in Path(a.review).read_text().splitlines() if l and not l.startswith(("#", "contig\t"))]
    if any(len(r) < 8 or r[7] not in ("keep", "review", "remove") for r in rows):
        raise SystemExit(f"{a.review}: unexpected columns")
    m.update(contigs_removed=sum(r[7] == "remove" for r in rows), contigs_for_review=sum(r[7] == "review" for r in rows),
             removed_bp=sum(int(r[1]) for r in rows if r[7] == "remove"))

if present(a.profile):
    est = json.loads(Path(a.profile).read_text()).get("estimate_bp")
    m["genome_size_estimate_bp"] = est
    if est and m.get("total_length_bp"):
        m["size_vs_estimate_pct"] = 100 * abs(m["total_length_bp"] - est) / est

m["role"] = "polishing_check" if a.name.endswith(("_unpolished", "_polished")) else "candidate"
Path(f"{a.name}.metrics.json").write_text(json.dumps(m, indent=2) + "\n")
