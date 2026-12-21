#!/usr/bin/env python3
"""Collects the pipeline outputs into one results model (results.json) for the report.

Usage: collect_results.py --results DIR --release DIR [--trees DIR] [--out results.json]

Every section carries the files it was read from. A section whose inputs are missing is
recorded with "status": "not assessed"; nothing is invented or filled with defaults. An
input that is present but does not have the expected content stops the script.
"""
import argparse
import csv
import json
import re
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--results", required=True)
p.add_argument("--release", required=True, help="folder with manifest.json (09_freeze)")
p.add_argument("--trees")
p.add_argument("--inventory", help="13_delivery inventory.tsv, from the package stage")
p.add_argument("--out", default="results.json")
a = p.parse_args()
R, REL = Path(a.results), Path(a.release)


def load(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def first(pattern, base=R):
    hits = sorted(base.glob(pattern))
    return hits[0] if hits else None


def for_assembly(folder, suffix):
    """File of this assembly in a results folder that may hold other samples' files.
    Files named after the assembly (e.g. fish.v1.0.*) are preferred; files named after the
    sample only (e.g. fish.divsum) are considered when there is none."""
    hits = sorted((R / folder).glob(f"*{suffix}"))
    if len(hits) <= 1:
        return hits[0] if hits else None
    stem = Path(manifest.get("assembly") or "").stem            # e.g. fish.v1.0
    sample = manifest.get("sample")
    for prefix in (stem, f"{sample}." if sample else None):
        own = [h for h in hits if prefix and h.name.startswith(prefix)]
        if len(own) == 1:
            return own[0]
        if own:
            break
    raise SystemExit(f"{R / folder}: {len(hits)} '*{suffix}' files; cannot tell which belongs to assembly '{stem}'")


def fasta_lengths(path):
    lengths, n = {}, None
    for line in open(path):
        if line.startswith(">"):
            n = line[1:].split()[0]
            lengths[n] = 0
        elif n:
            lengths[n] += len(line.strip())
    return lengths


model = {"sources": {}}
manifest = load(REL / "manifest.json") or {}
decision = load(REL / manifest.get("decision", "decision.json")) or {}
evidence = REL / manifest.get("evidence", "evidence")
chosen = manifest.get("assembler")
model["release"] = {k: manifest.get(k) for k in ("sample", "version", "species", "assembler", "assembly", "sha256",
                                                 "mito_id", "mito_source", "mito_reference", "ebp_notation",
                                                 "frozen_on", "inputs", "run")}
model["decision"] = {k: decision.get(k) for k in ("reason", "date", "ebp_notation", "ebp_notation_note",
                                                  "criteria_not_met", "criteria_qualified", "criteria_estimated",
                                                  "criteria_not_assessed", "alternatives")}

# Assembly: contig lengths of the released FASTA (nuclear only)
if manifest.get("assembly") and (REL / manifest["assembly"]).is_file():
    lengths = fasta_lengths(REL / manifest["assembly"])
    mito_len = lengths.pop(manifest.get("mito_id"), None) if manifest.get("mito_id") else None
    model["assembly"] = {"status": "assessed", "contig_lengths": sorted(lengths.values(), reverse=True),
                         "mitogenome_length": mito_len}
    model["sources"]["assembly"] = str(REL / manifest["assembly"])
else:
    model["assembly"] = {"status": "not assessed"}

# Reads
stats = R / "01_reads_qc" / "seqkit_stats.tsv"
if stats.is_file():
    rows = list(csv.DictReader(open(stats), delimiter="\t"))
    model["reads"] = {"status": "assessed", "sets": [
        {"set": "raw" if ".raw." in r["file"] else "subsampled" if ".subsampled." in r["file"] else "filtered",
         "reads": int(r["num_seqs"]), "bases": int(r["sum_len"]), "n50": int(r.get("N50") or 0),
         "mean_quality": float(r["AvgQual"]) if r.get("AvgQual") else None} for r in rows]}
    model["sources"]["reads"] = str(stats)
else:
    model["reads"] = {"status": "not assessed"}
model["reads"]["basecall_models"] = (manifest.get("inputs") or {}).get("basecall_models")

# Genome profile
profile = load(evidence / "profile_check.json") or load(R / "02_kmer_profile" / "profile_check.json")
plot = first("02_kmer_profile/genomescope_k*/*_linear_plot.png")
model["profile"] = ({"status": "assessed", **profile, "figure": str(plot) if plot else None}
                    if profile else {"status": "not assessed"})

# Candidate comparison and the chosen candidate's metrics
comparison = load(evidence / "comparison.json") or load(R / "08_evaluate" / "comparison.json")
model["comparison"] = comparison or {"status": "not assessed"}
chosen_entry = next((c for c in (comparison or {}).get("candidates", []) if c["candidate"] == chosen), None)
model["chosen"] = chosen_entry or {"status": "not assessed"}
spectra = first(f"08_evaluate/{chosen}/merqury/*spectra-cn.fl.png") if chosen else None
model["chosen_figures"] = {"merqury_spectra": str(spectra) if spectra else None}

# Contamination review of the chosen candidate
review = R / "07_decontam" / f"{chosen}.contig_review.tsv"
if chosen and review.is_file():
    lines = [l for l in review.read_text().splitlines() if l]
    header = next(i for i, l in enumerate(lines) if l.startswith("contig\t"))
    rows = list(csv.DictReader(lines[header:], delimiter="\t"))
    fcs = R / "07_decontam" / f"{chosen}.fcs_adaptor_report.txt"
    model["contamination"] = {
        "status": "assessed", "note": lines[0].lstrip("# ") if lines[0].startswith("#") else "",
        "contigs": len(rows), "removed": [r for r in rows if r["decision"] == "remove"],
        "review": [r for r in rows if r["decision"] == "review"],
        "adaptor_hits": max(0, len(fcs.read_text().splitlines()) - 1) if fcs.is_file() else None,
        "figure": str(R / "07_decontam" / f"{chosen}.contig_review.png")}
else:
    model["contamination"] = {"status": "not assessed"}

# Mitogenome
choice = load(evidence / "mito_choice.json") or load(R / "06_mito" / "mito_choice.json")
if manifest.get("mitogenome") and choice:
    src = choice.get("source_candidate")
    info = next((c for c in choice.get("candidates", []) if c["candidate"] == src), {})
    mito_map = R / "06_mito" / str(src) / "mitogenome_map.png"
    model["mito"] = {"status": "assessed", "source": src, "reason": choice.get("reason"),
                     "reference": choice.get("reference_accession"), "length": info.get("length"),
                     "genes": info.get("genes"), "circular": info.get("circular"), "frameshifts": info.get("frameshifts"),
                     "figure": str(mito_map) if mito_map.is_file() else None, "species_identification": None}
else:
    model["mito"] = {"status": "not assessed", "reason": (choice or {}).get("reason")}

# Repeats
tbl = for_assembly("10_repeats", ".tbl")
if tbl:
    text = tbl.read_text()
    classes = {}
    for label in ("SINEs", "LINEs", "LTR elements", "DNA transposons", "Rolling-circles", "Unclassified",
                  "Small RNA", "Satellites", "Simple repeats", "Low complexity"):
        m = re.search(rf"^\s*{re.escape(label)}:?\s+(\d+)\s+(\d+) bp\s+([\d.]+) %", text, re.M)
        if m:
            classes[label] = {"copies": int(m[1]), "bp": int(m[2]), "pct": float(m[3])}
    masked = re.search(r"bases masked:\s+(\d+) bp \(\s*([\d.]+) %\)", text)
    if not masked:
        raise SystemExit(f"{tbl}: RepeatMasker summary not recognised")
    landscape = {}
    divsum = for_assembly("10_repeats", ".divsum") if list((R / "10_repeats").glob("*.divsum")) else None

    if divsum:
        dl = divsum.read_text().splitlines()
        start = next((i for i, l in enumerate(dl) if re.match(r"Div\s", l)), None)
        if start is not None:
            names = dl[start].split()[1:]
            for row in dl[start + 1:]:
                f = row.split()
                if len(f) == len(names) + 1:
                    for n, v in zip(names, f[1:]):
                        group = n.split("/")[0]
                        landscape.setdefault(group, [0] * 0)
                        landscape[group] += [0] * (int(f[0]) + 1 - len(landscape[group]))
                        landscape[group][int(f[0])] += int(v)
    model["repeats"] = {"status": "assessed", "classes": classes,
                        "masked_bp": int(masked[1]) if masked else None, "masked_pct": float(masked[2]) if masked else None,
                        "landscape_bp": landscape}
    model["sources"]["repeats"] = str(tbl)
else:
    model["repeats"] = {"status": "not assessed"}

# Genes
genes = load(R / "11_genes" / "gene_models.json")
if genes:
    busco_p = first("11_genes/busco_proteome/short_summary*.json")
    bp = (load(busco_p) or {}).get("results", {}) if busco_p else {}
    gap = R / "11_genes" / "busco_genome_vs_proteome.tsv"
    omark = first("11_genes/omark/*_detailed_summary.txt")
    if (R / "11_genes" / "omark").is_dir() and not omark:
        raise SystemExit(f"{R / '11_genes' / 'omark'}: OMArk ran but its detailed summary was not found")
    if busco_p and "Complete percentage" not in bp:
        raise SystemExit(f"{busco_p}: BUSCO summary not recognised")
    model["genes"] = {"status": "assessed", "models": genes, "provenance": load(R / "11_genes" / "genes_provenance.json"),
                      "busco": {k: bp.get(v) for k, v in (("complete", "Complete percentage"), ("single", "Single copy percentage"),
                                                         ("duplicated", "Multi copy percentage"), ("fragmented", "Fragmented percentage"),
                                                         ("missing", "Missing percentage"), ("n", "n_markers"))} if bp else None,
                      "busco_gap": max(0, len(gap.read_text().splitlines()) - 1) if gap.is_file() else None,
                      "omark": omark.read_text() if omark else None, "functional_annotation": None}
else:
    model["genes"] = {"status": "not assessed"}

# Phylogeny: optional, user-supplied Newick files
trees = sorted(Path(a.trees).glob("*.nwk")) if a.trees and Path(a.trees).is_dir() else []
model["phylogeny"] = ({"status": "assessed", "trees": [{"name": t.stem, "newick": t.read_text().strip()} for t in trees]}
                      if trees else {"status": "not provided"})

# Software and parameters
software = evidence / "software.tsv"
model["software"] = list(csv.DictReader(open(software), delimiter="\t")) if software.is_file() else []
model["params"] = load(evidence / "params.json") or {}
inventory = Path(a.inventory) if a.inventory else R / "13_delivery" / "delivery" / "inventory.tsv"
model["delivery"] = (list(csv.DictReader(open(inventory), delimiter="\t"))
                     if inventory.is_file() and inventory.stat().st_size else None)

Path(a.out).write_text(json.dumps(model, indent=2, default=str) + "\n")
