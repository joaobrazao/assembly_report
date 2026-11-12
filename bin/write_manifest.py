#!/usr/bin/env python3
"""Writes manifest.json for a frozen assembly. All paths are relative to the folder.

Usage: write_manifest.py --assembly F --sha256 F --mitogenome F --names F --decision F
       --mito_choice F --run run.json --sample S --version V --species S
Reads evidence/ (if present) for the reads checksum and the basecalling model.
"""
import argparse
import json
import re
from datetime import date
from pathlib import Path

p = argparse.ArgumentParser()
for opt in ("assembly", "sha256", "mitogenome", "names", "decision", "mito_choice", "run", "sample", "version", "species"):
    p.add_argument(f"--{opt}", required=True)
a = p.parse_args()


def load(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}


evidence = Path("evidence")
reads_sha = None
if (evidence / "reads_bam.sha256").is_file():
    reads_sha = (evidence / "reads_bam.sha256").read_text().split()[0]
models = []
if (evidence / "read_groups.txt").is_file():
    models = sorted(set(re.findall(r"basecall_model=(\S+)", (evidence / "read_groups.txt").read_text())))

decision = load(a.decision)
mito = load(a.mito_choice)
has_mito = Path(a.mitogenome).stat().st_size > 0
manifest = {
    "sample": a.sample,
    "version": a.version,
    "species": a.species,
    "assembler": decision.get("chosen"),
    "assembly": Path(a.assembly).name,
    "sha256": Path(a.sha256).read_text().split()[0],
    "mitogenome": Path(a.mitogenome).name if has_mito else None,
    "mito_id": "MT" if has_mito else None,
    "mito_source": mito.get("source_candidate"),
    "mito_reference": mito.get("reference_accession"),
    "contig_names": Path(a.names).name,
    "decision": "decision.json",
    "ebp_notation": decision.get("ebp_notation"),
    "evidence": "evidence",
    "inputs": {"reads_bam_sha256": reads_sha, "basecall_models": models},
    "run": load(a.run),
    "frozen_on": date.today().isoformat(),
}
Path("manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
