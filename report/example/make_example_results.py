#!/usr/bin/env python3
"""Builds report/example/results.json: a simulated results model for the report template.

Usage: make_example_results.py   (run from anywhere; needs numpy and pyyaml)
All values are invented. The criteria and the decision are computed with the pipeline's
own bin/compare_candidates.py, so the template shows what that code produces.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
rng = np.random.default_rng(7)

hifiasm = np.concatenate([rng.uniform(18, 41, 22) * 1e6, rng.lognormal(13.2, 1.3, 117)]).astype(int)
flye = np.concatenate([rng.uniform(4, 19, 62) * 1e6, rng.lognormal(11.75, 1.3, 256)]).astype(int)


def n50(x):
    s = np.sort(x)[::-1]
    return int(s[np.searchsorted(np.cumsum(s), s.sum() / 2)])


common = dict(busco_lineage="actinopterygii_odb12.2", busco_n=9048, genome_size_estimate_bp=805_000_000,
              role="candidate", contigs_for_review=0)
metrics = {
    "hifiasm": dict(candidate="hifiasm", total_length_bp=int(hifiasm.sum()), contigs=len(hifiasm), contig_n50_bp=n50(hifiasm),
                    scaffold_n50_bp=n50(hifiasm), busco_complete_pct=97.6, busco_single_pct=96.4, busco_duplicated_pct=1.2,
                    busco_fragmented_pct=0.9, busco_missing_pct=1.5, qv=46.2, kmer_completeness_pct=93.8,
                    inspector_structural=21, inspector_small_per_mb=38.4, inspector_mapping_rate_pct=99.2,
                    telomeric_ends=40, contigs_both_telomeres=9, expected_chromosome_ends=48, telomere_end_pct=83.3,
                    contigs_removed=3, **common),
    "flye": dict(candidate="flye", total_length_bp=int(flye.sum()), contigs=len(flye), contig_n50_bp=n50(flye),
                 scaffold_n50_bp=n50(flye), busco_complete_pct=97.4, busco_single_pct=96.3, busco_duplicated_pct=1.1,
                 busco_fragmented_pct=1.0, busco_missing_pct=1.6, qv=44.9, kmer_completeness_pct=93.1,
                 inspector_structural=58, inspector_small_per_mb=52.0, inspector_mapping_rate_pct=99.0,
                 telomeric_ends=12, contigs_both_telomeres=1, expected_chromosome_ends=48, telomere_end_pct=25.0,
                 contigs_removed=3, **common),
    "flye_unpolished": dict(candidate="flye_unpolished", role="polishing_check", total_length_bp=int(flye.sum()) + 410_000,
                            contigs=len(flye) + 4, contig_n50_bp=n50(flye), busco_single_pct=95.1, busco_duplicated_pct=1.1, qv=38.7,
                            kmer_completeness_pct=92.4),
    "flye_polished": dict(candidate="flye_polished", role="polishing_check", total_length_bp=int(flye.sum()) + 410_000,
                          contigs=len(flye) + 4, contig_n50_bp=n50(flye), busco_single_pct=96.3, busco_duplicated_pct=1.1, qv=44.9,
                          kmer_completeness_pct=93.1),
}
for m in metrics.values():
    if m.get("total_length_bp") and m.get("genome_size_estimate_bp"):
        m["size_vs_estimate_pct"] = 100 * abs(m["total_length_bp"] - m["genome_size_estimate_bp"]) / m["genome_size_estimate_bp"]

with tempfile.TemporaryDirectory() as tmp:
    for name, m in metrics.items():
        Path(tmp, f"{name}.metrics.json").write_text(json.dumps(m))
    run = lambda *args: subprocess.run([sys.executable, str(ROOT / "bin" / "compare_candidates.py"), *args], cwd=tmp, check=True)
    run("compare", str(ROOT / "conf" / "criteria.yaml"), *sorted(str(p) for p in Path(tmp).glob("*.metrics.json")))
    run("decide", "comparison.json", "--chosen", "hifiasm",
        "--reason", "More contiguous, fewer candidate structural discrepancies and higher estimated QV than Flye, "
                    "with equivalent gene completeness.")
    comparison = json.loads(Path(tmp, "comparison.json").read_text())
    decision = json.loads(Path(tmp, "decision.json").read_text())

chosen = next(c for c in comparison["candidates"] if c["candidate"] == "hifiasm")
div = np.arange(51)
land = lambda mu, sd, h: (h * np.exp(-0.5 * ((div - mu) / sd) ** 2) * hifiasm.sum() / 100).astype(int).tolist()
results = {
    "release": {"sample": "EF-001", "version": "1.0", "species": "Examplichthys fictus", "assembler": "hifiasm",
                "assembly": "EF-001.v1.0.fa", "mito_id": "MT", "mito_source": "flye", "ebp_notation": decision["ebp_notation"],
                "run": {"pipeline_revision": "example", "nextflow_version": "24.10.9", "kraken_db": {"name": "k2_pluspf_16gb"}}},
    "decision": {k: decision.get(k) for k in ("reason", "date", "ebp_notation", "ebp_notation_note", "criteria_not_met",
                                              "criteria_qualified", "criteria_estimated", "criteria_not_assessed", "alternatives")},
    "assembly": {"status": "assessed", "contig_lengths": sorted(hifiasm.tolist(), reverse=True), "mitogenome_length": 16596},
    "reads": {"status": "assessed", "basecall_models": ["dna_r10.4.1_e8.2_400bps_sup@v5.0.0"], "sets": [
        {"set": "raw", "reads": 5021884, "bases": 71_300_000_000, "n50": 21700, "mean_quality": 20.8},
        {"set": "filtered", "reads": 4107210, "bases": 69_000_000_000, "n50": 22300, "mean_quality": 21.6},
        {"set": "subsampled", "reads": 1912655, "bases": 48_300_000_000, "n50": 31400, "mean_quality": 22.9}]},
    "profile": {"status": "assessed", "estimate_bp": 805_000_000, "stable": True, "flags": [],
                "runs": [{"k": 21, "haploid_length_bp": 805_000_000, "heterozygosity_pct": 0.62, "model_fit_pct": 96.1},
                         {"k": 31, "haploid_length_bp": 812_000_000, "heterozygosity_pct": 0.59, "model_fit_pct": 95.4}],
                "figure": str(HERE / "genomescope.png")},
    "comparison": comparison,
    "chosen": chosen,
    "chosen_figures": {"merqury_spectra": None},
    "contamination": {"status": "assessed", "contigs": 142, "adaptor_hits": 0, "figure": str(HERE / "contamination.png"),
                      "note": "typical GC 41.50 %, typical depth 58.0x", "review": [],
                      "removed": [{"contig": c, "length": l, "gc_pct": g, "depth": d, "taxon": t, "decision": "remove",
                                   "reason": "Bacteria classification supported by GC and depth"}
                                  for c, l, g, d, t in (("ptg000087l", 198412, 62.1, 9, "Aeromonas"),
                                                        ("ptg000102l", 131960, 63.4, 14, "Aeromonas"),
                                                        ("ptg000131l", 79318, 60.8, 11, "Pseudomonadota"))]},
    "mito": {"status": "assessed", "source": "flye", "reason": "best available among candidates (circular, gene count, "
             "no frameshifts, assembler order)", "reference": "NC_000001.1", "length": 16596, "genes": 37, "circular": True,
             "frameshifts": False, "figure": str(HERE / "mitogenome_map.png")},
    "phylogeny": {"status": "assessed", "trees": [{"name": p.stem, "newick": p.read_text().strip()}
                                                  for p in sorted((HERE / "trees").glob("*.nwk"))]},
    "repeats": {"status": "assessed", "masked_bp": 297_400_000, "masked_pct": 36.4, "classes": {
        "DNA transposons": {"copies": 612480, "bp": 140_500_000, "pct": 17.2}, "LINEs": {"copies": 118902, "bp": 41_700_000, "pct": 5.1},
        "LTR elements": {"copies": 84377, "bp": 37_600_000, "pct": 4.6}, "SINEs": {"copies": 61245, "bp": 10_600_000, "pct": 1.3},
        "Unclassified": {"copies": 201663, "bp": 56_400_000, "pct": 6.9}, "Simple repeats": {"copies": 356019, "bp": 10_600_000, "pct": 1.3}},
        "landscape_bp": {"DNA": [a + b for a, b in zip(land(9, 6, 1.05), land(24, 7, 0.35))], "LINE": land(12, 7, 0.30),
                         "LTR": land(6, 4, 0.34), "SINE": land(15, 5, 0.09), "Unknown": land(18, 9, 0.36)}},
    "genes": {"status": "assessed", "busco_gap": 314, "omark": None, "functional_annotation": None,
              "provenance": {"protein_evidence_source": "OrthoDB v12 Vertebrata", "protein_evidence_sha256": "61b8f4d27c90aa"},
              "busco": {"complete": 93.1, "single": 91.4, "duplicated": 1.7, "fragmented": 2.6, "missing": 4.3, "n": 9048},
              "models": {"genes": 24318, "transcripts": 27905, "mean_protein_length_aa": 512.4,
                         "mean_cds_exons_per_transcript": 9.1, "single_exon_transcripts": 2140,
                         "flags": {"internal_stop_codon": 0, "missing_start_codon": 412, "missing_stop_codon": 388,
                                   "protein_shorter_than_50_aa": 96}}},
    "software": [{"process": "HIFIASM", "container": "quay.io/biocontainers/hifiasm:0.25.0--h5ca1c30_0"},
                 {"process": "FLYE", "container": "quay.io/biocontainers/flye:2.9.6--py313h7fbb527_1"},
                 {"process": "BUSCO", "container": "ezlabgva/busco:v6.1.0_cv3"}],
    "params": {"min_q": 15, "min_len": 1000, "target_cov": 60, "kmer": 21, "kmer_check": 31, "chromosomes": 24,
               "busco_lineage": "actinopterygii_odb12.2", "kraken_confidence": 0.2},
    "delivery": None,
}
(HERE / "results.json").write_text(json.dumps(results, indent=2) + "\n")
print("written", HERE / "results.json")
