#!/usr/bin/env python3
"""Writes the sample-specific parts of the report from the results model.

Usage: render_report_inputs.py results.json OUTDIR [--example]

OUTDIR receives one Markdown file per section (included by report/report.qmd) and the
figures. Every statement is derived from a value in results.json; a missing value is
written as "not assessed", never filled in. --example adds the banner that marks the
template's simulated data. Requires Python 3.12 or later (nested quotes in f-strings); it
runs in the appgenomics/pytools image.
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import report_figures as fig  # noqa: E402

p = argparse.ArgumentParser()
p.add_argument("results")
p.add_argument("outdir")
p.add_argument("--example", action="store_true")
p.add_argument("--template", help="report.qmd to fill in (subtitle, client)")
p.add_argument("--qmd_out")
p.add_argument("--client", default="Client name")
a = p.parse_args()
R = json.loads(Path(a.results).read_text())
OUT = Path(a.outdir)
(OUT / "figures").mkdir(parents=True, exist_ok=True)
NA = "*not assessed*"

STATUS = {"met": "Met", "estimated": "Met (estimated)¹", "qualified": "Not met, qualified²",
          "not met": "**Not met**", "not assessed": "Not assessed"}


def mb(bp):
    return f"{bp / 1e6:,.1f} Mb" if bp is not None else NA


def pct(x, digits=1):
    return f"{x:.{digits}f} %" if x is not None else NA


def num(x):
    return f"{x:,.0f}" if x is not None else NA


def write(name, text):
    (OUT / f"{name}.md").write_text(text.strip() + "\n")


def figure(src, name):
    """Copies a tool-made figure; returns the relative path or None."""
    if src and Path(src).is_file():
        shutil.copy(src, OUT / "figures" / f"{name}.png")
        return f"_generated/figures/{name}.png"
    return None


def n50(lengths):
    s, half, acc = sorted(lengths, reverse=True), sum(lengths) / 2, 0
    for i, v in enumerate(s):
        acc += v
        if acc >= half:
            return v, i + 1
    return None, None


rel, dec, chosen = R.get("release", {}), R.get("decision", {}), R.get("chosen", {})
m = chosen.get("metrics", {})
crit = {c["id"]: c for c in chosen.get("criteria", [])}
species = rel.get("species") or "unconfirmed species"
sp = f"*{species}*" if species != "unconfirmed" else "the sample (species not confirmed)"
asm = R.get("assembly", {})
lengths = asm.get("contig_lengths", [])

write("banner", """
::: {.callout-warning}
## Template with example data

Every value, figure and file name in this document is simulated and serves only
to show the structure of the report. None of it describes a real sample.
:::
""" if a.example else "")

# ---------------------------------------------------------------- Summary (four questions)
def status_of(cid):
    return crit.get(cid, {}).get("status", "not assessed")


uses, cautions = [], []
if status_of("busco_single") in ("met", "qualified"):
    uses.append("gene-level work: identifying genes, gene families and their copy number, and designing markers within genes")
if status_of("contig_n50") == "met":
    uses.append("comparisons of gene order and local structure within contigs (megabase scale)")
cautions.append("chromosome-scale questions (karyotype, large rearrangements, linkage maps) need the contigs to be "
                "ordered into chromosomes first, which requires Hi-C or a genetic map")
if status_of("qv") == "estimated":
    cautions.append("base-level work sensitive to small errors (for example variant calling against this assembly) "
                    "should take into account that accuracy was estimated, not independently validated")
uncertain = []
for c in chosen.get("criteria", []):
    if c["status"] in ("not met", "qualified", "not assessed", "estimated"):
        uncertain.append(f"{c['label']}: {STATUS[c['status']].replace('¹', '').replace('²', '').lower()}"
                         + (f" ({c['note'].split('.')[0]})" if c.get("note") and c["status"] == "not assessed" else ""))
cont = R.get("contamination", {})
if cont.get("review"):
    uncertain.append(f"{len(cont['review'])} contig(s) with a non-eukaryotic classification were kept for manual review")
for flag in (R.get("profile", {}) or {}).get("flags", []):
    uncertain.append(f"genome profile: {flag}")

notation = dec.get("ebp_notation") or chosen.get("ebp_notation")
write("summary", f"""
**What was produced.** A de novo, contig-level assembly of {sp} (version {rel.get('version', NA)}), built from
Oxford Nanopore reads with {rel.get('assembler') or NA}. It is a collapsed haploid representation: each locus
appears once. The nuclear assembly spans {mb(sum(lengths)) if lengths else NA} in {num(len(lengths)) if lengths else NA}
contigs{', and the mitochondrial genome is provided as a separate sequence (MT)' if rel.get('mito_id') else ''}.
In the notation of the Earth BioGenome Project its level is **{notation or NA}**; the asterisk marks a quality
value estimated without independent data.

**What supports its reliability.**

- *Continuity*: contig N50 {mb(m.get('contig_n50_bp'))} — {STATUS[status_of('contig_n50')]} against the 1 Mb criterion.
- *Completeness*: {pct(m.get('busco_complete_pct'))} of the genes expected to be conserved in this group were
  found complete. This measures the recovery of conserved genes, not the share of the genome that was assembled.
- *Accuracy*: quality value (QV) {f"{m['qv']:.1f}" if m.get('qv') is not None else NA}, estimated from the same reads used
  to build the assembly. It is consistent with the reads but not independently validated and may be biased by
  errors shared between reads and assembly.
- *Contamination*: {'no foreign sequence remained after the screen, within its scope (adaptors, bacteria, archaea and viruses)' if cont.get('status') == 'assessed' and not cont.get('review') else 'see the contamination review' if cont.get('status') == 'assessed' else NA}.

**What it can support.** {('Suitable for ' + '; '.join(uses) + '.') if uses else 'No use is supported until the criteria in @tbl-summary are met.'}
Not yet suitable for {'; '.join(cautions)}.

**What remains uncertain.**

{chr(10).join('- ' + u for u in uncertain) if uncertain else '- Nothing beyond the limitations in @sec-limitations.'}

The detailed criteria, their sources and the status of each are in @tbl-summary.
""")

rows = ["| Criterion | Result | Threshold | Status | Source |", "|---|---:|---:|---|---|"]
for c in chosen.get("criteria", []):
    v = c["value"]
    shown = NA if v is None else (f"{v:,.0f}" if abs(v) >= 1000 else f"{v:.1f}" if isinstance(v, float) else str(v))
    rows.append(f"| {c['label']} | {shown} {c['unit'] if v is not None else ''} | {c['op']} {c['threshold']:,} {c['unit']} "
                f"| {STATUS[c['status']]} | {c['source']} |")
reason = dec.get("reason")
write("criteria", "\n".join(rows) + f"""

: Project criteria, informed by the standards of the Earth BioGenome Project (EBP) and Darwin Tree of Life genome
notes. Meeting them does not make the assembly an EBP reference genome, which also requires chromosome-scale
scaffolding. {{#tbl-summary}}

::: {{.ag-notes}}
¹ Measured from the reads used to build the assembly: internally consistent, not independently validated.

² Not met, with a documented biological reason: {'; '.join(f"{q['label']}: {q['exception']}" for q in dec.get('criteria_qualified') or []) or 'none'}.

Selection of this assembly: {reason or NA}
:::
""")

# ---------------------------------------------------------------- Reads
reads = R.get("reads", {})
if reads.get("status") == "assessed":
    t = ["| Read set | Reads | Bases | Read N50 | Mean quality |", "|---|---:|---:|---:|---:|"]
    for s in reads["sets"]:
        t.append(f"| {s['set'].capitalize()} | {s['reads']:,} | {s['bases'] / 1e9:.1f} Gb | {s['n50'] / 1e3:.1f} kb | "
                 f"{'Q%.1f' % s['mean_quality'] if s.get('mean_quality') else NA} |")
    est = (R.get("profile") or {}).get("estimate_bp")
    cov = [f"{s['set']}: {s['bases'] / est:.0f}×" for s in reads["sets"]] if est else []
    models = ", ".join(reads.get("basecall_models") or []) or "not recorded in the read file"
    write("reads", "\n".join(t) + f"""

: Sequencing yield. The subsampled set, if present, is the one used for assembly. {{#tbl-reads}}

Coverage relative to the k-mer estimate of the genome size: {'; '.join(cov) if cov else NA}.
Basecalling model: {models}.
""")
else:
    write("reads", f"Read statistics: {NA}.")

# ---------------------------------------------------------------- Genome profile
prof = R.get("profile", {})
if prof.get("status") == "assessed":
    t = ["| k | Haploid size | Heterozygosity | Model fit |", "|---:|---:|---:|---:|"]
    for r in prof.get("runs", []):
        t.append(f"| {r['k']} | {mb(r.get('haploid_length_bp'))} | {pct(r.get('heterozygosity_pct'), 2)} | {pct(r.get('model_fit_pct'))} |")
    img = figure(prof.get("figure"), "genomescope")
    stable = "The estimates are consistent between the two k values and the model fits well." if prof.get("stable") else \
        "The estimates should be treated with caution: " + "; ".join(prof.get("flags", [])) + "."
    write("profile", "\n".join(t) + f"""

: Genome properties estimated with GenomeScope2 from the k-mer spectrum of the filtered reads, at two k values. {{#tbl-profile}}

{stable} Estimates from Nanopore reads depend on read accuracy; they guide coverage and the expected assembly
size rather than measure them exactly.

{f'![k-mer spectrum (k = {prof["runs"][0]["k"]}) with the fitted model.]({img}){{#fig-kmer width=85%}}' if img else ''}
""")
else:
    write("profile", f"Genome profile: {NA}.")

# ---------------------------------------------------------------- Assembly
comp = R.get("comparison", {})
cands = comp.get("candidates", [])
if cands:
    keys = [("Total length", "total_length_bp", mb), ("Contigs", "contigs", num), ("Contig N50", "contig_n50_bp", mb),
            ("BUSCO single copy", "busco_single_pct", pct), ("BUSCO duplicated", "busco_duplicated_pct", pct),
            ("QV (estimated)", "qv", lambda x: f"{x:.1f}" if x is not None else NA),
            ("k-mer completeness", "kmer_completeness_pct", pct),
            ("Candidate structural discrepancies (Inspector)", "inspector_structural", num),
            ("Contigs removed as contaminants", "contigs_removed", num)]
    t = ["| Metric | " + " | ".join(c["candidate"] for c in cands) + " |", "|---|" + "---:|" * len(cands)]
    for label, k, f in keys:
        t.append(f"| {label} | " + " | ".join(f(c["metrics"].get(k)) for c in cands) + " |")
    t.append("| EBP-style notation | " + " | ".join(str(c.get("ebp_notation") or NA) for c in cands) + " |")
    t.append("| **Selected** | " + " | ".join("**Yes**" if c["candidate"] == rel.get("assembler") else "No" for c in cands) + " |")
    pol = comp.get("polishing_check") or []
    pol_t = ""
    if pol:
        pol_t = "\n\n| Polishing check | " + " | ".join(x["name"] for x in pol) + " |\n|---|" + "---:|" * len(pol) + "\n"
        for label, k, f in keys[:6] + keys[6:7]:
            pol_t += f"| {label} | " + " | ".join(f(x["metrics"].get(k)) for x in pol) + " |\n"
        pol_t += ("\n: Each polished draft before and after polishing with dorado, at the same point of the workflow. "
                  "The QV uses the same reads as the polishing, so its change is indicative only. dorado produces a "
                  "haploid consensus and does not phase the haplotypes. {#tbl-polishing}")
    img_nx = None
    if lengths:
        fig.nx_curves([(rel.get("assembler") or "assembly", lengths)], OUT / "figures" / "nx.png")
        img_nx = "_generated/figures/nx.png"
    n50v, l50 = n50(lengths) if lengths else (None, None)
    both = m.get("contigs_both_telomeres")
    tel = (f"{num(both)} contigs carry telomeric repeats at both ends; they are candidate complete chromosomes, which "
           "would need independent structural evidence (Hi-C or a genetic map) to be confirmed."
           if both is not None else f"Telomeres: {NA}.")
    write("assembly", f"""
The candidate assemblies were compared after polishing, mitogenome separation and contaminant removal, on their
nuclear sequences (@tbl-candidates). The selection and its reason are recorded with the release.

{chr(10).join(t)}

: Candidate assemblies, nuclear sequences after contaminant removal. The structural discrepancies reported by
Inspector are candidate positions where the reads disagree with the assembly; they require inspection before being
treated as errors. {{#tbl-candidates}}
{pol_t}

The released assembly has {num(len(lengths)) if lengths else NA} nuclear contigs (N50 {mb(n50v)}, L50 {num(l50)}),
sorted by length and named `ctg000001` onwards; the original names are listed in the contig-name table delivered
with the assembly. {tel}

{f'![Nx curve of the released assembly: contig length such that contigs of at least that length contain x % of the assembly.]({img_nx}){{#fig-nx width=85%}}' if img_nx else ''}
""")
else:
    write("assembly", f"Candidate comparison: {NA}.")

# ---------------------------------------------------------------- Quality
busco_rows = []
if m.get("busco_single_pct") is not None:
    busco_rows.append(("Genome", m["busco_single_pct"], m.get("busco_duplicated_pct"), m.get("busco_fragmented_pct"),
                       m.get("busco_missing_pct")))
g = R.get("genes", {})
if g.get("busco"):
    b = g["busco"]
    busco_rows.insert(0, ("Proteome", b.get("single"), b.get("duplicated"), b.get("fragmented"), b.get("missing")))
img_b = None
if busco_rows:
    fig.busco_bars(busco_rows, m.get("busco_lineage") or "", m.get("busco_n"), OUT / "figures" / "busco.png")
    img_b = "_generated/figures/busco.png"
spectra = figure((R.get("chosen_figures") or {}).get("merqury_spectra"), "merqury_spectra")
removed = cont.get("removed", [])
review = cont.get("review", [])
cont_t = ""
if removed or review:
    cont_t = "| Contig | Length | GC | Depth | Classification | Decision |\n|---|---:|---:|---:|---|---|\n" + "".join(
        f"| {r['contig']} | {int(r['length']):,} bp | {float(r['gc_pct']):.1f} % | {float(r['depth']):.0f}× | {r['taxon']} | "
        f"{r['decision']}: {r['reason']} |\n" for r in removed + review) + \
        "\n: Contigs removed or kept for review. A contig is removed only when a non-eukaryotic classification is " \
        "supported by atypical GC content or read depth. {#tbl-removed}\n"
img_c = figure(cont.get("figure"), "contamination")
write("quality", f"""
## Gene completeness

{f'In the genome, {pct(m.get("busco_complete_pct"))} of the {num(m.get("busco_n"))} genes conserved in this lineage '
 f'({m.get("busco_lineage")}) are complete: most of the conserved genes expected in this group were recovered. '
 f'This does not mean that the same share of the genome sequence is present. {pct(m.get("busco_duplicated_pct"))} are '
 f'duplicated, so there is little redundancy among these genes; whether the two haplotypes were collapsed throughout '
 f'the genome is examined separately, with the k-mer copy-number spectrum below. In fish lineages with whole-genome '
 f'duplications, a higher duplication can be biological rather than an assembly artefact.' if m.get("busco_complete_pct") is not None else f'Gene completeness: {NA}.'}

{f'![BUSCO results.]({img_b}){{#fig-busco width=85%}}' if img_b else ''}

## Consensus accuracy

| Measure | Value | Method | Status |
|---|---:|---|---|
| QV | {f"{m['qv']:.1f}" if m.get('qv') is not None else NA} | Merqury, k-mers of the assembly reads | Estimated, not independently validated |
| k-mer completeness | {pct(m.get('kmer_completeness_pct'))} | Merqury | Estimated; below 100 % by design in a collapsed assembly |
| Candidate structural discrepancies | {num(m.get('inspector_structural'))} | Inspector, read alignment | To inspect |
| Small-scale discrepancies per Mb | {m.get('inspector_small_per_mb') if m.get('inspector_small_per_mb') is not None else NA} | Inspector | Estimated |
| Reads mapped | {pct(m.get('inspector_mapping_rate_pct'))} | Inspector | – |

: Accuracy measures. All use the reads that built the assembly, so they show internal consistency rather than
independently validated accuracy, and errors shared by reads and assembly go undetected. A collapsed assembly
lacks the k-mers of the alternative alleles, so its k-mer completeness is expected to fall below 100 % in
proportion to heterozygosity. {{#tbl-accuracy}}

{f'![Merqury copy-number spectrum: k-mers of the reads by how many times they occur in the assembly.]({spectra}){{#fig-spectra width=85%}}' if spectra else ''}

## Contamination {{#sec-contamination}}

{f'The nuclear contigs were screened for adaptors (NCBI FCS-adaptor; {num(cont.get("adaptor_hits"))} hits) and '
 f'classified with Kraken2. The screen covers bacteria, archaea and viruses; it does not detect contamination from '
 f'other eukaryotes, and its sensitivity depends on the reference database. {len(removed)} contig(s) were removed and '
 f'{len(review)} kept for review. {cont.get("note", "")}' if cont.get("status") == "assessed" else f'Contamination screen: {NA}.'}

{cont_t}

{f'![GC content against read depth for each contig, coloured by the review decision; point area increases with length.]({img_c}){{#fig-contamination width=85%}}' if img_c else ''}
""")

# ---------------------------------------------------------------- Mitogenome
mito = R.get("mito", {})
img_m = figure(mito.get("figure"), "mitogenome_map")
if mito.get("status") == "assessed":
    write("mito", f"""
The mitochondrial genome was recovered as a single {'circular ' if mito.get('circular') else ''}sequence of
{num(mito.get('length'))} bp with {num(mito.get('genes'))} annotated genes{', without frameshifts' if mito.get('frameshifts') is False else ''},
from the {mito.get('source')} assembly ({mito.get('reason')}). It was annotated against the reference mitogenome
{mito.get('reference') or NA}. The longest non-coding segment is taken to be the control region.

{f'![Map of the mitochondrial genome. Genes on the outer ring are transcribed clockwise and genes on the inner ring anticlockwise. The middle track shows GC content as the deviation from the genome average; the inner track shows GC skew, (G − C) / (G + C), on the strand given in the sequence file.]({img_m}){{#fig-mito width=100%}}' if img_m else ''}

Species identification from the COI barcode: {NA} by the workflow. Where reported, an identification is
*consistent with* a species only to the extent that the reference barcodes are reliable and the related species
are represented in the database.
""")
else:
    write("mito", f"Mitochondrial genome: {NA}{' (' + mito['reason'] + ')' if mito.get('reason') else ''}.")

# ---------------------------------------------------------------- Phylogeny (optional)
phy = R.get("phylogeny", {})
if phy.get("status") == "assessed":
    parts = ["# Phylogenetic placement {#sec-phylogeny}\n",
             "The trees below were provided by the analyst as Newick files and are drawn as supplied; the methods "
             "used to build them are described with the files.\n"]
    sample = rel.get("sample") or ""
    for i, t in enumerate(phy["trees"]):
        path = OUT / "figures" / f"tree_{i}.png"
        fig.tree(t["newick"], t["name"].replace("_", " ").capitalize(), sample, path)
        parts.append(f"![{t['name'].replace('_', ' ').capitalize()}. Numbers at the nodes are support values as given "
                     f"in the file.](_generated/figures/tree_{i}.png){{#fig-tree-{i} width=85%}}\n")
    write("phylogeny", "\n".join(parts))
else:
    write("phylogeny", "")

# ---------------------------------------------------------------- Repeats
rep = R.get("repeats", {})
if rep.get("status") == "assessed":
    t = ["| Class | Copies | Length | Share of the assembly |", "|---|---:|---:|---:|"]
    for k, v in rep["classes"].items():
        t.append(f"| {k} | {v['copies']:,} | {mb(v['bp'])} | {pct(v['pct'], 2)} |")
    t.append(f"| **Total masked** | | **{mb(rep.get('masked_bp'))}** | **{pct(rep.get('masked_pct'), 2)}** |")
    img_r = None
    if rep.get("landscape_bp") and lengths:
        fig.repeat_landscape(rep["landscape_bp"], sum(lengths), OUT / "figures" / "repeat_landscape.png")
        img_r = "_generated/figures/repeat_landscape.png"
    est = (R.get("profile") or {}).get("runs", [{}])
    write("repeats", "\n".join(t) + f"""

: Repeat content of the nuclear assembly (RepeatModeler2 library, RepeatMasker). {{#tbl-repeats}}

The distribution of divergence from the family consensus{' (@fig-repeats)' if img_r else ''} describes the age structure of the repeat
copies; lower divergence corresponds to more similar, typically more recent, copies. Interpreting peaks as bursts
of transposition would require further evidence.

{f'![Repeat landscape: share of the assembly in each class by divergence from the family consensus.]({img_r}){{#fig-repeats width=85%}}' if img_r else ''}
""")
else:
    write("repeats", f"Repeat content: {NA}.")

# ---------------------------------------------------------------- Genes
if g.get("status") == "assessed":
    gm, fl = g["models"], g["models"].get("flags", {})
    prov = g.get("provenance") or {}
    write("genes", f"""
Protein-coding genes were predicted on the repeat-masked nuclear assembly with GALBA, using protein sequences as
evidence ({prov.get('protein_evidence_source') or 'source not recorded'}; SHA-256 {str(prov.get('protein_evidence_sha256'))[:12]}).
No transcript evidence was available.

| Metric | Value |
|---|---:|
| Genes | {num(gm.get('genes'))} |
| Transcripts | {num(gm.get('transcripts'))} |
| Mean protein length | {gm.get('mean_protein_length_aa', NA)} aa |
| Mean coding exons per transcript | {gm.get('mean_cds_exons_per_transcript', NA)} |
| Single-exon transcripts | {num(gm.get('single_exon_transcripts'))} |
| Models with an internal stop codon | {num(fl.get('internal_stop_codon'))} |
| Models without start / stop codon | {num(fl.get('missing_start_codon'))} / {num(fl.get('missing_stop_codon'))} |
| Proteins shorter than 50 aa | {num(fl.get('protein_shorter_than_50_aa'))} |
| BUSCO complete (proteome) | {pct((g.get('busco') or {}).get('complete'))} |
| BUSCO genes complete in the genome but not in the proteome | {num(g.get('busco_gap'))} |
| OMArk consistency | {'see appendix' if g.get('omark') else NA} |
| Functional annotation | {NA} |

: Gene annotation and model checks. {{#tbl-genes}}

Genes found complete in the genome but missing or fragmented in the proteome point to annotation deficiencies at
those loci; the list is delivered for inspection, and its causes were not investigated.
""")
else:
    write("genes", f"Gene annotation: {NA}.")

# ---------------------------------------------------------------- Limitations
lim = [
    "**Contig-level assembly.** Without Hi-C or a genetic map, contigs were not ordered into chromosomes; the "
    "assembly does not meet the chromosome-scale requirement of the EBP reference standard.",
    "**Accuracy not independently validated.** QV and k-mer completeness come from the reads used for assembly; "
    "independent short or high-accuracy reads would be needed to validate them.",
    "**Collapsed haplotypes.** Each locus is represented once; at heterozygous sites the assembly carries one allele, "
    "with no guarantee of consistent phase along a contig. Polishing with dorado does not phase the haplotypes.",
    "**Contamination screen scope.** Adaptors, bacteria, archaea and viruses only; eukaryotic contamination is not "
    "detected. A broader screen (NCBI FCS-GX) requires about 512 GiB of memory and was not run.",
    "**False duplications not computed.** The Merqury copy-number spectrum is shown for inspection; no quantitative "
    "estimate is reported.",
]
if g.get("status") == "assessed":
    lim.append("**Annotation without transcript evidence.** Gene models rely on protein homology; untranslated regions "
               "and alternative transcripts are not reliably represented. No functional annotation was performed.")
for f_ in (prof.get("flags") or []):
    lim.append(f"**Genome profile.** {f_}.")
write("limitations", "\n".join("- " + x for x in lim))

# ---------------------------------------------------------------- Methods and files
sw = R.get("software") or []
methods = ["| Process | Container image |", "|---|---|"] + [f"| {s['process']} | `{s['container']}` |" for s in sw]
params = R.get("params") or {}
keyp = {k: params.get(k) for k in ("min_q", "min_len", "target_cov", "kmer", "kmer_check", "telo_motif", "purge",
                                   "kraken_confidence", "review_gc_tolerance", "review_depth_ratio", "mito_min_cover",
                                   "busco_lineage", "chromosomes") if k in params}
run = rel.get("run") or {}
write("methods", ("\n".join(methods) + "\n\n: Software, as container images. {#tbl-methods}\n\n" if sw else f"Software: {NA}.\n\n")
      + ("Main parameters: " + "; ".join(f"`{k}` = {v}" for k, v in keyp.items()) + ".\n\n" if keyp else "")
      + f"Pipeline revision `{run.get('pipeline_revision') or NA}`"
      + (" (with uncommitted changes)" if run.get("pipeline_uncommitted_changes") else "")
      + f"; Nextflow {run.get('nextflow_version') or NA}; Kraken2 database {((run.get('kraken_db') or {}).get('name')) or NA}.\n"
      + (f"\n### OMArk\n\n```\n{g['omark'].strip()}\n```\n" if g.get("omark") else ""))
inv = R.get("delivery")
main_files = [r for r in inv or [] if not r["file"].startswith("evidence/")]
n_evidence = len(inv or []) - len(main_files)
write("files", ("| File | Content | SHA-256 (first 12) |\n|---|---|---|\n" + "".join(
    f"| `{r['file']}` | {r['content']} | `{r['sha256'][:12]}` |\n" for r in main_files) + "\n: Files delivered with this report. "
    "The masked assembly contains the nuclear contigs only. {#tbl-files}\n"
    + (f"\nThe folder `evidence/` holds {n_evidence} further files behind the release (summaries, criteria, "
       "parameters); all files and checksums are listed in `inventory.tsv`.\n" if n_evidence else "")) if inv else
    f"Delivery inventory: {NA} (the package is assembled by the `package` stage).")

# ---------------------------------------------------------------- Title block
if a.template and a.qmd_out:
    subtitle = (f"*{species}* — " if species != "unconfirmed" else "") + "de novo assembly from Oxford Nanopore reads"
    text = Path(a.template).read_text().replace("@@SUBTITLE@@", subtitle.replace('"', "'")).replace("@@CLIENT@@", a.client)
    Path(a.qmd_out).write_text(text)
