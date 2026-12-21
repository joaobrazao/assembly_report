#!/usr/bin/env python3
"""Assembles the client delivery from the release folder and the results.

Usage: package_delivery.py --release 09_freeze --results RESULTS --out delivery

Copies (compressing sequence and annotation files) the released assembly, mitogenome,
contig-name table, repeat-masked nuclear assembly, repeat and gene annotation, proteins,
coding sequences and the release record, then writes inventory.tsv (file, content,
bytes, SHA-256) and README.txt. Files that were not produced are listed in README.txt as
not included. The hifiasm haplotypes are not delivered: they are partially phased and
were not screened for adaptors or contamination. The report itself is added by the
report stage and is not in the inventory.
"""
import argparse
import gzip
import hashlib
import json
import shutil
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--release", required=True)
p.add_argument("--results", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()
REL, RES, OUT = Path(a.release), Path(a.results), Path(a.out)
OUT.mkdir(parents=True, exist_ok=True)
manifest = json.loads((REL / "manifest.json").read_text())
manifest.setdefault("sample", "assembly")          # a hand-written manifest may give only "assembly"
manifest.setdefault("version", "unversioned")
prefix = f"{manifest['sample']}.v{manifest['version']}"
stem = Path(manifest["assembly"]).stem
choice = {}
if (REL / "evidence" / "mito_choice.json").is_file():
    choice = json.loads((REL / "evidence" / "mito_choice.json").read_text())


def first(base, pattern):
    hits = sorted(Path(base).glob(pattern))
    own = [h for h in hits if h.name.startswith(stem)]      # the folder may hold other samples' files
    if len(hits) > 1 and len(own) == 1:
        return own[0]
    if len(hits) > 1:
        raise SystemExit(f"{base}: {len(hits)} files match {pattern}; cannot tell which belongs to {stem}")
    return hits[0] if hits else None


items = [  # (source, delivered name, content, compress)
    (REL / manifest["assembly"], f"{prefix}.fa.gz", "Assembly: nuclear contigs and the mitogenome (MT)", True),
    (REL / manifest["mitogenome"] if manifest.get("mitogenome") else None, f"{prefix}.mitogenome.fa", "Mitochondrial genome", False),
    (RES / "06_mito" / str(choice.get("source_candidate")) / "mitohifi" / "final_mitogenome.gb",
     f"{prefix}.mitogenome.gb", "Mitochondrial genome, annotated (GenBank)", False),
    (REL / manifest["contig_names"] if manifest.get("contig_names") else None, f"{prefix}.contig_names.tsv",
     "Released and original contig names, with lengths", False),
    (first(RES / "10_repeats", "*.masked"), f"{prefix}.nuclear.masked.fa.gz", "Nuclear contigs only, repeats soft-masked", True),
    (first(RES / "10_repeats", "*.out.gff"), f"{prefix}.repeats.gff.gz", "Repeat annotation (nuclear contigs)", True),
    (first(RES / "10_repeats", "db-families.fa"), f"{prefix}.repeat_library.fa.gz", "De novo repeat library", True),
    (RES / "11_genes" / "galba" / "galba.gtf", f"{prefix}.genes.gtf.gz", "Gene annotation (GALBA)", True),
    (RES / "11_genes" / "galba" / "galba.aa", f"{prefix}.proteins.fa.gz", "Predicted proteins", True),
    (RES / "11_genes" / "galba" / "galba.codingseq", f"{prefix}.cds.fa.gz", "Coding sequences", True),
    (RES / "11_genes" / "busco_genome_vs_proteome.tsv", f"{prefix}.busco_genome_vs_proteome.tsv",
     "Conserved genes complete in the genome but not in the proteome, to inspect", False),
    (REL / "decision.json", "decision.json", "Assembly selection: reason and criteria", False),
]

rows, missing = [], []
for src, name, content, compress in items:
    if src is None or not Path(src).is_file() or Path(src).stat().st_size == 0:
        missing.append(f"{name}: {content}")
        continue
    dst = OUT / name
    if compress:
        with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    else:
        shutil.copy(src, dst)
    h = hashlib.sha256(dst.read_bytes()).hexdigest()
    rows.append((name, content, dst.stat().st_size, h))

# Evidence behind the release (summaries, criteria, parameters), as referenced by the manifest
evidence = REL / manifest.get("evidence", "evidence")
if evidence.is_dir():
    for f in sorted(evidence.rglob("*")):
        if f.is_file():
            dst = OUT / "evidence" / f.relative_to(evidence)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(f, dst)
            rows.append((str(dst.relative_to(OUT)), "Release evidence", dst.stat().st_size,
                         hashlib.sha256(dst.read_bytes()).hexdigest()))

# Manifest of the delivery: same record, with the names of the delivered files. The
# assembly checksum is that of the uncompressed FASTA, as in the release.
delivered = dict(manifest)
delivered.update(assembly=f"{prefix}.fa.gz", assembly_compressed="gzip",
                 sha256_of="uncompressed assembly FASTA",
                 mitogenome=f"{prefix}.mitogenome.fa" if manifest.get("mitogenome") else None,
                 contig_names=f"{prefix}.contig_names.tsv" if manifest.get("contig_names") else None,
                 decision="decision.json" if (REL / "decision.json").is_file() else None,
                 evidence="evidence" if evidence.is_dir() else None)
(OUT / "manifest.json").write_text(json.dumps(delivered, indent=2) + "\n")
rows.append(("manifest.json", "Release record: version, checksums, provenance (delivered file names)",
             (OUT / "manifest.json").stat().st_size, hashlib.sha256((OUT / "manifest.json").read_bytes()).hexdigest()))

with open(OUT / "inventory.tsv", "w") as inv:
    inv.write("file\tcontent\tbytes\tsha256\n")
    for r in rows:
        inv.write("\t".join(map(str, r)) + "\n")

(OUT / "README.txt").write_text(f"""Genome assembly delivery: {manifest['sample']} version {manifest['version']}
Species: {manifest.get('species')}

Files are listed in inventory.tsv with their SHA-256 checksums. To verify them:
    sha256sum <file>    and compare with the inventory (or: cut -f4,1 inventory.tsv)

To use the assembly with this pipeline again, decompress it (gunzip) and set
"assembly" in manifest.json to the decompressed file name; its SHA-256 is then checked.

Sequence names: the assembly contigs are ctg000001, ctg000002, ... sorted by length; MT is
the mitochondrial genome. The original assembler names are in {prefix}.contig_names.tsv.
The repeat-masked assembly and the annotations cover the nuclear contigs only.

The report (report.html, report.docx, if the report stage was run) explains the results, the criteria used to accept
the assembly and its limitations. manifest.json and decision.json record how this
version was produced and why it was selected.

Not included:
""" + "".join(f"    {m}\n" for m in missing) + """    Partially phased haplotypes from hifiasm: not polished and not screened for adaptors
    or contamination, available on request.
""")
