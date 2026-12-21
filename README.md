# Fish genome assembly and report

Nextflow pipeline for the de novo assembly of a fish genome from Oxford
Nanopore reads (R10.4.1, SUP basecalling), its quality assessment, annotation,
client delivery and report.

## Layout

| Path | Content |
|---|---|
| `main.nf` | Workflow logic, entry points and stop points |
| `nextflow.config` | Parameters, resources, container engine |
| `modules/` | Processes, grouped by stage (`reads`, `assembly`, `finish`, `annotation`) |
| `bin/` | Python scripts run inside `appgenomics/pytools` (QC summaries, decision, manifest, report inputs, package) |
| `conf/criteria.yaml` | Acceptance criteria, each with its source (EBP, DToL or project) |
| `containers/pytools/` | Image for the scripts in `bin/` (pyCirclize, PyYAML) |
| `containers/fcs-adaptor/` | `ncbi/fcs-adaptor` with a `/bin/bash` (busybox), which Nextflow needs |
| `report/report.qmd` | Report skeleton; sample-specific sections are generated into `_generated/` |
| `report/example/` | Simulated results model for the template; `report/render.sh` renders it |
| `tests/` | Builder of the synthetic test set |

## Stages

`--until <stage>` stops after any stage.

| Group | Stage | Tools | Output |
|---|---|---|---|
| Assembly | `reads_qc` | samtools, chopper, seqkit, NanoPlot | `01_reads_qc` |
| | `kmer` | KMC, GenomeScope2 at k = 21 and 31, fit/stability check | `02_kmer_profile` |
| | `assembly` | hifiasm `--ont`, Flye `--nano-hq` (Filtlong if `--genome_size`) | `03_assembly` |
| | `polish` | dorado aligner + polish (Flye; hifiasm with `--polish_hifiasm`) | `04_polish` |
| | `purge` | purge_dups (only with `--purge`) | `05_purge` |
| | `mito` | FCS-adaptor, MitoHiFi (contig mode), NUMT-aware split, pyCirclize map | `06_mito` |
| | `decontam` | Kraken2 + read depth + GC, per-contig review | `07_decontam` |
| | `evaluate` | gfastats, BUSCO, Merqury, Inspector, tidk; polishing check; candidate comparison | `08_evaluate` |
| | `freeze` | decision record, mitogenome selection, release record | `09_freeze` |
| Annotation | `repeats` | RepeatModeler2, RepeatMasker | `10_repeats` |
| | `genes` | GALBA, BUSCO, gene-model checks, OMArk (with `--omamer_db`) | `11_genes` |
| Delivery | `package` | compressed files, inventory with checksums | `13_delivery` |
| | `report` | results model, generated sections, Quarto | `12_report` |

## Usage

### 0. Build the local images (once)

```bash
docker build -t appgenomics/pytools:1.0 containers/pytools
docker build -t appgenomics/fcs-adaptor:0.5.5 containers/fcs-adaptor
```

With Apptainer (`-profile apptainer`) the two local images are read as SIF files from
`containers/` (`--sif_dir`), built once from the Docker images (untested):

```bash
apptainer build containers/pytools_1.0.sif docker-daemon://appgenomics/pytools:1.0
apptainer build containers/fcs-adaptor_0.5.5.sif docker-daemon://appgenomics/fcs-adaptor:0.5.5
```

### 1. Assembly group, up to the comparison

```bash
nextflow run main.nf --reads_bam data/reads.bam --until kmer          # genome size first
nextflow run main.nf -resume --reads_bam data/reads.bam \
    --genome_size 800m --chromosomes 24 --kraken_db /path/to/k2_pluspf_16gb
```

Check `02_kmer_profile/profile_check.json` before trusting `--genome_size`, and
read `08_evaluate/comparison.tsv`, which compares the candidates against
`conf/criteria.yaml` and shows each polished draft before and after polishing
(`--polish_check false` skips that check, which costs a BUSCO and a Merqury run
on two extra assemblies).

### 1b. An assembly made outside the pipeline

```bash
nextflow run main.nf --reads_bam data/reads.bam --assembly assembly.fasta \
    --assembly_label flye_raw --kraken_db /path/to/k2_pluspf_16gb
```

The `assembly` stage is skipped and the FASTA becomes the only candidate
(`--freeze flye_raw`). It is polished with dorado unless `--polish_external false`;
all other stages run as usual, so the reads are still required.

### 2. Freeze the chosen candidate

```bash
nextflow run main.nf -resume --reads_bam data/reads.bam \
    --genome_size 800m --chromosomes 24 --kraken_db /path/to/k2_pluspf_16gb \
    --freeze hifiasm --freeze_reason "More contiguous, higher estimated QV" \
    --species "Genus species" --until freeze
```

`--freeze_reason` is required. `--busco_dup_exception "<reason>"` (or
`--busco_low_exception`) records a documented biological reason when a BUSCO
criterion is not met, for example a lineage with a recent genome duplication.
`09_freeze/` then holds the assembly, its checksum, the contig-name table,
`decision.json`, `manifest.json` and `evidence/` (summaries, criteria,
parameters, container list). Paths are relative, so the folder can be moved.
Without `--until freeze` the run continues into the annotation; `-resume` keeps
the annotation cached when the release record is rewritten.

### 3. Annotation, package and report, from a frozen assembly

```bash
nextflow run main.nf --manifest results/09_freeze/manifest.json \
    --annotate --proteins /path/to/Vertebrata.fa --proteins_source "OrthoDB v12 Vertebrata" \
    --omamer_db /path/to/LUCA.h5 --client "Client name" [--trees /path/to/nwk_folder]
nextflow run main.nf --manifest results/09_freeze/manifest.json --from report   # report only
```

On reopening, the assembly checksum is verified and the sample name comes from
the manifest. A hand-written manifest needs at least `assembly`; `sha256`,
`sample`, `version`, `mito_id`, `contig_names` and `evidence` are used if
present. Assembly results for the package and the report are then taken from
the existing `--outdir`, if it holds them.

## Decisions and rules

- **Deliverable**: collapsed primary assembly (haploid representation). The
  hifiasm haplotypes are not delivered: they are partially phased and are not
  screened for adaptors or contamination.
- **Criteria**: project criteria informed by EBP v7 and DToL genome notes, in
  `conf/criteria.yaml`; not a claim of EBP compliance (the reference standard
  needs chromosome-scale scaffolding). QV and k-mer completeness are marked
  *estimated*: they come from the same reads that built the assembly. The
  EBP-style notation carries an asterisk for that reason.
- **Mitogenome**: separated before the contamination review, so its high depth
  cannot get it removed. A MitoHiFi hit is mitochondrial when the reference
  matches ≥ 50 % of it (`--mito_min_cover`, MitoHiFi's own threshold; the
  reference is usually another species), whatever its length (concatemers);
  partly covered contigs stay nuclear and are flagged as possible NUMT carriers.
  The sample's mitogenome is the frozen candidate's if complete, otherwise the
  best among candidates; the choice and the reference accession are recorded.
- **Contamination**: a contig is removed only when a non-eukaryotic Kraken2
  classification is supported by atypical GC (> 5 points) or depth (< 0.25× or
  > 4× the typical); otherwise it is kept and flagged for review. Eukaryotic
  contamination is not detected. FCS-GX (512 GiB RAM) is an optional external
  check, not run by the pipeline.
- **Telomeres**: completeness is relative to the expected chromosome ends
  (`--chromosomes`, haploid number); without it, not assessed.
- **Report**: every sample-specific statement comes from `results.json`;
  missing values appear as "not assessed". Phylogeny appears only with `--trees`.

## Status

- Last verified end to end on the synthetic set before this revision. The
  current revision (review corrections) has only been syntax-checked: it has
  not been run, in stub mode or with tools.
- Known open issues: `dorado polish` failed in the last synthetic run (cause
  not investigated); the `appgenomics/fcs-adaptor` image is untested.
- Thresholds (GenomeScope fit 90 %, size 10 %, GC 5 points, depth ratio 0.25,
  mito cover 0.5, telomere repeats 25 per window) are uncalibrated.
- The result parsers (gfastats, BUSCO, Merqury, Inspector, tidk, RepeatMasker,
  OMArk) stop with an error when a file is present but not recognised, rather
  than reporting "not assessed"; except for GenomeScope, none has yet been
  checked against real output.
- False duplications are not computed (Merqury spectrum shown for inspection).
- Not tested: real ONT data, a realistic genome size, Apptainer.

## Deferred, with reasons

- **LRGE** (genome size from read overlaps): cross-check if GenomeScope is unstable; not yet verified.
- **Helixer / Tiberius**: benchmark against GALBA on real data, not merged by default.
- **Earl Grey / TEtrimmer**: only if repeat evolution is a client objective.
- **IQ-TREE 3**: recommended for the user-built trees supplied with `--trees`.
- **Functional annotation** (e.g. eggNOG-mapper): not implemented; reported as not assessed.

## Resources

- Local (WSL): 20 threads, 25 GB RAM, RTX 5070 Ti 16 GB.
- Server (SSH): 62 GB RAM. Memory and run time on a real fish genome are untested.
