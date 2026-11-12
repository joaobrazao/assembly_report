# Fish genome assembly and report

Nextflow pipeline for the de novo assembly of a fish genome from Oxford
Nanopore reads (R10.4.1, SUP basecalling), its quality assessment, annotation
and a client report.

## Layout

| Path | Content |
|---|---|
| `main.nf` | Workflow logic, entry points and stop points |
| `nextflow.config` | Parameters, resources, container engine |
| `modules/` | Processes, grouped by stage (`reads`, `assembly`, `finish`, `annotation`) |
| `bin/plot_mitogenome.py` | Circular map of the mitogenome from the MitoHiFi GenBank (pyCirclize) |
| `containers/pycirclize/` | Dockerfile for the map image; pyCirclize has no biocontainer |
| `report/report.qmd` | Quarto report (HTML and Word output); currently a template with example data |
| `report/make_example_figures.py` | Simulated figures for the template (`report/figures/`) |
| `results/` | Outputs, one directory per stage (not versioned) |

## Stages

The pipeline has three functional groups. `--until <stage>` stops after any stage.

| Group | Stage | Tools | Output |
|---|---|---|---|
| Assembly | `reads_qc` | samtools, chopper, seqkit, NanoPlot | `01_reads_qc` |
| | `kmer` | KMC, GenomeScope2 | `02_kmer_profile` |
| | `assembly` | hifiasm `--ont`, Flye `--nano-hq` (Filtlong if `--genome_size`) | `03_assembly` |
| | `polish` | dorado aligner + polish (Flye; hifiasm with `--polish_hifiasm`) | `04_polish` |
| | `purge` | purge_dups (only with `--purge`) | `05_purge` |
| | `decontam` | FCS-adaptor, Kraken2 + KrakenTools | `06_decontam` |
| | `mito` | MitoHiFi (contig mode), reference fetched from NCBI; pyCirclize map | `07_mito` |
| | `evaluate` | gfastats, BUSCO, Merqury, Inspector, tidk | `08_evaluate` |
| | `freeze` | seqkit; writes `manifest.json` | `09_freeze` |
| Annotation | `repeats` | RepeatModeler2, RepeatMasker | `10_repeats` |
| | `genes` | GALBA, BUSCO (only with `--annotate`) | `11_genes` |
| Delivery | `report` | Quarto | `12_report` |

## Usage

### 0. Build the local image (once)

```bash
docker build -t appgenomics/pycirclize:1.10.1 containers/pycirclize
```

### 1. Assembly group, up to the evaluation

Both assemblers are carried as candidates up to `evaluate`, where the run stops.

```bash
nextflow run main.nf --reads_bam data/reads.bam --until kmer          # genome size first
nextflow run main.nf -resume --reads_bam data/reads.bam \
    --genome_size 800m --kraken_db /path/to/k2_pluspf_16gb
```

### 2. Freeze the chosen candidate

After comparing `results/08_evaluate/{hifiasm,flye}`:

```bash
nextflow run main.nf -resume --reads_bam data/reads.bam \
    --genome_size 800m --kraken_db /path/to/k2_pluspf_16gb \
    --freeze flye --species "Genus species" --until freeze
```

This writes `results/09_freeze/<sample>.v<version>.fa`, its checksum, the table
of original and final contig names, and `manifest.json`. A candidate is frozen
only after all its assessments have finished. Without `--until freeze` the run
continues into the annotation group.

### 3. Annotation and report, from a frozen assembly

```bash
nextflow run main.nf --manifest results/09_freeze/manifest.json
nextflow run main.nf --manifest results/09_freeze/manifest.json \
    --annotate --proteins /path/to/Vertebrata.fa
```

Paths in the manifest are relative to its own directory, so `09_freeze` can be
moved or delivered as is. On reopening, the assembly checksum is verified and
the sample name is taken from the manifest.

An assembly frozen outside the pipeline can be used by writing the manifest by
hand. Fields read: `assembly` (required), `sample`, `version`, `assembler`,
`sha256` (verified if present) and `mito_id` (name of the mitochondrial
sequence, excluded from repeat and gene annotation).

### Other options

- `--assemblers hifiasm` runs a single assembler.
- `--purge` adds purge_dups; decide from BUSCO duplicates and the Merqury spectrum.
- `--mito_species` sets the species whose mitogenome MitoHiFi uses as reference
  (default *Danio rerio*; replace with the closest relative).
- `--kraken_confidence` (default 0.2) is the fraction of a contig's k-mers that
  must support a Kraken2 call. Review `06_decontam/*.kreport` and `*.removed.fa`.
- `--busco_lineage` (default `actinopterygii_odb12.2`).
- `--busco_downloads` points to pre-downloaded BUSCO data and runs offline.
- `--cpus`, `--memory` size the heavy processes (default 16 and 20 GB).
- `-profile apptainer` uses Apptainer instead of Docker.

## Closing the assembly

Proposed acceptance criteria before `--freeze` (after EBP):

- total size within about 10 % of the GenomeScope estimate;
- contig N50 above 1 Mb;
- BUSCO complete above 90-95 %, duplicated below about 5 %;
- QV above 40;
- species confirmed by COI (BOLD/NCBI) from the mitogenome in `07_mito`.

## Behaviour to know

- **Mitogenome**: hifiasm often leaves the mitogenome out. A candidate without a
  mitochondrial contig continues with an empty mitogenome; any other MitoHiFi
  failure stops the run. At freeze, the mitogenome of any candidate that
  assembled it is used. If none did, the frozen assembly has no `MT` and the
  manifest records `null`. `MT` is excluded from repeat and gene annotation.
- **Trace options**: `-with-trace`, `-with-report` and `-with-timeline` are
  refused up to the `decontam` stage, because they require bash inside the
  FCS-adaptor container, which has none.
- **Contamination**: with `--kraken_confidence 0` every long contig is classified
  from chance k-mer matches and the whole assembly is removed.
- **Polishing**: `dorado polish` downloads its model at run time and needs the
  basecaller model in the BAM `@RG` header.
- **Report**: the `report` stage is skipped while `report/report.qmd` is the
  template with example data. The Quarto image has no R or Python; code chunks
  will need another image.

## Decisions

- **Deliverable**: collapsed primary assembly (haploid representation). The
  hifiasm haplotypes are supplementary, partially phased and unpolished.
- **Coverage**: subsampled to `--target_cov` (60x), favouring the longest reads.
- **Contamination**: Kraken2 with a 16 GB database instead of FCS-GX, which
  needs 512 GiB of RAM. Only contigs classified as Bacteria, Archaea or Viruses
  are removed.
- **Annotation**: only if genome BUSCO exceeds about 90 % and contig N50 is in
  the megabase range. No RNA-seq is available, so it is protein-based.

## Status

- Assembly group (`reads_qc` to `freeze`): run end to end with Docker on a
  synthetic set (600 kb diploid genome, zebrafish mitogenome, phage lambda as
  contaminant, Kraken2 viral database, BUSCO `eukaryota_odb12`).
- Annotation group (`repeats`, `genes`, `report`): run end to end from a
  hand-written manifest on a 5 Mb region of zebrafish chromosome 25
  (138 repeat families, 32 % masked, 229 genes predicted by GALBA).
- Not tested: real ONT data, a genome of realistic size, the `apptainer`
  profile, and `purge_dups` actually removing haplotigs.
- Not yet implemented: BlobToolKit plot, Helixer, eggNOG-mapper, OMArk, and
  the tables and figures of the report.
- Not yet implemented: assembling the delivery package (compressed files,
  haplotypes as FASTA, file inventory) and recording the acceptance decision.

## Resources

- Local (WSL): 20 threads, 25 GB RAM, RTX 5070 Ti 16 GB.
- Server (SSH): 62 GB RAM. Whether it suffices for assembly depends on the
  genome size from the `kmer` stage.

## Known limitations

- Contig-level assembly: no Hi-C data.
- QV is estimated from the same ONT reads and is not independent.
- Annotation, if produced, has no transcript evidence.
