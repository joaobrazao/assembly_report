#!/usr/bin/env nextflow

// Fish genome assembly, annotation and report from ONT reads.
// Entry points: --reads_bam (from the reads) or --manifest (from a frozen assembly).
// Stop point:   --until <stage>.

import groovy.json.JsonSlurper

include { BAM_TO_FASTQ; FILTER_READS; SUBSAMPLE; READ_STATS; NANOPLOT; KMC_HISTO; GENOMESCOPE } from './modules/reads'
include { HIFIASM; FLYE; DORADO_ALIGN; SORT_BAM; DORADO_POLISH; PURGE_SPLIT; PURGE_MAP; PURGE_DUPS } from './modules/assembly'
include { FCS_ADAPTOR; KRAKEN; KRAKEN_FILTER; MITO_REFERENCE; MITOHIFI; MITO_MAP; SPLIT_MITO; GFASTATS; MERYL_DB; MERQURY; INSPECTOR; TIDK; FREEZE } from './modules/finish'
include { BUSCO as BUSCO_GENOME; BUSCO as BUSCO_PROTEOME } from './modules/finish'
include { NUCLEAR_ONLY; REPEATMODELER; REPEATMASKER; GALBA; REPORT } from './modules/annotation'

def stages() {
    ['reads_qc', 'kmer', 'assembly', 'polish', 'purge', 'decontam', 'mito', 'evaluate', 'freeze',
     'repeats', 'genes', 'report']
}

// True if the stage is at or before --until
def upto(stage) { stages().indexOf(stage) <= stages().indexOf(params.until) }

// Passes the channel through only if the stage is to run; downstream stages then receive nothing
def gate(ch, stage) { upto(stage) ? ch : Channel.empty() }

// '800m' -> 800000000
def bases(size) {
    def m = (size.toString().toLowerCase() =~ /^([\d.]+)([kmg]?)$/)
    if (!m) error "Invalid --genome_size '${size}' (expected e.g. 800m or 1.2g)"
    def mult = ['': 1, k: 1e3, m: 1e6, g: 1e9][m[0][2]]
    ((m[0][1] as double) * mult) as long
}

def sha256(path) {
    def md = java.security.MessageDigest.getInstance('SHA-256')
    path.withInputStream { is ->
        def buf = new byte[1 << 20]
        int n
        while ((n = is.read(buf)) > 0) md.update(buf, 0, n)
    }
    md.digest().encodeHex().toString()
}

// Reads -> frozen assembly + manifest.json
workflow ASSEMBLY {
    take:
    bam

    main:
    asms = params.assemblers.tokenize(',')
    busco_dl = params.busco_downloads ? file(params.busco_downloads, checkIfExists: true) : []

    // reads_qc
    BAM_TO_FASTQ(bam)
    FILTER_READS(BAM_TO_FASTQ.out.fastq)
    reads = FILTER_READS.out
    READ_STATS(BAM_TO_FASTQ.out.fastq.mix(FILTER_READS.out).collect())
    NANOPLOT(reads)

    // kmer
    KMC_HISTO(gate(reads, 'kmer'))
    GENOMESCOPE(KMC_HISTO.out)

    // assembly
    asm_reads = gate(reads, 'assembly')
    if (params.genome_size) {
        SUBSAMPLE(asm_reads, bases(params.genome_size) * params.target_cov)
        asm_reads = SUBSAMPLE.out
    }
    HIFIASM(asm_reads.filter { 'hifiasm' in asms })
    FLYE(asm_reads.filter { 'flye' in asms })
    drafts = HIFIASM.out.fasta.mix(FLYE.out.fasta)

    // polish
    to_polish = gate(drafts, 'polish').branch { name, fasta ->
        yes: name == 'flye' || params.polish_hifiasm
        no: true
    }
    DORADO_ALIGN(to_polish.yes, bam)
    SORT_BAM(DORADO_ALIGN.out)
    DORADO_POLISH(SORT_BAM.out)
    polished = DORADO_POLISH.out.mix(to_polish.no)

    // purge
    purged = gate(polished, 'purge')
    if (params.purge) {
        PURGE_SPLIT(purged)
        PURGE_MAP(PURGE_SPLIT.out, reads)
        PURGE_DUPS(PURGE_MAP.out)
        purged = PURGE_DUPS.out.fasta
    }

    // decontam
    FCS_ADAPTOR(gate(purged, 'decontam'))
    KRAKEN(FCS_ADAPTOR.out.fasta, params.kraken_db ? file(params.kraken_db, checkIfExists: true) : [])
    KRAKEN_FILTER(KRAKEN.out)

    // mito
    MITO_REFERENCE(gate(Channel.of(params.mito_species), 'mito'))
    MITOHIFI(gate(KRAKEN_FILTER.out.fasta, 'mito'), MITO_REFERENCE.out.first())
    SPLIT_MITO(MITOHIFI.out.mito)
    MITO_MAP(MITOHIFI.out.genbank)
    candidates = SPLIT_MITO.out.split              // tuple(name, nuclear, mitogenome)

    // evaluate
    nuclear = gate(candidates, 'evaluate').map { name, nuc, mito -> tuple(name, nuc) }
    GFASTATS(nuclear)
    BUSCO_GENOME(nuclear, 'genome', busco_dl)
    MERYL_DB(gate(reads, 'evaluate'))
    MERQURY(nuclear, MERYL_DB.out)
    INSPECTOR(nuclear, reads)
    TIDK(nuclear)

    // freeze: only the candidate chosen with --freeze. The mitogenome is the sample's:
    // taken from any candidate that assembled it (empty file if none did).
    mitogenome = candidates.map { name, nuc, mito -> mito }.collect()
        .map { mitos -> mitos.find { it.size() > 0 } ?: mitos[0] }
    // A candidate can only be frozen once all its assessments have finished
    evaluated = GFASTATS.out.join(BUSCO_GENOME.out).join(MERQURY.out).join(INSPECTOR.out.summary).join(TIDK.out)
        .map { it[0] }
    chosen = gate(candidates, 'freeze').join(evaluated).filter { it[0] == params.freeze }
        .map { name, nuc, mito -> tuple(name, nuc) }
    FREEZE(chosen, mitogenome)

    emit:
    frozen = FREEZE.out.fasta
}

workflow {
    if (!(params.until in stages()))
        error "Invalid --until '${params.until}'. Stages: ${stages().join(', ')}"
    if ((params.reads_bam == null) == (params.manifest == null))
        error "Provide exactly one entry point: --reads_bam or --manifest"
    if (params.freeze && !(params.freeze in params.assemblers.tokenize(',')))
        error "--freeze '${params.freeze}' is not among --assemblers '${params.assemblers}'"
    if (params.annotate && !params.proteins)
        error "--annotate requires --proteins"

    outdir = file(params.outdir).toAbsolutePath().toString()

    if (params.manifest) {
        if (!upto('repeats'))
            error "With --manifest the pipeline starts at 'repeats'; --until '${params.until}' leaves nothing to run"
        // Paths in the manifest are relative to its directory (absolute paths also work)
        def mf = file(params.manifest, checkIfExists: true).toAbsolutePath()
        def manifest = new JsonSlurper().parseText(mf.text)
        def assembly = mf.parent.resolve(manifest.assembly)
        if (!assembly.exists())
            error "Assembly in the manifest not found: ${assembly}"
        if (!manifest.sha256)
            log.warn "The manifest has no sha256: the assembly was not verified"
        else if (sha256(assembly) != manifest.sha256)
            error "Checksum mismatch: ${assembly} is not the assembly recorded in the manifest"
        log.info "Frozen assembly: ${assembly} (${manifest.sample} v${manifest.version}, ${manifest.assembler})"
        frozen = Channel.fromPath(assembly)
        sample = manifest.sample ?: params.sample
        mito_id = manifest.mito_id
    }
    else {
        if (upto('decontam') && !params.kraken_db)
            error "--kraken_db is required from the 'decontam' stage onwards"
        // With these options Nextflow wraps each task in a bash script inside the container,
        // and the FCS-adaptor image (distroless) has no bash
        if (upto('decontam') && session.statsEnabled)
            error "-with-trace, -with-report and -with-timeline cannot be used up to the 'decontam' stage: " +
                  "the FCS-adaptor container has no bash"
        ASSEMBLY(Channel.value(file(params.reads_bam, checkIfExists: true)))
        frozen = ASSEMBLY.out.frozen
        sample = params.sample
        mito_id = 'MT'
        if (upto('freeze') && !params.freeze)
            log.info "No --freeze given: the run stops after 'evaluate'. Compare ${outdir}/08_evaluate, " +
                     "then relaunch with -resume --freeze <${params.assemblers.replace(',', '|')}>"
    }

    // repeats, on the nuclear sequences only
    nuclear = gate(frozen, 'repeats')
    if (mito_id) {
        NUCLEAR_ONLY(nuclear, mito_id)
        nuclear = NUCLEAR_ONLY.out
    }
    REPEATMODELER(nuclear)
    REPEATMASKER(REPEATMODELER.out.families, sample)
    last = REPEATMASKER.out.table

    // genes (conditional)
    if (params.annotate) {
        GALBA(gate(REPEATMASKER.out.masked, 'genes'), file(params.proteins, checkIfExists: true), sample)
        BUSCO_PROTEOME(GALBA.out.proteins.map { tuple('proteome', it) }, 'proteins',
                       params.busco_downloads ? file(params.busco_downloads, checkIfExists: true) : [])
        last = BUSCO_PROTEOME.out
    }

    // report: not rendered while report.qmd is still the template with example data,
    // so that a run never publishes a document that does not describe the sample
    if (file("${projectDir}/report/report.qmd").text.contains('Template with example data')) {
        if (upto('report'))
            log.warn "Stage 'report' skipped: report/report.qmd is still the example template"
    }
    else
        REPORT(file("${projectDir}/report"), outdir, gate(last, 'report').collect())
}
