#!/usr/bin/env nextflow

// Fish genome assembly, annotation and report from ONT reads.
// Entry points: --reads_bam (from the reads) or --manifest (from a frozen assembly).
//               --reads_bam with --assembly skips the assembly stage and evaluates that FASTA.
// Stop point:   --until <stage>.

import groovy.json.JsonSlurper

include { BAM_TO_FASTQ; FILTER_READS; SUBSAMPLE; READ_STATS; NANOPLOT; KMC_HISTO; GENOMESCOPE; PROFILE_CHECK } from './modules/reads'
include { HIFIASM; FLYE; DORADO_ALIGN; SORT_BAM; DORADO_POLISH; PURGE_SPLIT; PURGE_MAP; PURGE_DUPS } from './modules/assembly'
include { FCS_ADAPTOR; KRAKEN; CONTIG_DEPTH; CONTIG_REVIEW; MITO_REFERENCE; MITOHIFI; MITO_MAP; SPLIT_MITO; MITO_SELECT } from './modules/finish'
include { GFASTATS; MERYL_DB; MERQURY; INSPECTOR; TIDK; SUMMARISE; COMPARE; DECISION; FREEZE; RELEASE_RECORD } from './modules/finish'
include { GFASTATS as GFASTATS_DRAFT; MERQURY as MERQURY_DRAFT; SUMMARISE as SUMMARISE_DRAFT } from './modules/finish'
include { BUSCO as BUSCO_GENOME; BUSCO as BUSCO_DRAFT; BUSCO as BUSCO_PROTEOME } from './modules/finish'
include { NUCLEAR_ONLY; REPEATMODELER; REPEATMASKER; GALBA; GENE_QC; OMARK; BUSCO_GAP; RESULTS_TREE; PACKAGE; REPORT_INPUTS; REPORT } from './modules/annotation'

def stages() {
    ['reads_qc', 'kmer', 'assembly', 'polish', 'purge', 'mito', 'decontam', 'evaluate', 'freeze',
     'repeats', 'genes', 'package', 'report']
}

// Candidate names: the external assembly alone, or the assemblers run by the pipeline
def candidates() { params.assembly ? [params.assembly_label] : params.assemblers.tokenize(',') }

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

// params.json, software.tsv (containers declared in the modules) and run.json
// (pipeline revision, Kraken2 database), staged into the release record
def provenance() {
    def dir = file("${workflow.workDir}/provenance")
    dir.mkdirs()
    // rewritten only when the content changes: an unchanged file keeps its timestamp, so
    // -resume does not repeat the release record
    def put = { name, text -> def f = dir.resolve(name); if (!f.exists() || f.text != text) f.text = text }
    put('params.json', groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params)))
    def rows = ['process\tcontainer']
    file("${projectDir}/modules").listFiles().sort().each { f ->
        def proc = null
        f.eachLine { line ->
            def p = line =~ /^process (\w+)/
            if (p) proc = p[0][1]
            def c = line =~ /container '([^']+)'/
            if (c && proc) rows << "${proc}\t${c[0][1]}"
        }
    }
    put('software.tsv', rows.join('\n') + '\n')
    def git = { args -> try { "git -C ${projectDir} ${args}".execute().text.trim() } catch (e) { '' } }
    def kdb = params.kraken_db ? file(params.kraken_db) : null
    def run = [pipeline_revision: git('rev-parse HEAD') ?: null,
               pipeline_uncommitted_changes: git('status --porcelain') ? true : false,
               nextflow_version: nextflow.version.toString(),
               kraken_db: kdb ? [name: kdb.name, hash_k2d_bytes: kdb.resolve('hash.k2d').size(),
                                 hash_k2d_modified: new Date(kdb.resolve('hash.k2d').lastModified()).format('yyyy-MM-dd')] : null,
               busco_lineage: params.busco_lineage]
    put('run.json', groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(run)))
    Channel.of([dir.resolve('params.json'), dir.resolve('software.tsv'), dir.resolve('run.json')])
}

// Reads -> frozen assembly + manifest.json
workflow ASSEMBLY {
    take:
    bam

    main:
    asms = candidates()
    busco_dl = params.busco_downloads ? file(params.busco_downloads, checkIfExists: true) : []

    // reads_qc
    BAM_TO_FASTQ(bam)
    FILTER_READS(BAM_TO_FASTQ.out.fastq)
    reads = FILTER_READS.out
    NANOPLOT(reads)

    // kmer
    // at two k values: the size is only used if the model fits and is stable
    KMC_HISTO(gate(reads, 'kmer'), [params.kmer, params.kmer_check])
    GENOMESCOPE(KMC_HISTO.out)
    PROFILE_CHECK(GENOMESCOPE.out.collect())
    PROFILE_CHECK.out.subscribe { json ->
        def check = new JsonSlurper().parse(json.toFile())
        check.flags.each { log.warn "Genome profile: ${it}" }
    }

    // assembly
    asm_reads = gate(reads, 'assembly')
    if (params.genome_size && !params.assembly) {
        SUBSAMPLE(asm_reads, bases(params.genome_size) * params.target_cov)
        asm_reads = SUBSAMPLE.out
    }
    // statistics of the raw, filtered and (if subsampled) assembly reads
    READ_STATS(BAM_TO_FASTQ.out.fastq.mix(FILTER_READS.out).mix(params.genome_size && !params.assembly ? SUBSAMPLE.out : Channel.empty()).collect())
    if (params.assembly) {
        // assembled outside the pipeline: it enters as the only candidate
        drafts = Channel.of(tuple(params.assembly_label, file(params.assembly, checkIfExists: true)))
    }
    else {
        HIFIASM(asm_reads.filter { 'hifiasm' in asms })
        FLYE(asm_reads.filter { 'flye' in asms })
        drafts = HIFIASM.out.fasta.mix(FLYE.out.fasta)
    }

    // polish
    to_polish = gate(drafts, 'polish').branch { name, fasta ->
        yes: params.assembly ? params.polish_external : (name == 'flye' || params.polish_hifiasm)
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

    // mito: adaptors are trimmed first; the mitochondrial contigs are then separated, so that
    // their high read depth cannot make the contamination review remove them
    FCS_ADAPTOR(gate(purged, 'mito'))
    MITO_REFERENCE(gate(Channel.of(params.mito_species), 'mito'))
    MITOHIFI(FCS_ADAPTOR.out.fasta, MITO_REFERENCE.out.first())
    SPLIT_MITO(MITOHIFI.out.mito)
    MITO_MAP(MITOHIFI.out.genbank)

    // decontam: taxonomy, GC and depth reviewed per nuclear contig
    to_review = gate(SPLIT_MITO.out.nuclear, 'decontam')
    KRAKEN(to_review, params.kraken_db ? file(params.kraken_db, checkIfExists: true) : [])
    CONTIG_DEPTH(to_review, reads)
    CONTIG_REVIEW(KRAKEN.out.join(CONTIG_DEPTH.out))

    // evaluate the reviewed nuclear sequences of each candidate
    nuclear = gate(CONTIG_REVIEW.out.fasta, 'evaluate')
    GFASTATS(nuclear)
    BUSCO_GENOME(nuclear, 'genome', busco_dl)
    MERYL_DB(gate(reads, 'evaluate'))
    MERQURY(nuclear, MERYL_DB.out)
    INSPECTOR(nuclear, reads)
    TIDK(nuclear)
    evidence = GFASTATS.out.join(BUSCO_GENOME.out.json).join(MERQURY.out).join(INSPECTOR.out.summary)
        .join(TIDK.out).join(CONTIG_REVIEW.out.table).join(BUSCO_GENOME.out.table)
        .map { it -> tuple(it[0], it[1..-1].flatten()) }
    SUMMARISE(evidence, PROFILE_CHECK.out)

    // polishing check: each polished draft before and after polishing, at the same point
    // (before purging, mitogenome separation and contamination review). Merqury uses the
    // same reads as the polishing, so the QV gain is indicative only.
    // It costs a BUSCO and a Merqury run on two extra assemblies per polished candidate;
    // --polish_check false skips it.
    polish_check = !params.polish_check ? Channel.empty() :
        gate(to_polish.yes.map { name, fasta -> tuple("${name}_unpolished".toString(), fasta) }
        .mix(DORADO_POLISH.out.map { name, fasta -> tuple("${name}_polished".toString(), fasta) }), 'evaluate')
    GFASTATS_DRAFT(polish_check)
    BUSCO_DRAFT(polish_check, 'genome', busco_dl)
    MERQURY_DRAFT(polish_check, MERYL_DB.out)
    SUMMARISE_DRAFT(GFASTATS_DRAFT.out.join(BUSCO_DRAFT.out.json).join(MERQURY_DRAFT.out)
        .map { it -> tuple(it[0], it[1..-1].flatten()) }, PROFILE_CHECK.out)

    COMPARE(SUMMARISE.out.mix(SUMMARISE_DRAFT.out).collect(), file("${projectDir}/conf/criteria.yaml"))

    // freeze: only the candidate chosen with --freeze, after the comparison, with a reason
    reference = MITO_REFERENCE.out.first().map { fa, gb -> fa.baseName }
    if (params.freeze && upto('freeze')) {
        DECISION(COMPARE.out.json, params.freeze)
        MITO_SELECT(SPLIT_MITO.out.mito.map { n, f, st -> [f, st] }.flatten().collect(),
                    SPLIT_MITO.out.mito.map { it[0] }.toList(), params.freeze, reference)
        chosen = CONTIG_REVIEW.out.fasta.filter { it[0] == params.freeze }
        FREEZE(chosen, MITO_SELECT.out.fasta)
        evidence_files = evidence.filter { it[0] == params.freeze }.map { it[1] }.flatten()
            .mix(SUMMARISE.out, SUMMARISE_DRAFT.out, COMPARE.out.json, PROFILE_CHECK.out,
                 BAM_TO_FASTQ.out.read_groups, BAM_TO_FASTQ.out.sha256,
                 Channel.of(file("${projectDir}/conf/criteria.yaml")))
            .collect()
        RELEASE_RECORD(FREEZE.out, DECISION.out, MITO_SELECT.out.choice, evidence_files, provenance())
        // The annotation waits for the release record but takes the FASTA from FREEZE: its path
        // does not change when the record is rewritten, so -resume keeps the annotation cached
        frozen = FREEZE.out.map { it[0] }.combine(RELEASE_RECORD.out.manifest).map { fasta, manifest -> fasta }
        release = RELEASE_RECORD.out.evidence
        mito_choice = MITO_SELECT.out.choice.map { ['06_mito/mito_choice.json', it] }
    }
    else {
        frozen = Channel.empty()
        release = Channel.empty()
        mito_choice = Channel.empty()
    }

    // outputs read by the package and report stages, as [path in the results tree, file]
    def at = { dir, f -> ["${dir}/${f.name}".toString(), f] }
    report_files = READ_STATS.out.map { at('01_reads_qc', it) }
        .mix(GENOMESCOPE.out.map { at('02_kmer_profile', it) },
             PROFILE_CHECK.out.map { at('02_kmer_profile', it) },
             COMPARE.out.json.map { at('08_evaluate', it) },
             FCS_ADAPTOR.out.report.map { n, f -> at('07_decontam', f) },
             CONTIG_REVIEW.out.table.map { n, f -> at('07_decontam', f) },
             CONTIG_REVIEW.out.png.map { n, f -> at('07_decontam', f) },
             MITO_MAP.out.map { n, f -> at("06_mito/${n}", f) },
             MITOHIFI.out.genbank.map { n, f -> at("06_mito/${n}/mitohifi", f) },
             MERQURY.out.flatMap { n, files -> (files instanceof List ? files : [files])
                 .findAll { it.name.endsWith('.png') }.collect { at("08_evaluate/${n}/merqury", it) } },
             mito_choice)

    emit:
    frozen = frozen
    evidence = release
    report_files = report_files
}

workflow {
    if (!(params.until in stages()))
        error "Invalid --until '${params.until}'. Stages: ${stages().join(', ')}"
    if ((params.reads_bam == null) == (params.manifest == null))
        error "Provide exactly one entry point: --reads_bam or --manifest"
    if (params.assembly && !params.reads_bam)
        error "--assembly needs --reads_bam (the reads are used for polishing and evaluation)"
    if (params.freeze && !(params.freeze in candidates()))
        error "--freeze '${params.freeze}' is not among the candidates: ${candidates().join(', ')}"
    if (!(params.from in ['repeats', 'report']))
        error "Invalid --from '${params.from}': repeats | report"
    if (params.from == 'report' && !params.manifest)
        error "--from report needs --manifest"
    if (params.freeze && !params.freeze_reason)
        error "--freeze requires --freeze_reason \"<why this candidate is accepted>\""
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
        def ev = mf.parent.resolve(manifest.evidence ?: 'evidence')
        evidence = ev.exists() ? Channel.value(ev) : Channel.empty()     // absent in hand-written manifests
        sample = manifest.sample ?: params.sample
        mito_id = manifest.mito_id
        report_files = Channel.empty()       // assembly results come from the existing output folder
    }
    else {
        if (upto('decontam') && !params.kraken_db)
            error "--kraken_db is required from the 'decontam' stage onwards"
        ASSEMBLY(Channel.value(file(params.reads_bam, checkIfExists: true)))
        frozen = ASSEMBLY.out.frozen
        evidence = ASSEMBLY.out.evidence
        report_files = ASSEMBLY.out.report_files
        sample = params.sample
        mito_id = 'MT'
        if (upto('freeze') && !params.freeze)
            log.info "No --freeze given: the run stops after 'evaluate'. Compare ${outdir}/08_evaluate, " +
                     "then relaunch with -resume --freeze <${candidates().join('|')}>"
    }

    // repeats, on the nuclear sequences only (skipped with --from report: results already exist)
    nuclear = params.from == 'report' ? Channel.empty() : gate(frozen, 'repeats')
    if (mito_id) {
        NUCLEAR_ONLY(nuclear, mito_id)
        nuclear = NUCLEAR_ONLY.out
    }
    REPEATMODELER(nuclear)
    REPEATMASKER(REPEATMODELER.out.families, sample)
    def at = { dir, f -> ["${dir}/${f.name}".toString(), f] }
    report_files = report_files.mix(
        REPEATMASKER.out.masked.map { at('10_repeats', it) }, REPEATMASKER.out.table.map { at('10_repeats', it) },
        REPEATMASKER.out.gff.map { at('10_repeats', it) }, REPEATMASKER.out.divsum.map { at('10_repeats', it) },
        REPEATMODELER.out.families.map { fa, fam -> at('10_repeats', fam) })

    // genes (conditional)
    if (params.annotate && params.from != 'report') {
        proteins = file(params.proteins, checkIfExists: true)
        GALBA(gate(REPEATMASKER.out.masked, 'genes'), proteins, sample)
        BUSCO_PROTEOME(GALBA.out.proteins.map { tuple('proteome', it) }, 'proteins',
                       params.busco_downloads ? file(params.busco_downloads, checkIfExists: true) : [])
        GENE_QC(GALBA.out.gtf, GALBA.out.proteins, GALBA.out.cds, proteins)
        omark = Channel.empty()
        if (params.omamer_db) {
            OMARK(GALBA.out.proteins, GENE_QC.out.isoforms, file(params.omamer_db, checkIfExists: true))
            omark = OMARK.out
        }
        else
            log.info "OMArk not run: no --omamer_db (reported as not assessed)"
        BUSCO_GAP(evidence.map { it.resolve('full_table.tsv') }.filter { it.exists() },
                  BUSCO_PROTEOME.out.table.map { it[1] })
        report_files = report_files.mix(
            GALBA.out.gtf.map { at('11_genes/galba', it) }, GALBA.out.proteins.map { at('11_genes/galba', it) },
            GALBA.out.cds.map { at('11_genes/galba', it) }, GENE_QC.out.stats.map { at('11_genes', it) },
            GENE_QC.out.provenance.map { at('11_genes', it) },
            BUSCO_PROTEOME.out.json.map { n, f -> at('11_genes/busco_proteome', f) },
            BUSCO_GAP.out.map { at('11_genes', it) }, omark.map { at('11_genes', it) })
    }

    // package and report, from the release folder and the published results
    release_dir = params.manifest ? Channel.value(file(params.manifest).toAbsolutePath().parent)
                                  : evidence.map { it.parent }
    // results tree: this run's outputs by channel (it waits for all of them). A run that starts
    // from a manifest did not produce the assembly results (nor, with --from report, the
    // annotation): those are taken from the existing output folder. Runs only once there is a
    // release to package.
    if (upto('package')) {
        def base = params.manifest ? file(params.outdir).toAbsolutePath() : null
        entries = report_files.toList().map { [it] }.combine(release_dir.first()).map { l, r -> l }
        RESULTS_TREE(entries.map { l -> l.collect { it[1] } }, entries.map { l -> l.collect { it[0] } },
                     base && base.exists() ? base : [])
        PACKAGE(release_dir, RESULTS_TREE.out)
        REPORT_INPUTS(file("${projectDir}/report"), gate(release_dir, 'report'), RESULTS_TREE.out,
                      params.trees ? file(params.trees, checkIfExists: true) : [], PACKAGE.out.inventory)
        REPORT(REPORT_INPUTS.out.build)
    }
}
