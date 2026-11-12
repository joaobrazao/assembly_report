// Stages: repeats, genes, report. All run on the frozen assembly.

process NUCLEAR_ONLY {
    // The mitogenome is left out of repeat and gene annotation: it uses a different
    // genetic code and is annotated separately (MitoHiFi).
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    path fasta
    val mito_id

    output:
    path "${fasta.baseName}.nuclear.fa"

    script:
    "seqkit grep -v -p '$mito_id' $fasta > ${fasta.baseName}.nuclear.fa"

    stub:
    "touch ${fasta.baseName}.nuclear.fa"
}

process REPEATMODELER {
    label 'heavy'
    container 'dfam/tetools:2.01'
    publishDir "${params.outdir}/10_repeats", mode: 'copy', pattern: '*-families.*'

    input:
    path fasta

    output:
    tuple path(fasta), path('db-families.fa'), emit: families
    path 'db-families.stk'

    script:
    """
    BuildDatabase -name db $fasta
    RepeatModeler -database db -threads $task.cpus -LTRStruct
    """

    stub:
    "touch db-families.fa db-families.stk"
}

process REPEATMASKER {
    label 'heavy'
    container 'dfam/tetools:2.01'
    publishDir "${params.outdir}/10_repeats", mode: 'copy'

    input:
    tuple path(fasta), path(families)
    val sample

    output:
    path "${fasta}.masked", emit: masked
    path "${fasta}.tbl", emit: table
    path "${fasta}.out"
    path "${fasta}.out.gff"
    path "${sample}.divsum"

    script:
    // RepeatMasker runs 4 threads per -pa job with rmblast
    def jobs = Math.max(1, task.cpus.intdiv(4))
    """
    RepeatMasker -pa $jobs -lib $families -xsmall -gff -a -dir . $fasta
    calcDivergenceFromAlign.pl -s ${sample}.divsum ${fasta}.align
    """

    stub:
    "touch ${fasta}.masked ${fasta}.tbl ${fasta}.out ${fasta}.out.gff ${sample}.divsum"
}

process GALBA {
    // Protein-evidence annotation: no RNA-seq is available
    label 'heavy'
    container 'katharinahoff/galba-notebook:v1.0.11.2'
    publishDir "${params.outdir}/11_genes", mode: 'copy'

    input:
    path masked
    path proteins
    val sample

    output:
    path 'galba/galba.gtf', emit: gtf
    path 'galba/galba.aa', emit: proteins
    path 'galba/galba.codingseq'

    script:
    """
    # AUGUSTUS needs a writable config directory
    cp -r \$AUGUSTUS_CONFIG_PATH augustus_config
    export AUGUSTUS_CONFIG_PATH=\$PWD/augustus_config
    galba.pl --genome=$masked --prot_seq=$proteins --threads=$task.cpus \\
        --species=${sample} --workingdir=galba
    """

    stub:
    "mkdir galba && touch galba/galba.gtf galba/galba.aa galba/galba.codingseq"
}

process REPORT {
    container 'ghcr.io/quarto-dev/quarto@sha256:f3bf09558036c4f9995a8d90fe76a11eca58a58e279cd4da5ce07b7cf1028d11'   // 1.10.20
    publishDir "${params.outdir}/12_report", mode: 'copy'

    input:
    path 'report_src'               // the report/ directory: report.qmd and its figures
    val results_dir
    val ready                       // completion signal from the last analysis stage

    output:
    path 'report.html'
    path 'report.docx'

    script:
    """
    export HOME=\$PWD
    export RESULTS_DIR=$results_dir
    cp -rL report_src build
    quarto render build/report.qmd
    mv build/report.html build/report.docx .
    """

    stub:
    "touch report.html report.docx"
}
