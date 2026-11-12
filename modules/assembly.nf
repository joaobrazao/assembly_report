// Stages: assembly, polish, purge
// Candidate assemblies travel as tuple(name, fasta), name = hifiasm | flye.

process HIFIASM {
    label 'heavy'
    container 'quay.io/biocontainers/hifiasm:0.25.0--h5ca1c30_0'
    publishDir "${params.outdir}/03_assembly/hifiasm", mode: 'copy'

    input:
    path reads

    output:
    tuple val('hifiasm'), path('hifiasm.fa'), emit: fasta
    path '*.hap?.p_ctg.gfa', optional: true

    script:
    """
    hifiasm --ont -t $task.cpus --telo-m ${params.telo_motif} ${params.hifiasm_args} -o ${params.sample} $reads
    awk '/^S/ {print ">"\$2; print \$3}' ${params.sample}.bp.p_ctg.gfa > hifiasm.fa
    """

    stub:
    "touch hifiasm.fa"
}

process FLYE {
    label 'heavy'
    container 'quay.io/biocontainers/flye:2.9.6--py313h7fbb527_1'
    publishDir "${params.outdir}/03_assembly/flye", mode: 'copy'

    input:
    path reads

    output:
    tuple val('flye'), path('flye.fa'), emit: fasta
    path 'assembly_info.txt'

    script:
    """
    flye --nano-hq $reads --out-dir out --threads $task.cpus
    cp out/assembly.fasta flye.fa
    cp out/assembly_info.txt .
    """

    stub:
    "touch flye.fa assembly_info.txt"
}

process DORADO_ALIGN {
    label 'heavy'
    container 'nanoporetech/dorado@sha256:832c995858ac5418f4357d87c31faf8259e4dba45201c78216704baa05d651c6'   // 2.1.1

    input:
    tuple val(name), path(fasta)
    path bam

    output:
    tuple val(name), path(fasta), path('aligned.bam')

    script:
    // lr:hqae: preset suggested (unofficially) by the dorado docs for diploid genomes
    """
    dorado aligner -t $task.cpus --mm2-opts "-x lr:hqae" $fasta $bam > aligned.bam
    """

    stub:
    "touch aligned.bam"
}

process SORT_BAM {
    label 'heavy'
    container 'quay.io/biocontainers/samtools:1.25--h9dcdb79_0'

    input:
    tuple val(name), path(fasta), path(bam)

    output:
    tuple val(name), path(fasta), path('sorted.bam'), path('sorted.bam.bai')

    script:
    """
    samtools sort -@ $task.cpus -o sorted.bam $bam
    samtools index -@ $task.cpus sorted.bam
    """

    stub:
    "touch sorted.bam sorted.bam.bai"
}

process DORADO_POLISH {
    label 'heavy'
    label 'gpu'
    container 'nanoporetech/dorado@sha256:832c995858ac5418f4357d87c31faf8259e4dba45201c78216704baa05d651c6'   // 2.1.1
    publishDir "${params.outdir}/04_polish", mode: 'copy'

    input:
    tuple val(name), path(fasta), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.polished.fa")

    script:
    """
    dorado polish -t $task.cpus $bam $fasta > ${name}.polished.fa
    """

    stub:
    "touch ${name}.polished.fa"
}

process PURGE_SPLIT {
    container 'quay.io/biocontainers/purge_dups:1.2.6--h577a1d6_3'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path(fasta), path('split.fa')

    script:
    "split_fa $fasta > split.fa"

    stub:
    "touch split.fa"
}

process PURGE_MAP {
    label 'heavy'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'

    input:
    tuple val(name), path(fasta), path(split)
    path reads

    output:
    tuple val(name), path(fasta), path('reads.paf.gz'), path('self.paf.gz')

    script:
    """
    minimap2 -x map-ont -t $task.cpus $fasta $reads | gzip > reads.paf.gz
    minimap2 -x asm5 -DP -t $task.cpus $split $split | gzip > self.paf.gz
    """

    stub:
    "touch reads.paf.gz self.paf.gz"
}

process PURGE_DUPS {
    container 'quay.io/biocontainers/purge_dups:1.2.6--h577a1d6_3'
    publishDir "${params.outdir}/05_purge", mode: 'copy'

    input:
    tuple val(name), path(fasta), path(reads_paf), path(self_paf)

    output:
    tuple val(name), path("${name}.purged.fa"), emit: fasta
    path "${name}.haplotigs.fa"
    path "${name}.cutoffs"

    script:
    """
    pbcstat $reads_paf
    calcuts PB.stat > ${name}.cutoffs
    purge_dups -2 -T ${name}.cutoffs -c PB.base.cov $self_paf > dups.bed
    # get_seqs crashes on an empty list (nothing to purge)
    if [ -s dups.bed ]; then
        get_seqs -e dups.bed $fasta
        mv purged.fa ${name}.purged.fa
        mv hap.fa ${name}.haplotigs.fa
    else
        cp $fasta ${name}.purged.fa
        touch ${name}.haplotigs.fa
    fi
    """

    stub:
    "touch ${name}.purged.fa ${name}.haplotigs.fa ${name}.cutoffs"
}
