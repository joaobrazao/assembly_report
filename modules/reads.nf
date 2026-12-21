// Stages: reads_qc, kmer

process BAM_TO_FASTQ {
    label 'heavy'
    container 'quay.io/biocontainers/samtools:1.25--h9dcdb79_0'
    publishDir "${params.outdir}/01_reads_qc", mode: 'copy', pattern: '*.{txt,sha256}'

    input:
    path bam

    output:
    path "${params.sample}.raw.fastq.gz", emit: fastq
    path 'read_groups.txt', emit: read_groups
    path 'reads_bam.sha256', emit: sha256
    path 'move_tables_in_first_1000.txt'

    script:
    """
    # Basecaller model and move tables determine how dorado polish behaves
    samtools view -H $bam | grep '^@RG' > read_groups.txt || true
    sha256sum $bam | cut -d' ' -f1 > reads_bam.sha256
    samtools head -h 0 -n 1000 $bam | grep -c 'mv:B:' > move_tables_in_first_1000.txt || true
    samtools fastq -@ $task.cpus -0 ${params.sample}.raw.fastq.gz $bam
    """

    stub:
    "touch ${params.sample}.raw.fastq.gz read_groups.txt move_tables_in_first_1000.txt; echo stub > reads_bam.sha256"
}

process FILTER_READS {
    label 'heavy'
    container 'quay.io/biocontainers/chopper:0.15.0--h7f49ad2_0'

    input:
    path fastq

    output:
    path "${params.sample}.filtered.fastq.gz"

    script:
    """
    chopper -q ${params.min_q} -l ${params.min_len} -t $task.cpus -i $fastq \\
        | gzip > ${params.sample}.filtered.fastq.gz
    """

    stub:
    "touch ${params.sample}.filtered.fastq.gz"
}

process SUBSAMPLE {
    // Keeps the longest, highest-quality reads up to the target coverage
    container 'quay.io/biocontainers/filtlong:0.3.1--h077b44d_0'

    input:
    path fastq
    val target_bases

    output:
    path "${params.sample}.subsampled.fastq.gz"

    script:
    """
    filtlong --target_bases $target_bases $fastq | gzip > ${params.sample}.subsampled.fastq.gz
    """

    stub:
    "touch ${params.sample}.subsampled.fastq.gz"
}

process READ_STATS {
    label 'heavy'
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    publishDir "${params.outdir}/01_reads_qc", mode: 'copy'

    input:
    path fastqs

    output:
    path 'seqkit_stats.tsv'

    script:
    """
    seqkit stats -a -T -j $task.cpus $fastqs > seqkit_stats.tsv
    """

    stub:
    "touch seqkit_stats.tsv"
}

process NANOPLOT {
    label 'heavy'
    container 'quay.io/biocontainers/nanoplot:1.48.0--pyhdfd78af_1'
    publishDir "${params.outdir}/01_reads_qc", mode: 'copy'

    input:
    path fastq

    output:
    path 'nanoplot'

    script:
    """
    NanoPlot -t $task.cpus --fastq $fastq -o nanoplot --N50 --loglength
    """

    stub:
    "mkdir nanoplot"
}

process KMC_HISTO {
    label 'heavy'
    maxForks 1                      // the two k values run one after the other: each uses the full memory
    container 'quay.io/biocontainers/kmc:3.2.4--h5814d7d_6'
    publishDir "${params.outdir}/02_kmer_profile", mode: 'copy'

    input:
    path fastq
    each k

    output:
    tuple val(k), path("${params.sample}.k${k}.histo")

    script:
    """
    mkdir kmc_tmp
    kmc -k${k} -t$task.cpus -m${task.memory.toGiga()} -ci1 -cs10000 $fastq db kmc_tmp
    kmc_tools transform db histogram ${params.sample}.k${k}.histo -cx10000
    """

    stub:
    "touch ${params.sample}.k${k}.histo"
}

process GENOMESCOPE {
    container 'quay.io/biocontainers/genomescope2:2.1.0--py313r44hdfd78af_0'
    publishDir "${params.outdir}/02_kmer_profile", mode: 'copy'

    input:
    tuple val(k), path(histo)

    output:
    path "genomescope_k${k}"

    script:
    """
    genomescope2 -i $histo -o genomescope_k${k} -k ${k} -p ${params.ploidy} -n ${params.sample}
    """

    stub:
    "mkdir genomescope_k${k} && printf 'Genome Haploid Length  NA  1,000 bp\\nModel Fit  95%%  96%%\\n' > genomescope_k${k}/${params.sample}_summary.txt"
}

process PROFILE_CHECK {
    // Model fit and stability across k before the size is used (bin/check_genomescope.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/02_kmer_profile", mode: 'copy'

    input:
    path dirs

    output:
    path 'profile_check.json'

    script:
    def declared = params.genome_size ? "--genome_size ${params.genome_size}" : ''
    """
    check_genomescope.py profile_check.json $declared genomescope_k*/*_summary.txt
    """

    stub:
    "echo '{\"stable\": true, \"flags\": []}' > profile_check.json"
}
