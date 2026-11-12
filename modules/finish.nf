// Stages: decontam, mito, evaluate, freeze

process FCS_ADAPTOR {
    container 'ncbi/fcs-adaptor:0.5.5'
    shell '/bin/sh', '-ue'          // distroless image: no bash
    publishDir "${params.outdir}/06_decontam", mode: 'copy', pattern: '*.txt'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}.adaptor_clean.fa"), emit: fasta
    path "${name}.fcs_adaptor_report.txt"

    script:
    """
    /app/fcs/bin/av_screen_x -o fcs_out --euk $fasta
    # FCS-adaptor prefixes the sequence names with 'lcl|'
    sed 's/^>lcl|/>/' fcs_out/cleaned_sequences/* > ${name}.adaptor_clean.fa
    cp fcs_out/fcs_adaptor_report.txt ${name}.fcs_adaptor_report.txt
    """

    stub:
    "touch ${name}.adaptor_clean.fa ${name}.fcs_adaptor_report.txt"
}

process KRAKEN {
    // Without a confidence threshold a long contig is classified from a handful of
    // chance k-mer matches, and the whole assembly can be flagged as contaminant.
    label 'heavy'
    container 'quay.io/biocontainers/kraken2:2.17.2--pl5321h3be2455_0'
    publishDir "${params.outdir}/06_decontam", mode: 'copy', pattern: '*.kreport'

    input:
    tuple val(name), path(fasta)
    path db

    output:
    tuple val(name), path(fasta), path("${name}.kraken"), path("${name}.kreport")

    script:
    """
    kraken2 --db $db --threads $task.cpus --confidence ${params.kraken_confidence} \\
        --output ${name}.kraken --report ${name}.kreport $fasta
    """

    stub:
    "touch ${name}.kraken ${name}.kreport"
}

process KRAKEN_FILTER {
    // Removes contigs classified as Bacteria (2), Archaea (2157) or Viruses (10239).
    // Eukaryotic hits are kept: with a database lacking fish, they are unreliable.
    container 'quay.io/biocontainers/krakentools:1.2.1--pyh7e72e81_0'
    publishDir "${params.outdir}/06_decontam", mode: 'copy'

    input:
    tuple val(name), path(fasta), path(kraken), path(kreport)

    output:
    tuple val(name), path("${name}.clean.fa"), emit: fasta
    path "${name}.removed.fa"

    script:
    """
    extract_kraken_reads.py -k $kraken -r $kreport -s $fasta -t 2 2157 10239 \\
        --include-children --exclude -o ${name}.clean.fa
    extract_kraken_reads.py -k $kraken -r $kreport -s $fasta -t 2 2157 10239 \\
        --include-children -o ${name}.removed.fa
    """

    stub:
    "touch ${name}.clean.fa ${name}.removed.fa"
}

process MITO_REFERENCE {
    // Fetched once for all candidates: parallel requests are rejected by NCBI (HTTP 429)
    container 'ghcr.io/marcelauliano/mitohifi:master'
    errorStrategy 'retry'
    maxRetries 3

    input:
    val species

    output:
    tuple path('ref/*.fasta'), path('ref/*.gb')

    script:
    """
    sleep ${(task.attempt - 1) * 30}
    findMitoReference.py --species "$species" --outfolder ref --min_length 14000
    """

    stub:
    "mkdir ref && touch ref/ref.fasta ref/ref.gb"
}

process MITOHIFI {
    label 'heavy'
    container 'ghcr.io/marcelauliano/mitohifi:master'
    publishDir "${params.outdir}/07_mito/${name}", mode: 'copy', pattern: 'mitohifi/{final_mitogenome.*,contigs_stats.tsv,mitohifi.log}'

    input:
    tuple val(name), path(fasta)
    tuple path(ref_fasta), path(ref_gb)

    output:
    tuple val(name), path(fasta), path('mitohifi/final_mitogenome.fasta'), path('mitohifi/contigs_stats.tsv'), emit: mito
    tuple val(name), path('mitohifi/final_mitogenome.gb'), optional: true, emit: genbank
    path 'mitohifi/final_mitogenome.*'
    path 'mitohifi/mitohifi.log'

    script:
    // -o 2: vertebrate mitochondrial genetic code
    """
    mkdir mitohifi && cd mitohifi
    # MitoHiFi aborts when the assembly has no mitochondrial contig (common with hifiasm).
    # Only that case is tolerated: the candidate then carries an empty mitogenome.
    # Any other failure stops the pipeline.
    if ! mitohifi.py -c ../$fasta -f ../$ref_fasta -g ../$ref_gb -t $task.cpus -o 2 > mitohifi.log 2>&1; then
        if grep -q "parsed_blast_all.txt' files are empty" mitohifi.log; then
            : > final_mitogenome.fasta
            : > contigs_stats.tsv
        else
            cat mitohifi.log >&2
            exit 1
        fi
    fi
    """

    stub:
    "mkdir mitohifi && touch mitohifi/final_mitogenome.fasta mitohifi/contigs_stats.tsv mitohifi/mitohifi.log"
}

process MITO_MAP {
    // Circular map of the mitogenome (bin/plot_mitogenome.py), for the report
    container 'appgenomics/pycirclize:1.10.1'      // built from containers/pycirclize
    publishDir "${params.outdir}/07_mito/${name}", mode: 'copy'

    input:
    tuple val(name), path(genbank)

    output:
    path 'mitogenome_map.png'

    script:
    """
    plot_mitogenome.py $genbank mitogenome_map.png --title "${params.species ?: 'Mitochondrial genome'}"
    """

    stub:
    "touch mitogenome_map.png"
}

process SPLIT_MITO {
    // Drops the mitochondrial contigs from the nuclear set
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    publishDir "${params.outdir}/07_mito/${name}", mode: 'copy', pattern: '*.txt'

    input:
    tuple val(name), path(fasta), path(mito), path(stats)

    output:
    tuple val(name), path("${name}.nuclear.fa"), path(mito), emit: split
    path 'mito_contig_ids.txt'

    script:
    """
    grep -v '^#' $stats | cut -f1 | grep -v -x -e final_mitogenome -e contig_id > mito_contig_ids.txt || true
    seqkit grep -v -f mito_contig_ids.txt $fasta > ${name}.nuclear.fa
    """

    stub:
    "touch ${name}.nuclear.fa mito_contig_ids.txt"
}

process GFASTATS {
    container 'quay.io/biocontainers/gfastats:1.3.11--h077b44d_0'
    publishDir "${params.outdir}/08_evaluate/${name}", mode: 'copy'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}.gfastats.tsv")

    script:
    "gfastats --tabular $fasta > ${name}.gfastats.tsv"

    stub:
    "touch ${name}.gfastats.tsv"
}

process BUSCO {
    label 'heavy'
    container 'ezlabgva/busco:v6.1.0_cv3'
    publishDir { mode == 'genome' ? "${params.outdir}/08_evaluate/${name}" : "${params.outdir}/11_genes" }, mode: 'copy'

    input:
    tuple val(name), path(fasta)
    val mode                        // genome | proteins
    path downloads                  // optional pre-downloaded BUSCO data

    output:
    tuple val(name), path("busco_${name}/short_summary*")

    script:
    def dl = downloads ? "--download_path $downloads --offline" : ''
    """
    busco -i $fasta -m $mode -l ${params.busco_lineage} -c $task.cpus -o busco_${name} $dl
    """

    stub:
    "mkdir busco_${name} && touch busco_${name}/short_summary.txt"
}

process MERYL_DB {
    label 'heavy'
    container 'quay.io/biocontainers/merqury:1.4.1--hdfd78af_1'

    input:
    path reads

    output:
    path 'reads.meryl'

    script:
    """
    meryl count k=${params.kmer} threads=$task.cpus memory=${task.memory.toGiga()} $reads output reads.meryl
    """

    stub:
    "mkdir reads.meryl"
}

process MERQURY {
    // The k-mers come from the same ONT reads used for assembly: QV is not independent
    label 'heavy'
    container 'quay.io/biocontainers/merqury:1.4.1--hdfd78af_1'
    publishDir "${params.outdir}/08_evaluate/${name}/merqury", mode: 'copy'

    input:
    tuple val(name), path(fasta)
    path meryl_db

    output:
    tuple val(name), path("${name}.merqury.*{qv,stats,hist,png}")

    script:
    """
    export MERQURY=/usr/local/share/merqury
    export OMP_NUM_THREADS=$task.cpus
    merqury.sh $meryl_db $fasta ${name}.merqury
    """

    stub:
    "touch ${name}.merqury.qv"
}

process INSPECTOR {
    label 'heavy'
    container 'quay.io/biocontainers/inspector:1.3.1--hdfd78af_1'
    publishDir "${params.outdir}/08_evaluate/${name}", mode: 'copy'

    input:
    tuple val(name), path(fasta)
    path reads

    output:
    tuple val(name), path("inspector/summary_statistics"), emit: summary
    path "inspector/*.bed", optional: true

    script:
    """
    inspector.py -c $fasta -r $reads -o inspector --datatype nanopore -t $task.cpus
    """

    stub:
    "mkdir inspector && touch inspector/summary_statistics"
}

process TIDK {
    container 'quay.io/biocontainers/tidk:0.3.2--hef77e2b_0'
    publishDir "${params.outdir}/08_evaluate/${name}", mode: 'copy'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("tidk/*")

    script:
    """
    tidk search --string TTAGGG --output ${name} --dir tidk $fasta
    """

    stub:
    "mkdir tidk && touch tidk/${name}_telomeric_repeat_windows.tsv"
}

process FREEZE {
    // Final FASTA: nuclear contigs sorted by length and renamed, plus the mitogenome.
    // The manifest is the entry point for the later stages (--manifest); its paths are
    // relative to its own directory, so the folder can be moved or delivered as is.
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    publishDir "${params.outdir}/09_freeze", mode: 'copy'

    input:
    tuple val(name), path(nuclear)
    path mito, stageAs: 'mito_in.fa'

    output:
    path "${prefix}.fa", emit: fasta
    path "${prefix}.fa.sha256"
    path "${prefix}.mitogenome.fa"
    path "${prefix}.contig_names.tsv"
    path 'manifest.json', emit: manifest

    script:
    prefix = "${params.sample}.v${params.version}"
    """
    seqkit sort -l -r $nuclear > sorted.fa
    seqkit replace -p '.+' -r 'ctg{nr}' --nr-width 6 sorted.fa > ${prefix}.fa

    # Correspondence between the released and the original sequence names
    printf 'final_id\\toriginal_id\\tlength\\n' > ${prefix}.contig_names.tsv
    paste <(seqkit seq -n -i ${prefix}.fa) <(seqkit fx2tab -n -i -l sorted.fa) >> ${prefix}.contig_names.tsv

    # The mitogenome is empty when no candidate assembled it
    seqkit head -n 1 $mito > mito_one.fa
    seqkit replace -p '.+' -r 'MT' mito_one.fa > ${prefix}.mitogenome.fa
    mito_path=null
    mito_id=null
    if [ -s ${prefix}.mitogenome.fa ]; then
        cat ${prefix}.mitogenome.fa >> ${prefix}.fa
        seqkit fx2tab -n -i -l mito_one.fa | awk '{print "MT\\t" \$0}' >> ${prefix}.contig_names.tsv
        mito_path='"${prefix}.mitogenome.fa"'
        mito_id='"MT"'
    fi
    sha256sum ${prefix}.fa > ${prefix}.fa.sha256

    cat > manifest.json <<EOF
    {
      "sample": "${params.sample}",
      "version": "${params.version}",
      "species": "${params.species ?: 'unconfirmed'}",
      "assembler": "${name}",
      "assembly": "${prefix}.fa",
      "sha256": "\$(cut -d' ' -f1 ${prefix}.fa.sha256)",
      "mitogenome": \$mito_path,
      "mito_id": \$mito_id,
      "contig_names": "${prefix}.contig_names.tsv",
      "evaluation": "../08_evaluate/${name}",
      "frozen_on": "\$(date -I)"
    }
    EOF
    """

    stub:
    prefix = "${params.sample}.v${params.version}"
    """
    echo ">ctg000001" > ${prefix}.fa
    touch ${prefix}.mitogenome.fa ${prefix}.contig_names.tsv
    sha256sum ${prefix}.fa > ${prefix}.fa.sha256
    cat > manifest.json <<EOF
    {
      "sample": "${params.sample}",
      "version": "${params.version}",
      "species": "${params.species ?: 'unconfirmed'}",
      "assembler": "${name}",
      "assembly": "${prefix}.fa",
      "sha256": "\$(cut -d' ' -f1 ${prefix}.fa.sha256)",
      "mitogenome": null,
      "mito_id": null,
      "contig_names": "${prefix}.contig_names.tsv",
      "evaluation": "../08_evaluate/${name}",
      "frozen_on": "\$(date -I)"
    }
    EOF
    """
}
