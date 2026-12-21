// Stages: decontam, mito, evaluate, freeze

process FCS_ADAPTOR {
    // Runs at the start of the 'mito' stage, before the mitochondrial contigs are separated;
    // its report is kept with the other contamination results
    label 'fcsadaptor'
    container 'appgenomics/fcs-adaptor:0.5.5'   // ncbi/fcs-adaptor:0.5.5 with /bin/bash; containers/fcs-adaptor
    publishDir "${params.outdir}/07_decontam", mode: 'copy', pattern: '*.txt'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}.adaptor_clean.fa"), emit: fasta
    tuple val(name), path("${name}.fcs_adaptor_report.txt"), emit: report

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
    publishDir "${params.outdir}/07_decontam", mode: 'copy', pattern: '*.kreport'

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

process CONTIG_DEPTH {
    // Read alignments to the candidate, for per-contig depth in the contamination review
    label 'heavy'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'

    input:
    tuple val(name), path(fasta)
    path reads

    output:
    tuple val(name), path("${name}.reads.paf.gz")

    script:
    """
    minimap2 -x map-ont -t $task.cpus --secondary=no $fasta $reads | gzip > ${name}.reads.paf.gz
    """

    stub:
    "echo | gzip > ${name}.reads.paf.gz"
}

process CONTIG_REVIEW {
    // Removes a contig only when a non-eukaryotic classification is supported by atypical
    // GC or depth; otherwise it is kept and flagged for review (bin/review_contigs.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/07_decontam", mode: 'copy'

    input:
    tuple val(name), path(fasta), path(kraken), path(kreport), path(paf)

    output:
    tuple val(name), path("${name}.clean.fa"), emit: fasta
    tuple val(name), path("${name}.contig_review.tsv"), emit: table
    path "${name}.removed.fa"
    tuple val(name), path("${name}.contig_review.png"), emit: png

    script:
    """
    review_contigs.py $fasta $kraken $kreport $paf $name \
        --gc_tolerance ${params.review_gc_tolerance} --depth_ratio ${params.review_depth_ratio}
    """

    stub:
    "cp $fasta ${name}.clean.fa; touch ${name}.contig_review.tsv ${name}.removed.fa ${name}.contig_review.png"
}

process MITO_REFERENCE {
    // Fetched once for all candidates: parallel requests are rejected by NCBI (HTTP 429)
    container 'ghcr.io/marcelauliano/mitohifi@sha256:2c081d17716543c4aa5c0704df9b5e5568a6c8aa3cb3684cfc9c75df7c845e0e'   // MitoHiFi 3.2.1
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
    container 'ghcr.io/marcelauliano/mitohifi@sha256:2c081d17716543c4aa5c0704df9b5e5568a6c8aa3cb3684cfc9c75df7c845e0e'   // MitoHiFi 3.2.1
    publishDir "${params.outdir}/06_mito/${name}", mode: 'copy', pattern: 'mitohifi/{final_mitogenome.*,contigs_stats.tsv,mitohifi.log}'

    input:
    tuple val(name), path(fasta)
    tuple path(ref_fasta), path(ref_gb)

    output:
    tuple val(name), path(fasta), path('mitohifi/final_mitogenome.fasta'), path('mitohifi/contigs_stats.tsv'), path('mitohifi/hits.blastn'), emit: mito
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
    # BLAST table of contigs against the reference, for the NUMT rule in SPLIT_MITO
    hits=\$(find . -name contigs.blastn | head -n 1)
    if [ -n "\$hits" ]; then
        cp "\$hits" hits.blastn
    else
        : > hits.blastn
        if [ -s final_mitogenome.fasta ]; then
            echo "WARNING: MitoHiFi BLAST table (contigs.blastn) not found; SPLIT_MITO falls back to the length rule" >&2
        fi
    fi
    """

    stub:
    "mkdir mitohifi && touch mitohifi/final_mitogenome.fasta mitohifi/contigs_stats.tsv mitohifi/mitohifi.log mitohifi/hits.blastn"
}

process MITO_MAP {
    // Circular map of the mitogenome (bin/plot_mitogenome.py), for the report
    label 'pytools'
    container 'appgenomics/pytools:1.0'      // built from containers/pytools
    publishDir "${params.outdir}/06_mito/${name}", mode: 'copy'

    input:
    tuple val(name), path(genbank)

    output:
    tuple val(name), path('mitogenome_map.png')

    script:
    """
    plot_mitogenome.py $genbank mitogenome_map.png --title "${params.species ?: params.sample}"
    """

    stub:
    "touch mitogenome_map.png"
}

process SPLIT_MITO {
    // Drops mitochondrial contigs from the nuclear set; contigs only partly covered by
    // the reference mitogenome are kept and flagged as possible NUMT carriers (bin/split_mito.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/06_mito/${name}", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(name), path(fasta), path(mito), path(stats), path(blast)

    output:
    tuple val(name), path("${name}.nuclear.fa"), emit: nuclear
    tuple val(name), path("${name}.mito.fa"), path("${name}.mito_stats.tsv"), emit: mito
    path "${name}.mito_contigs.tsv"

    script:
    """
    split_mito.py $fasta $stats $name --blast $blast --min_cover ${params.mito_min_cover}
    cp $mito ${name}.mito.fa
    cp $stats ${name}.mito_stats.tsv
    """

    stub:
    "cp $fasta ${name}.nuclear.fa; touch ${name}.mito_contigs.tsv ${name}.mito.fa ${name}.mito_stats.tsv"
}

process MITO_SELECT {
    // One mitogenome for the sample, chosen on quality (bin/select_mitogenome.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/06_mito", mode: 'copy', pattern: 'mito_choice.json'

    input:
    path files                      // <name>.mito.fa and <name>.mito_stats.tsv of every candidate
    val names
    val chosen
    val reference

    output:
    path 'mitogenome.fa', emit: fasta
    path 'mito_choice.json', emit: choice

    script:
    def args = names.collect { n -> "${n}=${n}.mito.fa,${n}.mito_stats.tsv" }.join(' ')
    """
    select_mitogenome.py --chosen $chosen --order ${params.assembly ? params.assembly_label : params.assemblers} --reference "$reference" $args
    """

    stub:
    "touch mitogenome.fa; echo '{}' > mito_choice.json"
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
    publishDir { busco_mode == 'genome' ? "${params.outdir}/08_evaluate/${name}" : "${params.outdir}/11_genes" }, mode: 'copy'

    input:
    tuple val(name), path(fasta)
    val busco_mode                  // genome | proteins (not 'mode': clashes with publishDir's mode)
    path downloads                  // optional pre-downloaded BUSCO data

    output:
    tuple val(name), path("busco_${name}/short_summary*.json"), emit: json
    tuple val(name), path("busco_${name}/run_*/full_table.tsv"), emit: table
    path "busco_${name}/short_summary*.txt"

    script:
    def dl = downloads ? "--download_path $downloads --offline" : ''
    """
    busco -i $fasta -m $busco_mode -l ${params.busco_lineage} -c $task.cpus -o busco_${name} $dl
    """

    stub:
    "mkdir -p busco_${name}/run_x && touch busco_${name}/short_summary.x.json busco_${name}/short_summary.x.txt busco_${name}/run_x/full_table.tsv"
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
    // Final FASTA: nuclear contigs sorted by length and renamed, plus the mitogenome as MT
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(name), path(nuclear)
    path mito, stageAs: 'mito_in.fa'

    output:
    tuple path("${prefix}.fa"), path("${prefix}.fa.sha256"), path("${prefix}.mitogenome.fa"), path("${prefix}.contig_names.tsv")

    script:
    prefix = "${params.sample}.v${params.version}"
    """
    seqkit sort -l -r $nuclear > sorted.fa
    seqkit replace -p '.+' -r 'ctg{nr}' --nr-width 6 sorted.fa > ${prefix}.fa
    printf 'final_id\\toriginal_id\\tlength\\n' > ${prefix}.contig_names.tsv
    paste <(seqkit seq -n -i ${prefix}.fa) <(seqkit fx2tab -n -i -l sorted.fa) >> ${prefix}.contig_names.tsv
    # the mitogenome is an empty file when no candidate assembled it
    : > ${prefix}.mitogenome.fa
    if [ -s $mito ]; then
        seqkit head -n 1 $mito > mito_one.fa
        seqkit replace -p '.+' -r 'MT' mito_one.fa > ${prefix}.mitogenome.fa
    fi
    if [ -s ${prefix}.mitogenome.fa ]; then
        cat ${prefix}.mitogenome.fa >> ${prefix}.fa
        seqkit fx2tab -n -i -l mito_one.fa | awk '{print "MT\\t" \$0}' >> ${prefix}.contig_names.tsv
    fi
    sha256sum ${prefix}.fa > ${prefix}.fa.sha256
    """

    stub:
    prefix = "${params.sample}.v${params.version}"
    """
    echo ">ctg000001" > ${prefix}.fa
    touch ${prefix}.mitogenome.fa ${prefix}.contig_names.tsv
    sha256sum ${prefix}.fa > ${prefix}.fa.sha256
    """
}

process RELEASE_RECORD {
    // manifest.json and evidence/: everything needed to audit the frozen assembly,
    // with paths relative to the folder (bin/write_manifest.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/09_freeze", mode: 'copy'

    input:
    tuple path(fasta), path(sha), path(mito), path(names)
    path decision
    path mito_choice
    path evidence, stageAs: 'evidence_in/*'
    path provenance                 // params.json, software.tsv, run.json

    output:
    path fasta, emit: fasta
    path 'manifest.json', emit: manifest
    path sha
    path mito
    path names
    path 'decision.json'
    path 'evidence', emit: evidence

    script:
    """
    mkdir evidence && cp -L evidence_in/* evidence/
    cp -L params.json software.tsv evidence/
    cp -L $mito_choice evidence/mito_choice.json
    [ "$decision" = decision.json ] || cp -L $decision decision.json
    write_manifest.py --assembly $fasta --sha256 $sha --mitogenome $mito --names $names \\
        --decision decision.json --mito_choice evidence/mito_choice.json --run run.json \\
        --sample "${params.sample}" --version "${params.version}" --species "${params.species ?: 'unconfirmed'}"
    """

    stub:
    """
    mkdir evidence
    [ -e decision.json ] || echo '{"chosen": "stub"}' > decision.json
    write_manifest.py --assembly $fasta --sha256 $sha --mitogenome $mito --names $names \\
        --decision decision.json --mito_choice $mito_choice --run run.json \\
        --sample "${params.sample}" --version "${params.version}" --species "${params.species ?: 'unconfirmed'}"
    """
}

process SUMMARISE {
    // One metrics.json per candidate (bin/summarise_candidate.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/08_evaluate/${name}", mode: 'copy'

    input:
    tuple val(name), path(files, stageAs: 'in/*')
    path profile

    output:
    path "${name}.metrics.json"

    script:
    def all = files instanceof List ? files : [files]
    def pick = { pattern -> all.find { it.name ==~ pattern }?.with { "in/${it.name}" } }
    def args = [gfastats: pick(/.*\.gfastats\.tsv/), busco: pick(/short_summary.*\.json/),
                merqury_qv: pick(/${name}\.merqury\.qv/), merqury_completeness: pick(/.*completeness\.stats/),
                inspector: pick(/summary_statistics/), tidk: pick(/.*telomeric_repeat_windows\.tsv/),
                review: pick(/.*contig_review\.tsv/)]
        .findAll { k, v -> v }.collect { k, v -> "--${k} ${v}" }.join(' ')
    def chrom = params.chromosomes ? "--chromosomes ${params.chromosomes}" : ''
    """
    summarise_candidate.py $name $args --profile $profile $chrom
    """

    stub:
    "echo '{\"candidate\": \"${name}\"}' > ${name}.metrics.json"
}

process COMPARE {
    // Candidates against conf/criteria.yaml, with EBP-style notation (bin/compare_candidates.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/08_evaluate", mode: 'copy'

    input:
    path metrics
    path criteria

    output:
    path 'comparison.json', emit: json
    path 'comparison.tsv'

    script:
    def exc = (params.busco_dup_exception ? "--busco_dup_exception \"${params.busco_dup_exception}\" " : '') +
              (params.busco_low_exception ? "--busco_low_exception \"${params.busco_low_exception}\"" : '')
    """
    compare_candidates.py compare $criteria $metrics $exc
    """

    stub:
    "echo '{\"candidates\": []}' > comparison.json; touch comparison.tsv"
}

process DECISION {
    // Records why the frozen candidate was accepted (bin/compare_candidates.py decide)
    label 'pytools'
    container 'appgenomics/pytools:1.0'

    input:
    path comparison
    val chosen

    output:
    path 'decision.json'

    script:
    """
    cat > reason.txt <<'REASON'
${params.freeze_reason}
REASON
    compare_candidates.py decide $comparison --chosen $chosen --reason "\$(cat reason.txt)"
    """

    stub:
    "echo '{\"chosen\": \"${chosen}\"}' > decision.json"
}
