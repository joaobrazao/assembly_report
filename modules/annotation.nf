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
    path "${fasta}.out.gff", emit: gff
    path "${sample}.divsum", emit: divsum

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
    path 'galba/galba.codingseq', emit: cds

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

process GENE_QC {
    // Gene-model checks and protein-evidence provenance (bin/gene_model_stats.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/11_genes", mode: 'copy'

    input:
    path gtf
    path proteins
    path cds
    path evidence_proteins

    output:
    path 'gene_models.json', emit: stats
    path 'isoforms.txt', emit: isoforms
    path 'genes_provenance.json', emit: provenance

    script:
    """
    gene_model_stats.py $gtf $proteins $cds gene_models.json --isoforms isoforms.txt
    python3 - <<'PY'
import hashlib, json
h = hashlib.sha256()
with open("$evidence_proteins", "rb") as f:
    for chunk in iter(lambda: f.read(1 << 20), b""):
        h.update(chunk)
json.dump({"protein_evidence": "$evidence_proteins", "protein_evidence_sha256": h.hexdigest(),
           "protein_evidence_source": ${params.proteins_source ? "\"${params.proteins_source}\"" : 'None'},
           "transcript_evidence": None, "predictor": "GALBA 1.0.11"},
          open("genes_provenance.json", "w"), indent=2)
PY
    """

    stub:
    "echo '{}' > gene_models.json; touch isoforms.txt; echo '{}' > genes_provenance.json"
}

process OMARK {
    // Completeness and consistency of the proteome against OMA (optional: needs --omamer_db)
    label 'heavy'
    container 'quay.io/biocontainers/omark:0.5.0--pyhdfd78af_0'
    publishDir "${params.outdir}/11_genes", mode: 'copy'

    input:
    path proteins
    path isoforms
    path db

    output:
    path 'omark'

    script:
    """
    omamer search --db $db --query $proteins --out proteome.omamer --nthreads $task.cpus
    mkdir omark
    omark -f proteome.omamer -d $db -i $isoforms -o omark
    """

    stub:
    "mkdir omark && touch omark/proteome.sum"
}

process BUSCO_GAP {
    // BUSCO genes complete in the genome but missing or fragmented in the proteome
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/11_genes", mode: 'copy'

    input:
    path genome_table, stageAs: 'genome_full_table.tsv'
    path proteome_table, stageAs: 'proteome_full_table.tsv'

    output:
    path 'busco_genome_vs_proteome.tsv'

    script:
    "busco_gap.py genome_full_table.tsv proteome_full_table.tsv busco_genome_vs_proteome.tsv"

    stub:
    "touch busco_genome_vs_proteome.tsv"
}

process RESULTS_TREE {
    // Results for the package and report, passed by channel (publishDir is asynchronous,
    // so downstream steps must not read the output folder); an earlier output folder
    // fills in what this run did not produce (bin/build_results_tree.py)
    label 'pytools'
    container 'appgenomics/pytools:1.0'

    input:
    path files, stageAs: 'f*/*'
    val rels
    path base, stageAs: 'base'

    output:
    path 'results'

    script:
    def b = base ? '--base base' : ''
    "build_results_tree.py results $b ${rels.collect { "'${it}'" }.join(' ')}"

    stub:
    "mkdir results"
}

process PACKAGE {
    // Client delivery: compressed files, inventory with checksums, usage notes
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/13_delivery", mode: 'copy'

    input:
    path release, stageAs: 'release'
    path results, stageAs: 'results'

    output:
    path 'delivery/*', emit: files
    path 'delivery/inventory.tsv', emit: inventory

    script:
    "package_delivery.py --release release --results results --out delivery"

    stub:
    "mkdir delivery && printf 'file\\tcontent\\tbytes\\tsha256\\n' > delivery/inventory.tsv"
}

process REPORT_INPUTS {
    // Results model (results.json) and the generated report sections
    label 'pytools'
    container 'appgenomics/pytools:1.0'
    publishDir "${params.outdir}/12_report", mode: 'copy', pattern: 'results.json'

    input:
    path report_src, stageAs: 'report_src'
    path release, stageAs: 'release'
    path results, stageAs: 'results'
    path trees, stageAs: 'trees'
    path inventory, stageAs: 'inventory.tsv'

    output:
    path 'build', emit: build
    path 'results.json'

    script:
    def tree_arg = params.trees ? '--trees trees' : ''
    """
    collect_results.py --results results --release release $tree_arg --inventory inventory.tsv --out results.json
    mkdir build && cp -rL report_src/assets build/
    render_report_inputs.py results.json build/_generated --template report_src/report.qmd \\
        --qmd_out build/report.qmd --client "${params.client}"
    """

    stub:
    "mkdir -p build && echo '{}' > results.json"
}

process REPORT {
    container 'ghcr.io/quarto-dev/quarto@sha256:f3bf09558036c4f9995a8d90fe76a11eca58a58e279cd4da5ce07b7cf1028d11'   // 1.10.20
    publishDir "${params.outdir}/12_report", mode: 'copy'
    publishDir "${params.outdir}/13_delivery/delivery", mode: 'copy'

    input:
    path build

    output:
    path 'report.html'
    path 'report.docx'

    script:
    """
    export HOME=\$PWD
    cp -rL $build work && cd work
    quarto render report.qmd
    mv report.html report.docx ..
    """

    stub:
    "touch report.html report.docx"
}
