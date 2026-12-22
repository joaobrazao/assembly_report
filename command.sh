nextflow run main.nf \
    --reads_bam data/Peixinho/Peixinho.bam \
    --assembly data/Peixinho/assembly.fasta --assembly_label flye_raw \
    --sample Peixinho --min_len 400 \
    --kraken_db /home/p2solo/bin/kraken2/databases/pluspfp \
    --mito_species "Sicyopterus stiphodonoides" \
    --cpus 18 --memory '56 GB' \
    --until evaluate
