// Runs megablast against core_nt and los_alamos databases and emits both
// TSV (outfmt 7) and JSON (outfmt 15) for each database in one process.
// Requires params.blast.{core_nt_db, los_alamos_db, taxdb}.

process BLASTN {
    tag "${meta.id}"
    label 'process_high'

    conda "${projectDir}/envs/blast.yaml"
    container "community.wave.seqera.io/library/blast:2.16.0--hc155240e70e67c0"

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("medaka_consensus.fa.core_nt.blast.tsv"),  emit: core_nt_tsv
    tuple val(meta), path("medaka_consensus.fa.core_nt.blast.json"), emit: core_nt_json
    tuple val(meta), path("medaka_consensus.fa.los_alamos.blast.tsv"),  emit: los_alamos_tsv
    tuple val(meta), path("medaka_consensus.fa.los_alamos.blast.json"), emit: los_alamos_json
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def core_nt_db   = params.blast.core_nt_db
    def los_alamos_db = params.blast.los_alamos_db
    def taxdb        = params.blast.taxdb ?: ''
    def tsv_fmt      = '7 qacc sacc staxid sscinames sblastnames qstart qend sstart send qcovs pident evalue bitscore'
    def la_tsv_fmt   = '7 qacc sacc staxid sscinames stitle qstart qend sstart send qcovs pident evalue bitscore'
    def set_blastdb  = taxdb ? "export BLASTDB=${taxdb}" : "# BLASTDB not configured"
    """
    ${set_blastdb}

    # ── core_nt ──────────────────────────────────────────────────────────────
    blastn -task megablast \\
        -db ${core_nt_db} \\
        -query ${consensus} \\
        -outfmt 11 \\
        -out core_nt.blast.asn \\
        -num_threads ${task.cpus} -mt_mode 1 \\
        -max_target_seqs 25 -evalue 1e-20 -perc_identity 85 \\
        ${args}

    blast_formatter \\
        -archive core_nt.blast.asn \\
        -outfmt "${tsv_fmt}" \\
        -out medaka_consensus.fa.core_nt.blast.tsv

    blast_formatter \\
        -archive core_nt.blast.asn \\
        -outfmt 15 \\
        -out medaka_consensus.fa.core_nt.blast.json

    # ── los_alamos ────────────────────────────────────────────────────────────
    blastn -task megablast \\
        -db ${los_alamos_db} \\
        -query ${consensus} \\
        -outfmt 11 \\
        -out los_alamos.blast.asn \\
        -num_threads ${task.cpus} -mt_mode 1 \\
        -max_target_seqs 25 -evalue 1e-20 -perc_identity 85 \\
        ${args}

    blast_formatter \\
        -archive los_alamos.blast.asn \\
        -outfmt "${la_tsv_fmt}" \\
        -out medaka_consensus.fa.los_alamos.blast.tsv

    blast_formatter \\
        -archive los_alamos.blast.asn \\
        -outfmt 15 \\
        -out medaka_consensus.fa.los_alamos.blast.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version 2>&1 | head -1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch medaka_consensus.fa.core_nt.blast.tsv
    touch medaka_consensus.fa.core_nt.blast.json
    touch medaka_consensus.fa.los_alamos.blast.tsv
    touch medaka_consensus.fa.los_alamos.blast.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: 2.16.0
    END_VERSIONS
    """
}
