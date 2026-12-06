// Runs megablast against a single database and emits TSV (outfmt 7) and
// JSON (outfmt 15).  Called once per database via a fan-out in the
// sequence_analyses subworkflow so core_nt and los_alamos run in parallel.
//
// meta must contain: id (sample), db_id (database label), db (db path),
//                    tsv_fmt (outfmt 7 field list).

process BLASTN {
    tag "${meta.id}:${meta.db_id}"
    label 'process_high'

    conda "${projectDir}/envs/blast.yaml"
    container "community.wave.seqera.io/library/blast:2.16.0--hc155240e70e67c0"

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("medaka_consensus.fa.${meta.db_id}.blast.tsv"),  emit: tsv
    tuple val(meta), path("medaka_consensus.fa.${meta.db_id}.blast.json"), emit: json
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def db         = meta.db
    def db_id      = meta.db_id
    def tsv_fmt    = meta.tsv_fmt
    def taxdb      = params.blast.taxdb ?: ''
    def set_blastdb = taxdb ? "export BLASTDB=${taxdb}" : "# BLASTDB not configured"
    """
    ${set_blastdb}

    blastn -task megablast \\
        -db ${db} \\
        -query ${consensus} \\
        -outfmt 11 \\
        -out ${db_id}.blast.asn \\
        -num_threads ${task.cpus} -mt_mode 1 \\
        -max_target_seqs 25 -evalue 1e-20 -perc_identity 85 \\
        ${args}

    blast_formatter \\
        -archive ${db_id}.blast.asn \\
        -outfmt "${tsv_fmt}" \\
        -out medaka_consensus.fa.${db_id}.blast.tsv

    blast_formatter \\
        -archive ${db_id}.blast.asn \\
        -outfmt 15 \\
        -out medaka_consensus.fa.${db_id}.blast.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version 2>&1 | head -1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch medaka_consensus.fa.${meta.db_id}.blast.tsv
    touch medaka_consensus.fa.${meta.db_id}.blast.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: 2.16.0
    END_VERSIONS
    """
}
