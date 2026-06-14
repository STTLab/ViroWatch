process SEQKIT_RMDUP {
    tag "$meta.id"
    label 'process_low'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/seqkit:2.10.0--h9ee0642_0"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.dedup.fq.gz"), emit: reads
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    seqkit rmdup \\
        ${args} \\
        -o ${prefix}.dedup.fq.gz \\
        ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqkit: \$(seqkit version 2>&1 | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.dedup.fq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqkit: 2.10.0
    END_VERSIONS
    """
}
