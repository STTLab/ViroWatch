process CHOPPER {
    tag "$meta.id"
    label 'process_low'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/chopper:0.10.0--hcdda2d0_0"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.filtered.fq.gz"), emit: reads
    path "versions.yml",                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: "-q ${params.chopper.q} --minlength ${params.chopper.minlength} --maxlength ${params.chopper.maxlength}"
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    chopper \\
        ${args} \\
        -i ${reads} \\
        | gzip > ${prefix}.filtered.fq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chopper: \$(chopper --version 2>&1 | sed 's/chopper //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.filtered.fq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chopper: 0.10.0
    END_VERSIONS
    """
}
