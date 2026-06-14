process NANOSTAT {
    tag "$meta.id"
    label 'process_low'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/nanostat:1.6.0--pyhdfd78af_0"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}/"), emit: stats_dir
    path "versions.yml",                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    NanoStat \\
        -n ${prefix} \\
        -t ${task.cpus} \\
        --outdir ${prefix} \\
        ${args} \\
        --fastq ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nanostat: \$(NanoStat --version 2>&1 | sed 's/NanoStat //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/NanoStat-report-${prefix}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nanostat: 1.6.0
    END_VERSIONS
    """
}
