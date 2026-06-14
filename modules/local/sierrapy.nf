// Submits medaka consensus to the Stanford HIVdb Sierra API for drug-resistance interpretation.
// Outputs sierrapy_result.0.json at the sample root (the suffix .0 is sierrapy's sequence index).

process SIERRAPY {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/sierrapy.yaml"
    container "community.wave.seqera.io/library/sierrapy:0.4.3--a0d08ea8dd8a10e9"

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("sierrapy_result.0.json"), emit: results
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    sierrapy fasta ${consensus} -o sierrapy_result ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sierrapy: \$(sierrapy --version 2>&1 | sed 's/sierrapy, version //')
    END_VERSIONS
    """

    stub:
    """
    touch sierrapy_result.0.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sierrapy: 0.4.3
    END_VERSIONS
    """
}
