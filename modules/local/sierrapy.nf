// Submits medaka consensus to the Stanford HIVdb Sierra API for drug-resistance interpretation.
// Output is sierrapy_result.0json — sierrapy uses os.path.splitext on the prefix; when no
// extension is given it sets ext='json' (no leading dot), producing <prefix>.<idx>json.

process SIERRAPY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/../../envs/sierrapy.yaml"
    container "quay.io/biocontainers/sierrapy:0.4.3--pyh7cba7a3_0"

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("sierrapy_result.0json"), emit: results
    path "versions.yml",                             emit: versions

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
    touch sierrapy_result.0json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sierrapy: 0.4.3
    END_VERSIONS
    """
}
