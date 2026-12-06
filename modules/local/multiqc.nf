// Aggregates QC reports from all pipeline stages into a single HTML report.
// Each input is staged in its own numbered subdirectory (stageAs: "?/*") so
// MultiQC can scan without basename collisions across samples.

process MULTIQC {
    label 'process_single'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/multiqc:1.28--pyhdfd78af_0"

    input:
    path(multiqc_files, stageAs: "?/*")

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data/",       emit: data
    path "versions.yml",        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    multiqc \\
        --force \\
        ${args} \\
        .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version 2>&1 | sed 's/multiqc, version //')
    END_VERSIONS
    """

    stub:
    """
    touch multiqc_report.html
    mkdir -p multiqc_data
    touch multiqc_data/multiqc_general_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: 1.28
    END_VERSIONS
    """
}
