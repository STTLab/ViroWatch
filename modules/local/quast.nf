// QUAST assembly quality assessment on the medaka consensus.
// Output directory is named with the sample prefix so multiple samples
// can be staged together for MultiQC without basename collisions.

process QUAST {
    tag "$meta.id"
    label 'process_medium'

    conda "${projectDir}/envs/qc_tools.yaml"
    container "quay.io/biocontainers/quast:5.3.0--py39pl5321h2add14b_0"

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("${meta.id}_quast/"), emit: quast_dir  // sample-named dir for MultiQC
    tuple val(meta), path("report.tsv"),         emit: report_tsv
    tuple val(meta), path("report.html"),        emit: report_html
    tuple val(meta), path("report.txt"),         emit: report_txt
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    quast.py \\
        ${args} \\
        --label "${prefix}" \\
        -o ${prefix}_quast \\
        -t ${task.cpus} \\
        ${assembly}

    cp ${prefix}_quast/report.tsv          report.tsv
    cp ${prefix}_quast/report.html         report.html
    cp ${prefix}_quast/report.txt          report.txt
    cp ${prefix}_quast/transposed_report.tsv transposed_report.tsv 2>/dev/null || true
    cp ${prefix}_quast/icarus.html           icarus.html           2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quast: \$(quast.py --version 2>&1 | sed 's/QUAST v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}_quast
    touch ${prefix}_quast/report.tsv
    touch ${prefix}_quast/report.html
    touch ${prefix}_quast/report.txt
    touch report.tsv report.html report.txt transposed_report.tsv icarus.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quast: 5.3.0
    END_VERSIONS
    """
}
