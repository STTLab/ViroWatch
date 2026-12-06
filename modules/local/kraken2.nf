// Kraken2 read-set QC (optional): taxonomic classification of the filtered reads.
// Runs after NanoStat, before assembly, so the taxonomic QC exists even when Flye
// yields no assembly. Only the per-taxon report is kept; the per-read output is
// discarded (large, not used downstream). Ported from v0.1.0 bin/virowatch_run.sh step 1b.

process KRAKEN2 {
    tag "$meta.id"
    label 'process_medium'

    conda "${projectDir}/envs/kraken2.yaml"
    container "quay.io/biocontainers/kraken2:2.1.3--pl5321h077b44d_4"

    input:
    tuple val(meta), path(reads)
    path  db

    output:
    tuple val(meta), path("${meta.id}.kraken2.report.txt"), emit: report
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    kraken2 \\
        --db ${db} \\
        --threads ${task.cpus} \\
        --confidence ${params.kraken2_confidence} \\
        --report ${prefix}.kraken2.report.txt \\
        --output /dev/null \\
        ${args} \\
        ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$(kraken2 --version 2>&1 | head -1 | sed 's/Kraken version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.kraken2.report.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: 2.1.3
    END_VERSIONS
    """
}
