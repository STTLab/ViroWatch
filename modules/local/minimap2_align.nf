// Aligns filtered reads to the mapping reference and produces a sorted, indexed BAM.
// Uses minimap2 piped directly into samtools sort to avoid large intermediate SAM files.
// Needs both minimap2 and samtools — uses envs/assemblers.yaml for the conda profile.

process MINIMAP2_ALIGN {
    tag "$meta.id"
    label 'process_medium'

    conda "${projectDir}/envs/assemblers.yaml"
    // Multi-tool container: minimap2 2.29 + samtools 1.22
    container "quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:1679e915ddb9d6b4abda91880c4a3a06854d19d4-0"

    input:
    tuple val(meta), path(reads)
    tuple path(ref_fasta), path(ref_gff)

    output:
    tuple val(meta), path("*.aln.bam"),     emit: bam
    tuple val(meta), path("*.aln.bam.bai"), emit: bai
    tuple val(meta), path("*.aln.stats"),   emit: stats
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''  // default args set in conf/modules.config
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    minimap2 \\
        -t ${task.cpus} \\
        ${args} \\
        ${ref_fasta} \\
        ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${prefix}.aln.bam

    samtools index ${prefix}.aln.bam
    samtools stats ${prefix}.aln.bam > ${prefix}.aln.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(samtools --version 2>&1 | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.aln.bam ${prefix}.aln.bam.bai ${prefix}.aln.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: 2.29
        samtools: 1.22
    END_VERSIONS
    """
}
